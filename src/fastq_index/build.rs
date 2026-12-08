//! Build and compact FASTQ recovery indexes.
use super::*;

pub(super) fn compact_existing(out: &Path, threads: u32) -> Result<()> {
    verify(out, threads)?;
    let m: Manifest = serde_json::from_reader(File::open(out.join("manifest.json"))?)?;
    for (i, input) in m.inputs.iter().enumerate() {
        let offsets = m
            .boundaries
            .iter()
            .map(|b| b.offset(i).context("missing boundary offset"))
            .collect::<Result<Vec<_>>>()?;
        compact_index(&out.join(&input.index), &offsets)?;
    }
    verify(out, threads)
}
fn export_sparse(
    reader: &mut rapidgzip::RapidgzipReader,
    path: &Path,
    offsets: &[u64],
) -> Result<()> {
    let mut writer = sparse::SparseWriter::new(path, offsets)?;
    reader.export_to(&mut writer)?;
    writer.finish()?;
    Ok(())
}
/// Estimate compression ratio from the difference between two prefixes.
/// Both prefixes are truncated gzip streams, so the last read may fail; bytes
/// returned before that failure remain usable for this approximate estimate.
fn estimate_decoded_size(input: &Path) -> Option<u64> {
    const SAMPLE_STEP: u64 = 8 * 1024 * 1024;
    const MAX_DECODED: u64 = 256 * 1024 * 1024;
    fn sample(input: &Path, bytes: u64) -> Option<u64> {
        // rapidgzip may abort the process on a deliberately truncated gzip
        // stream. Use a decoder that returns an error at the sample boundary.
        let source = File::open(input).ok()?.take(bytes);
        let mut reader = flate2::read::MultiGzDecoder::new(source);
        let mut decoded = 0u64;
        let mut buffer = vec![0u8; 1024 * 1024];
        while let Ok(n) = reader.read(&mut buffer) {
            decoded = decoded.checked_add(n as u64)?;
            if n == 0 {
                break;
            }
            if decoded >= MAX_DECODED {
                return None;
            }
        }
        Some(decoded)
    }
    let compressed_size = input.metadata().ok()?.len();
    if compressed_size <= 2 * SAMPLE_STEP {
        return None;
    }
    let first = sample(input, SAMPLE_STEP)?;
    let second = sample(input, 2 * SAMPLE_STEP)?;
    let decoded_step = second.checked_sub(first).filter(|&n| n > 0)?;
    u64::try_from((decoded_step as u128 * compressed_size as u128) / SAMPLE_STEP as u128).ok()
}
/// Collect gzip recovery points with rapidgzip without parsing FASTQ records.
fn build_dense(
    input: &Path,
    threads: u32,
    mate: &str,
) -> Result<(rapidgzip::RapidgzipReader, u64)> {
    let estimate = estimate_decoded_size(input);
    let mut r = rapidgzip::RapidgzipReader::open(input, threads)?;
    let started = Instant::now();
    let mut last_report = started;
    let mut n = 0u64;
    let mut buffer = vec![0u8; 1024 * 1024];
    loop {
        let count = r.read(&mut buffer)?;
        n = n
            .checked_add(count as u64)
            .context("uncompressed size overflow")?;
        let elapsed = started.elapsed();
        if count == 0 || last_report.elapsed().as_secs() >= 3 {
            let seconds = elapsed.as_secs_f64().max(0.001);
            let progress = if count == 0 {
                "100.0%".to_owned()
            } else if let Some(total) = estimate.filter(|&total| total > 0) {
                format!("{:.1}%", (n as f64 * 100.0 / total as f64).min(99.0))
            } else {
                "unknown".to_owned()
            };
            eprintln!("index_progress mate={mate} estimated={progress} decoded={:.2} MiB elapsed={seconds:.1}s rate={:.1} MiB/s{}", n as f64 / 1048576.0, n as f64 / 1048576.0 / seconds, if count == 0 { " scan_complete" } else { "" });
            last_report = Instant::now();
        }
        if count == 0 {
            break;
        }
    }
    Ok((r, n))
}
/// Find a four-line FASTQ record near an arbitrary uncompressed offset.
/// Inputs are assumed to contain valid records with unique read IDs.
fn find_record(
    input: &mut (impl Read + Seek + ?Sized),
    start: u64,
    end: u64,
    wanted: Option<&[u8]>,
) -> Result<Option<(u64, Vec<u8>)>> {
    use std::collections::VecDeque;
    // Begin one byte before the requested range so that a record header
    // exactly at `start` is not discarded when skipping a partial line.
    let seek = start.saturating_sub(1);
    input.seek(SeekFrom::Start(seek))?;
    let mut r = BufReader::with_capacity(1024 * 1024, input);
    let mut pos = seek;
    let mut line = Vec::new();
    if start > 0 {
        let n = r.read_until(b'\n', &mut line)?;
        pos += n as u64;
    }
    let mut pending: VecDeque<(u64, Vec<u8>)> = VecDeque::new();
    loop {
        while pending.len() < 4 {
            let mut line = Vec::new();
            let off = pos;
            let n = r.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            };
            pos += n as u64;
            pending.push_back((off, line));
        }
        if pending.len() < 4 || pending[0].0 >= end {
            break;
        }
        let h = &pending[0].1;
        let valid = h.starts_with(b"@") && h.len() > 1 && pending[2].1.starts_with(b"+");
        if valid {
            let id = h.split(|b| b.is_ascii_whitespace()).next().unwrap();
            let id = id
                .strip_suffix(b"/1")
                .or_else(|| id.strip_suffix(b"/2"))
                .or_else(|| id.strip_suffix(b"/3"))
                .unwrap_or(id);
            let off = pending[0].0;
            if id.len() > 1 && wanted.is_none_or(|w| w == id) {
                return Ok(Some((off, id.to_vec())));
            }
            for _ in 0..4 {
                pending.pop_front();
            }
        } else {
            pending.pop_front();
        }
    }
    Ok(None)
}

/// Search outward from the predicted offset, retaining the entire original
/// search window. Each probe reads forwards because gzip cannot be decoded
/// backwards; expanding the probes limits repeated seeks when the estimate is
/// inaccurate.
fn find_record_near(
    input: &mut (impl Read + Seek + ?Sized),
    start: u64,
    end: u64,
    predicted: u64,
    wanted: &[u8],
    initial_span: u64,
) -> Result<Option<(u64, Vec<u8>)>> {
    if start > end || initial_span == 0 {
        bail!("invalid boundary search range")
    }
    let center = predicted.clamp(start, end);
    let (mut left, mut right, mut span) = (center, center, initial_span);
    while left > start || right < end {
        let next_right = right.saturating_add(span).min(end);
        if next_right > right {
            if let Some(result) = find_record(input, right, next_right, Some(wanted))? {
                return Ok(Some(result));
            }
            right = next_right;
        }
        let next_left = left.saturating_sub(span).max(start);
        if next_left < left {
            if let Some(result) = find_record(input, next_left, left, Some(wanted))? {
                return Ok(Some(result));
            }
            left = next_left;
        }
        span = span.saturating_mul(2);
    }
    Ok(None)
}
pub(super) fn build_index(
    r1: &Path,
    r2: &Path,
    extras: &[PathBuf],
    out: &Path,
    chunk_spec: &str,
    threads: u32,
    window: u64,
) -> Result<()> {
    if threads < 1 || window < 1 {
        bail!("threads and search window must be positive")
    }
    fs::create_dir_all(out)?;
    if out.join("manifest.json").exists() {
        bail!("manifest already exists; choose a new output directory")
    }
    let start = Instant::now();
    let before1 = fingerprint(r1, "input-001.gzidx".into(), 0)?;
    let before2 = fingerprint(r2, "input-002.gzidx".into(), 0)?;
    let before_extra: Vec<_> = extras
        .iter()
        .enumerate()
        .map(|(i, p)| fingerprint(p, format!("input-{:03}.gzidx", i + 3), 0))
        .collect::<Result<_>>()?;
    let chunks = if let Some(size) = chunk_spec.strip_prefix("size:") {
        let size: u64 = size.parse().context("invalid chunk size")?;
        if size == 0 {
            bail!("chunk size must be positive")
        }
        usize::try_from(before1.size.max(before2.size).div_ceil(size)).context("too many chunks")?
    } else {
        chunk_spec.parse::<usize>().context("invalid chunk count")?
    };
    if !(1..=256).contains(&chunks) {
        bail!("chunk count {chunks} is outside the supported range 1..=256; increase chunk size")
    }
    eprintln!("building gzip recovery points backend=rapidgzip without scanning FASTQ IDs");
    let scan_started = Instant::now();
    let ((mut ra, oa), (mut rb, ob), mut extra_readers) =
        std::thread::scope(|scope| -> Result<_> {
            let a = scope.spawn(|| build_dense(r1, threads, "input-001"));
            let b = scope.spawn(|| build_dense(r2, threads, "input-002"));
            let extra: Vec<_> = extras
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    scope.spawn(move || build_dense(p, threads, &format!("input-{:03}", i + 3)))
                })
                .collect();
            Ok((
                a.join()
                    .map_err(|_| anyhow::anyhow!("R1 worker panicked"))??,
                b.join()
                    .map_err(|_| anyhow::anyhow!("R2 worker panicked"))??,
                extra
                    .into_iter()
                    .map(|t| {
                        t.join()
                            .map_err(|_| anyhow::anyhow!("extra FASTQ worker panicked"))?
                    })
                    .collect::<Result<Vec<_>>>()?,
            ))
        })?;
    let scan_seconds = scan_started.elapsed().as_secs_f64();
    let after1 = fingerprint(r1, "input-001.gzidx".into(), oa)?;
    let after2 = fingerprint(r2, "input-002.gzidx".into(), ob)?;
    if (before1.size, before1.modified_ns, &before1.edge_sha256)
        != (after1.size, after1.modified_ns, &after1.edge_sha256)
        || (before2.size, before2.modified_ns, &before2.edge_sha256)
            != (after2.size, after2.modified_ns, &after2.edge_sha256)
    {
        bail!("input changed during indexing")
    }
    let mut extra_inputs = Vec::with_capacity(extras.len());
    for (i, (p, (_, size))) in extras.iter().zip(&extra_readers).enumerate() {
        let after = fingerprint(p, before_extra[i].index.clone(), *size)?;
        let before = &before_extra[i];
        if (before.size, before.modified_ns, &before.edge_sha256)
            != (after.size, after.modified_ns, &after.edge_sha256)
        {
            bail!("extra FASTQ changed during indexing: {}", p.display())
        }
        if *size == 0 {
            bail!("empty extra FASTQ: {}", p.display())
        }
        extra_inputs.push(after);
    }
    if oa == 0 || ob == 0 {
        bail!("empty FASTQ")
    }
    eprintln!("chunk_count={chunks} R1_decoded_bytes={oa} R2_decoded_bytes={ob}");
    let (mut boundaries, mut last1, mut last2) = (Vec::new(), None, None);
    let (mut r1_search_seconds, mut r2_search_seconds) = (0.0, 0.0);
    for i in 0..chunks {
        let a = ((oa as u128 * i as u128) / chunks as u128) as u64;
        let search_started = Instant::now();
        let (off1, id) = find_record(&mut ra, a, oa.min(a.saturating_add(window)), None)?
            .context("no valid R1 record in boundary window")?;
        r1_search_seconds += search_started.elapsed().as_secs_f64();
        let predicted = ((ob as u128 * off1 as u128) / oa as u128) as u64;
        let start2 = predicted.saturating_sub(window);
        let end2 = ob.min(predicted.saturating_add(window));
        let search_started = Instant::now();
        let (off2, _) = find_record_near(&mut rb, start2, end2, predicted, &id, 4 * 1024 * 1024)?
            .with_context(|| {
            format!(
                "R2 ID not found within ±{window} bytes near {predicted}; increase search window"
            )
        })?;
        r2_search_seconds += search_started.elapsed().as_secs_f64();
        if last1.is_some_and(|x| off1 <= x) || last2.is_some_and(|x| off2 <= x) {
            bail!("boundary offsets not strictly increasing")
        }
        last1 = Some(off1);
        last2 = Some(off2);
        boundaries.push(Boundary {
            pair: None,
            uncompressed_offsets: vec![off1, off2],
            checkpoints: vec![None, None],
            read_id: String::from_utf8(id)?,
        });
    }
    if boundaries[0].uncompressed_offsets[0] != 0 || boundaries[0].uncompressed_offsets[1] != 0 {
        bail!("first read pair must match at start of both files")
    }
    boundaries.push(Boundary {
        pair: None,
        uncompressed_offsets: vec![oa, ob],
        checkpoints: vec![None, None],
        read_id: String::new(),
    });
    // Locate the same boundary IDs in every additional input. Interior record
    // synchronization is checked when the chunk is consumed, not here.
    for (i, (reader, size)) in extra_readers.iter_mut().enumerate() {
        let mut previous = None;
        for boundary in boundaries.iter_mut().take(chunks) {
            let predicted =
                ((*size as u128 * boundary.uncompressed_offsets[0] as u128) / oa as u128) as u64;
            let start = predicted.saturating_sub(window);
            let end = (*size).min(predicted.saturating_add(window));
            let (offset, _) = find_record_near(
                reader,
                start,
                end,
                predicted,
                boundary.read_id.as_bytes(),
                4 * 1024 * 1024,
            )?
            .with_context(|| format!("extra FASTQ {} boundary ID not found", i + 1))?;
            if previous.is_some_and(|p| offset <= p) {
                bail!("extra FASTQ boundary offsets not strictly increasing")
            }
            if previous.is_none() && offset != 0 {
                bail!("first read must match at start of extra FASTQ {}", i + 1)
            }
            boundary.uncompressed_offsets.push(offset);
            boundary.checkpoints.push(None);
            previous = Some(offset);
        }
        boundaries[chunks].uncompressed_offsets.push(*size);
        boundaries[chunks].checkpoints.push(None);
    }
    let export_started = Instant::now();
    for (reader, path, offsets) in [
        (
            &mut ra,
            out.join("input-001.gzidx"),
            boundaries
                .iter()
                .map(|b| b.uncompressed_offsets[0])
                .collect::<Vec<_>>(),
        ),
        (
            &mut rb,
            out.join("input-002.gzidx"),
            boundaries
                .iter()
                .map(|b| b.uncompressed_offsets[1])
                .collect::<Vec<_>>(),
        ),
    ] {
        let temp = path.with_extension("gzidx.pending");
        export_sparse(reader, &temp, &offsets)?;
        fs::rename(temp, path)?;
    }
    for (i, (reader, _)) in extra_readers.iter_mut().enumerate() {
        let path = out.join(&extra_inputs[i].index);
        let temp = path.with_extension("gzidx.pending");
        let offsets: Vec<_> = boundaries
            .iter()
            .map(|b| b.uncompressed_offsets[i + 2])
            .collect();
        export_sparse(reader, &temp, &offsets)?;
        fs::rename(temp, &path)?;
        let points = checkpoints(&path)?;
        for boundary in &mut boundaries {
            boundary.checkpoints[i + 2] = nearest(&points, boundary.uncompressed_offsets[i + 2]);
        }
    }
    let c1 = checkpoints(&out.join("input-001.gzidx"))?;
    let c2 = checkpoints(&out.join("input-002.gzidx"))?;
    let export_seconds = export_started.elapsed().as_secs_f64();
    for b in &mut boundaries {
        b.checkpoints[0] = nearest(&c1, b.uncompressed_offsets[0]);
        b.checkpoints[1] = nearest(&c2, b.uncompressed_offsets[1]);
    }
    let mut inputs = vec![after1, after2];
    inputs[0].roles.push("genomic_read_1".into());
    inputs[1].roles.push("genomic_read_2".into());
    inputs.extend(extra_inputs);
    let manifest=Manifest{version:3,description:"Gzip recovery points plus approximate uncompressed-byte-proportional boundaries; only boundary IDs matched.".into(),inputs,pairs:None,chunks,boundaries};
    let tmp = out.join("manifest.json.tmp");
    fs::write(&tmp, serde_json::to_vec_pretty(&manifest)?)?;
    fs::rename(tmp, out.join("manifest.json"))?;
    eprintln!("index completed in {:.2}s", start.elapsed().as_secs_f64());
    let verify_started = Instant::now();
    verify(out, threads)?;
    let verify_seconds = verify_started.elapsed().as_secs_f64();
    eprintln!(
        "event=index_timing scan_seconds={scan_seconds:.3} r1_boundary_seconds={r1_search_seconds:.3} r2_boundary_seconds={r2_search_seconds:.3} export_seconds={export_seconds:.3} verify_seconds={verify_seconds:.3} total_seconds={:.3}",
        start.elapsed().as_secs_f64()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{find_record, find_record_near};
    use std::io::Cursor;

    #[test]
    fn boundary_search_stops_at_first_match() {
        let mut data = b"@target/2 comment\nX?\n+\nI\n@target/2\nA\n+\nI\n".to_vec();
        data.resize(3 * 1024 * 1024, b'x');
        let mut input = Cursor::new(data);
        let result = find_record(&mut input, 0, 3 * 1024 * 1024, Some(b"@target"))
            .unwrap()
            .unwrap();
        assert_eq!(result, (0, b"@target".to_vec()));
        // The buffered reader may prefetch, but must not scan the whole window.
        assert!(input.position() <= 1024 * 1024);
    }

    #[test]
    fn boundary_search_handles_offsets_and_missing_ids() {
        let data = b"@first/1\nAC\n+\nII\n@second/1 comment\nTG\n+\nII\n";
        let offset = data.windows(7).position(|w| w == b"@second").unwrap() as u64;
        let mut input = Cursor::new(data.as_slice());
        assert_eq!(
            find_record(&mut input, 3, data.len() as u64, None).unwrap(),
            Some((offset, b"@second".to_vec()))
        );
        let mut input = Cursor::new(data.as_slice());
        assert_eq!(
            find_record(&mut input, offset, data.len() as u64, Some(b"@second")).unwrap(),
            Some((offset, b"@second".to_vec()))
        );
        let mut input = Cursor::new(data.as_slice());
        assert!(
            find_record(&mut input, 0, data.len() as u64, Some(b"@missing"))
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn outward_search_covers_both_sides_and_exact_probe_boundaries() {
        let mut data = Vec::new();
        let mut records = Vec::new();
        for i in 0..12 {
            let offset = data.len() as u64;
            let id = format!("@read{i:02}");
            data.extend_from_slice(format!("{id}/2 comment\nACGT\n+\nIIII\n").as_bytes());
            records.push((offset, id));
        }
        let end = data.len() as u64;
        for (offset, id) in &records {
            for predicted in [0, offset.saturating_sub(1), *offset, offset + 1, end] {
                for step in [1, 7, 31] {
                    let mut input = Cursor::new(data.as_slice());
                    assert_eq!(
                        find_record_near(&mut input, 0, end, predicted, id.as_bytes(), step)
                            .unwrap(),
                        Some((*offset, id.as_bytes().to_vec())),
                        "offset={offset} predicted={predicted} step={step}"
                    );
                }
            }
        }
        let (offset, id) = &records[5];
        let mut input = Cursor::new(data.as_slice());
        assert!(
            find_record_near(&mut input, 0, *offset, 0, id.as_bytes(), 7)
                .unwrap()
                .is_none()
        );
        let mut input = Cursor::new(data.as_slice());
        assert_eq!(
            find_record_near(&mut input, *offset, end, end, id.as_bytes(), 7).unwrap(),
            Some((*offset, id.as_bytes().to_vec()))
        );
        let mut input = Cursor::new(data.as_slice());
        assert!(
            find_record_near(&mut input, 0, end, end / 2, b"@missing", 7)
                .unwrap()
                .is_none()
        );
    }
}
