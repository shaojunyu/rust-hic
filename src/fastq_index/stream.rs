//! Paired FASTQ validation and aligner-specific streaming.
use super::{fingerprint, open_indexed_reader, rapidgzip, Manifest};
use anyhow::{bail, Context, Result};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Read, Write},
    os::fd::AsRawFd,
    os::unix::fs::{FileExt, OpenOptionsExt},
    path::{Path, PathBuf},
    sync::atomic::{AtomicBool, Ordering},
    thread,
    time::{Duration, Instant},
};

fn open_paired_readers(
    out: &Path,
    chunk: usize,
    threads: u32,
) -> Result<[io::Take<rapidgzip::RapidgzipReader>; 2]> {
    let m: Manifest = serde_json::from_reader(File::open(out.join("manifest.json"))?)?;
    if !m.validate_shape() || chunk >= m.chunks {
        bail!("invalid FASTQ index or chunk number")
    }
    let mut readers = Vec::with_capacity(2);
    for (mate, input) in m.inputs.iter().take(2).enumerate() {
        let fingerprint = fingerprint(
            Path::new(&input.path),
            input.index.clone(),
            input.uncompressed_size,
        )?;
        if (
            fingerprint.size,
            fingerprint.modified_ns,
            &fingerprint.edge_sha256,
        ) != (input.size, input.modified_ns, &input.edge_sha256)
        {
            bail!("input changed: {}", input.path)
        }
        let a = &m.boundaries[chunk];
        let b = &m.boundaries[chunk + 1];
        let start = a.offset(mate).context("missing FASTQ start")?;
        let end = b.offset(mate).context("missing FASTQ end")?;
        let length = end
            .checked_sub(start)
            .context("invalid FASTQ chunk boundaries")?;
        let reader = open_indexed_reader(input, out, start, threads)?;
        readers.push(reader.take(length));
    }
    readers
        .try_into()
        .map_err(|_| anyhow::anyhow!("expected two FASTQ mates"))
}

fn open_extra_readers(
    out: &Path,
    chunk: usize,
    threads: u32,
) -> Result<Vec<io::Take<rapidgzip::RapidgzipReader>>> {
    let m: Manifest = serde_json::from_reader(File::open(out.join("manifest.json"))?)?;
    if !m.validate_shape() || chunk >= m.chunks {
        bail!("invalid FASTQ index or chunk number")
    }
    (2..m.inputs.len())
        .map(|i| open_one(&m, out, chunk, i, threads))
        .collect()
}
fn open_one(
    m: &Manifest,
    out: &Path,
    chunk: usize,
    i: usize,
    threads: u32,
) -> Result<io::Take<rapidgzip::RapidgzipReader>> {
    let input = m.inputs.get(i).context("FASTQ input number out of range")?;
    let fp = fingerprint(
        Path::new(&input.path),
        input.index.clone(),
        input.uncompressed_size,
    )?;
    if (fp.size, fp.modified_ns, &fp.edge_sha256)
        != (input.size, input.modified_ns, &input.edge_sha256)
    {
        bail!("input changed: {}", input.path)
    }
    let start = m.boundaries[chunk]
        .offset(i)
        .context("missing FASTQ start")?;
    let end = m.boundaries[chunk + 1]
        .offset(i)
        .context("missing FASTQ end")?;
    let length = end.checked_sub(start).context("invalid FASTQ boundaries")?;
    Ok(open_indexed_reader(input, out, start, threads)?.take(length))
}
/// Open one indexed input for one chunk; input numbering is zero-based.
pub(crate) fn open_chunk_input(
    out: &Path,
    chunk: usize,
    input: usize,
    threads: u32,
) -> Result<BufReader<io::Take<rapidgzip::RapidgzipReader>>> {
    let m: Manifest = serde_json::from_reader(File::open(out.join("manifest.json"))?)?;
    if !m.validate_shape() || chunk >= m.chunks {
        bail!("invalid FASTQ index or chunk number")
    }
    Ok(BufReader::with_capacity(
        1024 * 1024,
        open_one(&m, out, chunk, input, threads)?,
    ))
}

struct PairedRecords<R: BufRead> {
    readers: [R; 2],
    records: [Vec<u8>; 2],
    extras: Vec<R>,
    extra_records: Vec<Vec<u8>>,
    pairs: u64,
}

impl<R: BufRead> PairedRecords<R> {
    fn new(readers: [R; 2]) -> Self {
        Self {
            readers,
            records: [Vec::new(), Vec::new()],
            extras: Vec::new(),
            extra_records: Vec::new(),
            pairs: 0,
        }
    }

    fn with_extras(mut self, extras: Vec<R>) -> Self {
        self.extra_records = (0..extras.len()).map(|_| Vec::new()).collect();
        self.extras = extras;
        self
    }

    fn next(&mut self) -> Result<bool> {
        let first = read_fastq_for_interleaving(&mut self.readers[0], &mut self.records[0])?;
        let second = read_fastq_for_interleaving(&mut self.readers[1], &mut self.records[1])?;
        match (first, second) {
            (false, false) => {
                for (i, (reader, record)) in self
                    .extras
                    .iter_mut()
                    .zip(&mut self.extra_records)
                    .enumerate()
                {
                    if read_fastq_for_interleaving(reader, record)? {
                        bail!(
                            "extra FASTQ {} has additional records at pair {}",
                            i + 1,
                            self.pairs + 1
                        )
                    }
                }
                Ok(false)
            }
            (true, true) if fastq_id(&self.records[0]) == fastq_id(&self.records[1]) => {
                for (i, (reader, record)) in self
                    .extras
                    .iter_mut()
                    .zip(&mut self.extra_records)
                    .enumerate()
                {
                    if !read_fastq_for_interleaving(reader, record)? {
                        bail!("extra FASTQ {} ends before pair {}", i + 1, self.pairs + 1)
                    }
                    if fastq_id(record) != fastq_id(&self.records[0]) {
                        bail!(
                            "extra FASTQ {} ID differs at pair {}",
                            i + 1,
                            self.pairs + 1
                        )
                    }
                }
                self.pairs = self
                    .pairs
                    .checked_add(1)
                    .context("FASTQ pair count overflow")?;
                Ok(true)
            }
            (true, true) => bail!("FASTQ mate IDs differ at pair {}", self.pairs + 1),
            _ => bail!("FASTQ mate counts differ at pair {}", self.pairs + 1),
        }
    }
}

type IndexedMate = BufReader<io::Take<rapidgzip::RapidgzipReader>>;

pub(crate) struct PairedFastqReader {
    paired: PairedRecords<IndexedMate>,
}

pub(crate) struct FastqPair {
    pub name: Vec<u8>,
    pub seq1: Vec<u8>,
    pub qual1: Vec<u8>,
    pub seq2: Vec<u8>,
    pub qual2: Vec<u8>,
}

impl PairedFastqReader {
    pub fn open(index: &Path, chunk: usize) -> Result<Self> {
        Ok(Self {
            paired: PairedRecords::new(
                open_paired_readers(index, chunk, 1)?
                    .map(|r| BufReader::with_capacity(128 * 1024, r)),
            ),
        })
    }

    pub fn next_pair(&mut self) -> Result<Option<FastqPair>> {
        let pair = self.paired.read_pair()?;
        if pair.is_none() {
            self.paired.check_end()?;
        }
        Ok(pair)
    }
}

impl<R: BufRead> PairedRecords<R> {
    fn read_pair(&mut self) -> Result<Option<FastqPair>> {
        if !self.next()? {
            return Ok(None);
        }
        Ok(Some(pair_from_records(&self.records)?))
    }
}

fn pair_from_records(records: &[Vec<u8>; 2]) -> Result<FastqPair> {
    fn parts(record: &[u8]) -> Result<(Vec<u8>, Vec<u8>)> {
        let mut lines = record.split(|&b| b == b'\n');
        let _ = lines.next();
        let seq = lines.next().context("missing FASTQ sequence")?;
        let _ = lines.next();
        let qual = lines.next().context("missing FASTQ quality")?;
        Ok((
            seq.strip_suffix(b"\r").unwrap_or(seq).to_vec(),
            qual.strip_suffix(b"\r").unwrap_or(qual).to_vec(),
        ))
    }
    let (seq1, qual1) = parts(&records[0])?;
    let (seq2, qual2) = parts(&records[1])?;
    Ok(FastqPair {
        name: fastq_id(&records[0])[1..].to_vec(),
        seq1,
        qual1,
        seq2,
        qual2,
    })
}

pub(crate) struct InterleavedFastq<R> {
    input: R,
    records: [Vec<u8>; 2],
}

impl<R: BufRead> InterleavedFastq<R> {
    pub(crate) fn new(input: R) -> Self {
        Self {
            input,
            records: Default::default(),
        }
    }

    fn next_records(&mut self) -> Result<Option<&[Vec<u8>; 2]>> {
        if !read_fastq_for_interleaving(&mut self.input, &mut self.records[0])? {
            return Ok(None);
        }
        if !read_fastq_for_interleaving(&mut self.input, &mut self.records[1])? {
            bail!("FASTQ stream ended before the second mate");
        }
        if fastq_id(&self.records[0]) != fastq_id(&self.records[1]) {
            bail!("FASTQ mate IDs differ in interleaved stream");
        }
        Ok(Some(&self.records))
    }

    pub(crate) fn next_pair(&mut self) -> Result<Option<FastqPair>> {
        self.next_records()?.map(pair_from_records).transpose()
    }
}

impl PairedRecords<IndexedMate> {
    fn open_split(index: &Path, chunk: usize, threads: u32) -> Result<Self> {
        const BUFFER: usize = 128 * 1024;
        let extras = open_extra_readers(index, chunk, threads)?
            .into_iter()
            .map(|r| BufReader::with_capacity(BUFFER, r))
            .collect();
        Ok(Self::new(
            open_paired_readers(index, chunk, threads)?
                .map(|r| BufReader::with_capacity(BUFFER, r)),
        )
        .with_extras(extras))
    }

    fn check_end(&self) -> Result<()> {
        if self
            .readers
            .iter()
            .chain(&self.extras)
            .any(|r| r.get_ref().limit() != 0)
        {
            bail!("truncated FASTQ chunk");
        }
        Ok(())
    }
}

/// Stream the two mates as interleaved FASTQ for BWA's paired mode.
pub(crate) fn stream_paired<W: Write>(
    out: &Path,
    chunk: usize,
    output: W,
    cancel: &AtomicBool,
) -> Result<u64> {
    stream_paired_with_threads(out, chunk, output, cancel, 1)
}

pub(crate) fn stream_paired_with_threads<W: Write>(
    out: &Path,
    chunk: usize,
    output: W,
    cancel: &AtomicBool,
    threads: u32,
) -> Result<u64> {
    let mut paired = PairedRecords::new(
        open_paired_readers(out, chunk, threads)?
            .map(|reader| BufReader::with_capacity(4 * 1024 * 1024, reader)),
    );
    let mut writer = BufWriter::with_capacity(4 * 1024 * 1024, output);
    let started = Instant::now();
    let mut logged = 0u64;
    loop {
        if cancel.load(Ordering::Relaxed) {
            bail!("FASTQ stream cancelled")
        }
        if !paired.next().with_context(|| format!("chunk {chunk}"))? {
            if paired
                .readers
                .iter()
                .chain(paired.extras.iter())
                .any(|r| r.get_ref().limit() != 0)
            {
                bail!("truncated FASTQ chunk")
            }
            writer.flush()?;
            return Ok(paired.pairs);
        }
        writer.write_all(&paired.records[0])?;
        writer.write_all(&paired.records[1])?;
        if paired.pairs >= logged + 5_000_000 {
            logged = paired.pairs;
            let secs = started.elapsed().as_secs_f64().max(0.001);
            eprintln!(
                "event=fastq_reader_progress pairs={} threads={} elapsed_s={:.1} rate={:.0}/s",
                paired.pairs,
                threads,
                secs,
                paired.pairs as f64 / secs
            );
        }
    }
}

/// Feed validated mates to two named pipes. A lagging consumer may require
/// disk-backed spill: Chromap can read a large batch from one FIFO before the
/// other, so a fixed-size in-memory queue would deadlock.
pub(crate) fn stream_split(
    out: &Path,
    chunk: usize,
    paths: [&Path; 2],
    cancel: &AtomicBool,
    threads: u32,
) -> Result<[u64; 2]> {
    stream_mates(paths, cancel, false, || {
        let mut paired = PairedRecords::open_split(out, chunk, threads)?;
        Ok(
            move |consume: &mut dyn FnMut(&[Vec<u8>; 2]) -> Result<()>| {
                if !paired.next().with_context(|| format!("chunk {chunk}"))? {
                    paired.check_end()?;
                    return Ok(false);
                }
                consume(&paired.records)?;
                Ok(true)
            },
        )
    })
}

pub(crate) fn forward_interleaved<R: BufRead, W: Write>(
    input: R,
    output: W,
    cancel: &AtomicBool,
) -> Result<u64> {
    let mut input = InterleavedFastq::new(input);
    let mut output = BufWriter::with_capacity(128 * 1024, output);
    let mut pairs = 0;
    while let Some(records) = input.next_records()? {
        if cancel.load(Ordering::Acquire) {
            bail!("FASTQ stream cancelled");
        }
        for record in records {
            output.write_all(record)?;
        }
        pairs += 1;
    }
    output.flush()?;
    Ok(pairs)
}

pub(crate) fn split_interleaved<R: BufRead>(
    input: R,
    paths: [&Path; 2],
    cancel: &AtomicBool,
) -> Result<u64> {
    let mut input = InterleavedFastq::new(input);
    let mut pairs = 0;
    stream_mates(paths, cancel, true, || {
        Ok(|consume: &mut dyn FnMut(&[Vec<u8>; 2]) -> Result<()>| {
            let Some(records) = input.next_records()? else {
                return Ok(false);
            };
            consume(records)?;
            pairs += 1;
            Ok(true)
        })
    })?;
    Ok(pairs)
}

fn stream_mates<F>(
    paths: [&Path; 2],
    cancel: &AtomicBool,
    memory_only: bool,
    source: impl FnOnce() -> Result<F>,
) -> Result<[u64; 2]>
where
    F: FnMut(&mut dyn FnMut(&[Vec<u8>; 2]) -> Result<()>) -> Result<bool>,
{
    const BUFFER_SIZE: usize = 128 * 1024;
    struct Spill {
        writer: BufWriter<File>,
        read: u64,
        written: u64,
    }
    struct Mate {
        path: PathBuf,
        writer: Option<File>,
        buffer: Vec<u8>,
        start: usize,
        spill: Option<Spill>,
        written: u64,
        done: bool,
    }
    impl Mate {
        fn append(&mut self, record: &[u8], scratch: &Path, memory_only: bool) -> Result<()> {
            if self.start == self.buffer.len() && self.spill.is_none() {
                self.buffer.clear();
                self.start = 0;
            }
            if self.spill.is_none() && self.buffer.len() - self.start < BUFFER_SIZE {
                self.buffer.extend_from_slice(record);
            } else {
                if self.spill.is_none() {
                    let file = if memory_only {
                        let fd = unsafe {
                            libc::memfd_create(c"rust-hic-mate-buffer".as_ptr(), libc::MFD_CLOEXEC)
                        };
                        if fd < 0 {
                            return Err(io::Error::last_os_error())
                                .context("create anonymous mate buffer");
                        }
                        use std::os::fd::FromRawFd;
                        unsafe { File::from_raw_fd(fd) }
                    } else {
                        tempfile::tempfile_in(scratch).context("create FASTQ spill file")?
                    };
                    self.spill = Some(Spill {
                        writer: BufWriter::with_capacity(BUFFER_SIZE, file),
                        read: 0,
                        written: 0,
                    });
                }
                let spill = self.spill.as_mut().expect("spill created");
                spill
                    .writer
                    .write_all(record)
                    .context("write FASTQ spill file")?;
                spill.written = spill
                    .written
                    .checked_add(record.len() as u64)
                    .context("FASTQ spill size overflow")?;
            }
            Ok(())
        }
        fn load_spill(&mut self) -> Result<()> {
            if self.start != self.buffer.len() {
                return Ok(());
            }
            let Some(spill) = &mut self.spill else {
                return Ok(());
            };
            spill.writer.flush().context("flush FASTQ spill file")?;
            let n = ((spill.written - spill.read).min(BUFFER_SIZE as u64)) as usize;
            self.buffer.resize(n, 0);
            let mut got = 0;
            while got < n {
                let count = spill
                    .writer
                    .get_ref()
                    .read_at(&mut self.buffer[got..], spill.read + got as u64)
                    .context("read FASTQ spill file")?;
                if count == 0 {
                    bail!("truncated FASTQ spill file")
                }
                got += count;
            }
            self.start = 0;
            spill.read += n as u64;
            if spill.read == spill.written {
                self.spill = None;
            }
            Ok(())
        }
        fn needs_input(&self) -> bool {
            self.start == self.buffer.len() && self.spill.is_none()
        }
    }
    let make = |path: &Path| Mate {
        path: path.to_owned(),
        writer: None,
        buffer: Vec::with_capacity(BUFFER_SIZE),
        start: 0,
        spill: None,
        written: 0,
        done: false,
    };
    let mut mates = [make(paths[0]), make(paths[1])];
    let scratch = paths[0]
        .parent()
        .context("FASTQ pipe has no parent directory")?;
    // Connect both readers before validating records. Otherwise an error in
    // the initial buffer can leave fastp blocked opening a FIFO forever.
    for mate in &mut mates {
        loop {
            if cancel.load(Ordering::Relaxed) {
                bail!("FASTQ stream cancelled")
            }
            match std::fs::OpenOptions::new()
                .write(true)
                .custom_flags(libc::O_NONBLOCK)
                .open(&mate.path)
            {
                Ok(file) => {
                    mate.writer = Some(file);
                    break;
                }
                Err(error) if error.raw_os_error() == Some(libc::ENXIO) => {
                    thread::sleep(Duration::from_millis(1));
                }
                Err(error) => {
                    return Err(error).with_context(|| format!("open {}", mate.path.display()))
                }
            }
        }
    }
    // Opening the indexed inputs can fail too. Connect the pipes first so
    // dropping their writers signals EOF to both consumers on any error.
    let mut next = source()?;
    let mut eof = false;
    loop {
        if cancel.load(Ordering::Relaxed) {
            bail!("FASTQ stream cancelled")
        }
        let mut progressed = false;
        for mate in &mut mates {
            mate.load_spill()?;
        }
        if !eof && mates.iter().any(Mate::needs_input) {
            // Fill both mates together while one side needs more input; the
            // slower side spills to disk once its memory buffer is full.
            let needy = [mates[0].needs_input(), mates[1].needs_input()];
            while (0..2).any(|i| needy[i] && mates[i].buffer.len() - mates[i].start < BUFFER_SIZE) {
                if cancel.load(Ordering::Relaxed) {
                    bail!("FASTQ stream cancelled")
                }
                if !next(&mut |records| {
                    for (mate, record) in mates.iter_mut().zip(records) {
                        mate.append(record, scratch, memory_only)?;
                    }
                    Ok(())
                })? {
                    eof = true;
                    break;
                }
            }
            progressed = true;
        }
        for mate in &mut mates {
            if mate.done {
                continue;
            }
            if mate.writer.is_none() {
                match std::fs::OpenOptions::new()
                    .write(true)
                    .custom_flags(libc::O_NONBLOCK)
                    .open(&mate.path)
                {
                    Ok(file) => {
                        mate.writer = Some(file);
                        progressed = true;
                    }
                    Err(error) if error.raw_os_error() == Some(libc::ENXIO) => continue,
                    Err(error) => {
                        return Err(error).with_context(|| format!("open {}", mate.path.display()))
                    }
                }
            }
            if mate.start == mate.buffer.len() {
                if eof && mate.spill.is_none() {
                    mate.writer.take();
                    mate.done = true;
                    progressed = true;
                }
                continue;
            }
            match mate
                .writer
                .as_mut()
                .expect("writer opened")
                .write(&mate.buffer[mate.start..])
            {
                Ok(0) => bail!("zero-length write to FASTQ pipe"),
                Ok(n) => {
                    mate.start += n;
                    mate.written = mate
                        .written
                        .checked_add(n as u64)
                        .context("FASTQ byte count overflow")?;
                    progressed = true;
                }
                Err(error)
                    if matches!(
                        error.kind(),
                        io::ErrorKind::WouldBlock | io::ErrorKind::Interrupted
                    ) => {}
                Err(error) => return Err(error).context("write FASTQ pipe"),
            }
        }
        if mates.iter().all(|mate| mate.done) {
            return Ok([mates[0].written, mates[1].written]);
        }
        if !progressed {
            let mut fds: Vec<_> = mates
                .iter()
                .filter(|mate| mate.start < mate.buffer.len())
                .filter_map(|mate| mate.writer.as_ref())
                .map(|file| libc::pollfd {
                    fd: file.as_raw_fd(),
                    events: libc::POLLOUT,
                    revents: 0,
                })
                .collect();
            if fds.is_empty() {
                thread::sleep(Duration::from_millis(25));
            } else {
                let rc = unsafe { libc::poll(fds.as_mut_ptr(), fds.len() as libc::nfds_t, 25) };
                if rc < 0 {
                    let error = io::Error::last_os_error();
                    if error.kind() != io::ErrorKind::Interrupted {
                        return Err(error).context("poll FASTQ pipes");
                    }
                }
            }
        }
    }
}

/// Randomly sample complete tuples from the beginning of each indexed chunk.
pub(crate) fn sample_pairs(index: &Path, outputs: &[&Path]) -> Result<usize> {
    const MAX_SAMPLE: usize = 131_072;
    let manifest: Manifest = serde_json::from_reader(File::open(index.join("manifest.json"))?)?;
    if !manifest.validate_shape()
        || manifest.inputs.len() != outputs.len()
        || !(2..=3).contains(&outputs.len())
    {
        bail!("invalid FASTQ index for raw QC sampling");
    }
    let mut writers = outputs
        .iter()
        .map(|p| File::create(p).map(BufWriter::new))
        .collect::<io::Result<Vec<_>>>()?;
    let mut sampled = 0;
    let mut seed = 0x6a09_e667_f3bc_c909u64;
    for chunk in 0..manifest.chunks {
        let quota =
            MAX_SAMPLE / manifest.chunks + usize::from(chunk < MAX_SAMPLE % manifest.chunks);
        let mut paired = PairedRecords::open_split(index, chunk, 1)?;
        // Select without replacement from the first 2 * quota records. Record
        // positions are shared by all mates, and no reads are buffered for sampling.
        let mut slots = 2 * quota;
        let mut remaining = quota;
        while remaining > 0
            && paired
                .next()
                .with_context(|| format!("sample chunk {chunk}"))?
        {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            if seed % slots as u64 >= remaining as u64 {
                slots -= 1;
                continue;
            }
            for (writer, record) in writers
                .iter_mut()
                .zip(paired.records.iter().chain(&paired.extra_records))
            {
                writer.write_all(record)?;
            }
            sampled += 1;
            remaining -= 1;
            slots -= 1;
        }
        if remaining > 0 {
            paired.check_end()?;
        }
    }
    for writer in &mut writers {
        writer.flush()?;
    }
    Ok(sampled)
}

fn read_fastq_for_interleaving<R: BufRead>(reader: &mut R, record: &mut Vec<u8>) -> Result<bool> {
    record.clear();
    let mut offsets = [0usize; 5];
    for i in 0..4 {
        let n = reader.read_until(b'\n', record)?;
        if n == 0 {
            if i == 0 {
                return Ok(false);
            }
            bail!("truncated FASTQ record")
        }
        offsets[i + 1] = record.len();
    }
    let line = |i: usize| {
        let value = &record[offsets[i]..offsets[i + 1]];
        let value = value.strip_suffix(b"\n").unwrap_or(value);
        value.strip_suffix(b"\r").unwrap_or(value)
    };
    if !line(0).starts_with(b"@") || !line(2).starts_with(b"+") || line(1).len() != line(3).len() {
        bail!("invalid FASTQ record")
    }
    if !record.ends_with(b"\n") {
        record.push(b'\n');
    }
    Ok(true)
}

fn fastq_id(record: &[u8]) -> &[u8] {
    let id = record
        .split(|b| b.is_ascii_whitespace())
        .next()
        .unwrap_or_default();
    id.strip_suffix(b"/1")
        .or_else(|| id.strip_suffix(b"/2"))
        .or_else(|| id.strip_suffix(b"/3"))
        .unwrap_or(id)
}

#[cfg(test)]
mod tests {
    use super::{fastq_id, read_fastq_for_interleaving, PairedRecords};
    use std::io::Cursor;

    #[test]
    fn interleaved_records_normalize_mate_ids_and_terminate_lines() {
        let mut first = Cursor::new(b"@read/1 extra\r\nACGT\r\n+\r\nIIII\r\n".as_slice());
        let mut second = Cursor::new(b"@read/2\nACGT\n+\nIIII".as_slice());
        let (mut a, mut b) = (Vec::new(), Vec::new());
        assert!(read_fastq_for_interleaving(&mut first, &mut a).unwrap());
        assert!(read_fastq_for_interleaving(&mut second, &mut b).unwrap());
        assert_eq!(fastq_id(&a), fastq_id(&b));
        assert!(b.ends_with(b"IIII\n"));
        assert!(!read_fastq_for_interleaving(&mut first, &mut a).unwrap());
        assert!(!read_fastq_for_interleaving(&mut second, &mut b).unwrap());
    }

    #[test]
    fn interleaved_records_reject_truncation_and_bad_quality() {
        for input in [
            b"@read\nACGT\n+\n".as_slice(),
            b"@read\nACGT\n+\nIII\n".as_slice(),
        ] {
            assert!(read_fastq_for_interleaving(&mut Cursor::new(input), &mut Vec::new()).is_err());
        }
    }

    #[test]
    fn paired_records_reject_internal_mismatches_and_missing_mates() {
        let first = b"@first/1\nAC\n+\nII\n@second/1\nGT\n+\nII\n";
        for second in [
            b"@first/2\nAC\n+\nII\n@wrong/2\nGT\n+\nII\n".as_slice(),
            b"@first/2\nAC\n+\nII\n".as_slice(),
        ] {
            let mut pairs =
                PairedRecords::new([Cursor::new(first.as_slice()), Cursor::new(second)]);
            assert!(pairs.next().unwrap());
            assert!(pairs.next().is_err());
        }
    }
}
