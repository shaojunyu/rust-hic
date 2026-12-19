//! CLI for building a paired FASTQ index.
use super::IndexArgs;
use crate::mapping::align;
use anyhow::{bail, Context, Result};
use std::{
    env,
    fs::{self, OpenOptions},
    io::{self, Write},
};

pub(crate) fn parse_chunk_size(value: &std::ffi::OsStr) -> Result<u64> {
    let value = value.to_str().context("invalid chunk size")?.trim();
    let split = value
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(value.len());
    let number: u64 = value[..split].parse().context("invalid chunk size")?;
    let multiplier = match value[split..].to_ascii_uppercase().as_str() {
        "" | "B" => 1,
        "K" | "KB" => 1_000,
        "M" | "MB" => 1_000_000,
        "G" | "GB" => 1_000_000_000,
        "KIB" => 1024,
        "MIB" => 1024 * 1024,
        "GIB" => 1024 * 1024 * 1024,
        _ => bail!("invalid chunk size unit; use B, KB, MB, GB, KiB, MiB, or GiB"),
    };
    let size = number
        .checked_mul(multiplier)
        .context("chunk size is too large")?;
    if size == 0 {
        bail!("chunk size must be positive")
    }
    Ok(size)
}
fn format_bytes(bytes: u64) -> String {
    for (unit, divisor) in [
        ("GiB", 1u64 << 30),
        ("MiB", 1u64 << 20),
        ("KiB", 1u64 << 10),
    ] {
        if bytes >= divisor {
            return format!("{:.2} {unit}", bytes as f64 / divisor as f64);
        }
    }
    format!("{bytes} bytes")
}
pub(crate) fn run(args: IndexArgs) -> Result<()> {
    let mut fastq = align::FastqConfig::for_index(args.read1, args.read2);
    let output = args.output.as_path();
    let mut extras = Vec::new();
    for input in &args.extra_reads {
        let path = fs::canonicalize(input)
            .with_context(|| format!("open extra FASTQ {}", input.display()))?;
        if !path.is_file() {
            bail!("extra FASTQ must be a regular file: {}", path.display())
        }
        let mut file = std::fs::File::open(&path)?;
        let mut magic = [0u8; 3];
        std::io::Read::read_exact(&mut file, &mut magic)?;
        if magic != [0x1f, 0x8b, 8] {
            bail!("extra FASTQ is not gzip-compressed: {}", path.display())
        }
        extras.push(path);
    }
    if extras.len() > 62 {
        bail!("at most 62 extra FASTQ files are supported")
    }
    fastq.chunks = args.chunks;
    if let Some(size) = &args.chunk_size {
        fastq.chunk_size_bytes = parse_chunk_size(size.as_ref())?;
    }
    fastq.index_threads_per_mate = args.threads_per_mate;
    fastq.index_search_mib = args.search_mib;
    align::resolve_index(&mut fastq, &env::current_dir()?)?;
    use std::os::unix::fs::MetadataExt;
    let mut identities = std::collections::HashSet::new();
    for path in [&fastq.read1, &fastq.read2]
        .into_iter()
        .chain(extras.iter())
    {
        let meta = fs::metadata(path)?;
        if !identities.insert((meta.dev(), meta.ino())) {
            bail!("FASTQ inputs must refer to distinct files")
        }
    }
    let indexer = env::current_exe()?;
    match fs::create_dir(output) {
        Ok(()) => {}
        Err(error) if error.kind() == io::ErrorKind::AlreadyExists && output.is_dir() => {}
        Err(error) => return Err(error).context("create index directory"),
    }
    let output = fs::canonicalize(output)?;
    let names = [
        "manifest.json",
        "manifest.json.tmp",
        "r1.gzidx",
        "r2.gzidx",
        "r1.gzidx.pending",
        "r2.gzidx.pending",
    ]
    .into_iter()
    .map(str::to_owned)
    .chain((1..=extras.len() + 2).flat_map(|i| {
        [
            format!("input-{i:03}.gzidx"),
            format!("input-{i:03}.gzidx.pending"),
        ]
    }));
    for name in names {
        let path = output.join(name);
        match fs::symlink_metadata(&path) {
            Ok(_) => bail!("index output already exists: {}", path.display()),
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error).with_context(|| format!("check {}", path.display())),
        }
    }
    OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output.join("index.log"))
        .context("create index.log (already exists or cannot be created)")?;
    let r1_bytes = fs::metadata(&fastq.read1)?.len();
    let r2_bytes = fs::metadata(&fastq.read2)?.len();
    let (strategy, expected_chunks) = match fastq.chunks {
        Some(n) => (format!("fixed chunk count: {n}"), n as u64),
        None => (
            format!(
                "target compressed chunk size: {} bytes ({})",
                fastq.chunk_size_bytes,
                format_bytes(fastq.chunk_size_bytes)
            ),
            r1_bytes.max(r2_bytes).div_ceil(fastq.chunk_size_bytes),
        ),
    };
    let summary = format!("Indexing paired FASTQ files\n  Input 001: {} ({r1_bytes} compressed bytes)\n  Input 002: {} ({r2_bytes} compressed bytes)\n  Splitting: {strategy}\n  Estimated chunks: {expected_chunks}\n  Indexing threads: {} per FASTQ\n  Output: {}\n", fastq.read1.display(), fastq.read2.display(), fastq.index_threads_per_mate, output.display());
    eprint!("{summary}");
    OpenOptions::new()
        .append(true)
        .open(output.join("index.log"))?
        .write_all(summary.as_bytes())?;
    if extras.is_empty() {
        align::index(
            &mut fastq,
            &indexer,
            &output,
            &output.join("index.log"),
            true,
            false,
            false,
        )?;
    } else {
        let chunk_spec = fastq
            .chunks
            .map(|n| n.to_string())
            .unwrap_or_else(|| format!("size:{}", fastq.chunk_size_bytes));
        let mut cmd = std::process::Command::new(&indexer);
        cmd.args(["index", "--internal", "build-multi"])
            .arg(&fastq.read1)
            .arg(&fastq.read2)
            .arg(&output)
            .arg(chunk_spec)
            .arg(fastq.index_threads_per_mate.to_string())
            .arg(fastq.index_search_mib.to_string())
            .args(&extras);
        let status = align::run_index_command(&mut cmd, &output.join("index.log"), true, true)?;
        if !status.success() {
            bail!("FASTQ index failed: {status}")
        }
        let manifest: serde_json::Value =
            serde_json::from_reader(std::fs::File::open(output.join("manifest.json"))?)?;
        fastq.chunks = Some(
            manifest["chunks"]
                .as_u64()
                .context("missing index chunk count")? as usize,
        );
    }
    let complete = format!(
        "Index complete: {} chunks\n",
        fastq.chunks.context("missing index chunk count")?
    );
    eprint!("{complete}");
    OpenOptions::new()
        .append(true)
        .open(output.join("index.log"))?
        .write_all(complete.as_bytes())?;
    println!("{}", output.display());
    Ok(())
}
