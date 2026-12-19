//! Optional paired-end preprocessing of indexed bulk FASTQ chunks.
use crate::fastq_index::{sample_pairs, stream_paired};
use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use std::{
    env, fs,
    os::unix::fs::PermissionsExt,
    path::{Path, PathBuf},
    process::{ChildStdout, Command, Stdio},
    sync::atomic::AtomicBool,
    thread,
};

#[derive(Clone, Deserialize, Serialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct Config {
    pub(super) enabled: bool,
    executable: PathBuf,
    pub(crate) threads: usize,
    detect_adapter_for_pe: bool,
    length_required: usize,
    adapter_sequence: Option<String>,
    adapter_sequence_r2: Option<String>,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            enabled: true,
            executable: "fastp".into(),
            threads: 4,
            detect_adapter_for_pe: false,
            length_required: 30,
            adapter_sequence: None,
            adapter_sequence_r2: None,
        }
    }
}

pub(crate) fn resolve_executable(base: &Path, executable: &Path, label: &str) -> Result<PathBuf> {
    let candidate = base.join(executable);
    let is_executable = |path: &Path| {
        fs::metadata(path).is_ok_and(|m| m.is_file() && m.permissions().mode() & 0o111 != 0)
    };
    let path = if candidate.is_file() || executable.parent() != Some(Path::new("")) {
        candidate
    } else {
        env::split_paths(&env::var_os("PATH").unwrap_or_default())
            .map(|dir| dir.join(executable))
            .find(|path| is_executable(path))
            .with_context(|| {
                format!(
                    "{label} executable '{}' not found on PATH",
                    executable.display()
                )
            })?
    };
    if !is_executable(&path) {
        bail!(
            "{label} executable is not an executable file: {}",
            path.display()
        );
    }
    Ok(path.canonicalize()?)
}

impl Config {
    pub(super) fn resolve(&mut self, base: &Path) -> Result<()> {
        if !(1..=16).contains(&self.threads) {
            bail!("fastp.threads must be between 1 and 16");
        }
        self.executable = resolve_executable(base, &self.executable, "fastp")?;
        Ok(())
    }

    pub(super) fn raw_qc(
        &self,
        index: &Path,
        work: &Path,
        logs: &Path,
    ) -> Result<Option<DetectedAdapters>> {
        self.enabled
            .then(|| {
                raw_qc(
                    &self.executable,
                    index,
                    work,
                    logs,
                    false,
                    self.detect_adapter_for_pe,
                    [
                        self.adapter_sequence.as_deref(),
                        self.adapter_sequence_r2.as_deref(),
                    ],
                )
            })
            .transpose()
    }

    pub(super) fn with_detected(&self, detected: Option<DetectedAdapters>) -> Self {
        let mut config = self.clone();
        if let Some(detected) = detected {
            config.adapter_sequence = config.adapter_sequence.or(detected.read1);
            config.adapter_sequence_r2 = config.adapter_sequence_r2.or(detected.read2);
            if self.detect_adapter_for_pe
                && config.adapter_sequence.is_some()
                && config.adapter_sequence_r2.is_none()
            {
                // fastp otherwise copies the R1 sequence to R2 in streaming mode.
                config.adapter_sequence_r2 = Some(String::new());
            }
        }
        config
    }

    pub(crate) fn stream<T>(
        &self,
        index: &Path,
        chunk: usize,
        logs: &Path,
        suffix: &str,
        cancelled: &AtomicBool,
        consume: impl FnOnce(ChildStdout) -> Result<(T, u64)>,
    ) -> Result<(T, u64)> {
        let prefix = format!("fastp-{chunk:04}{suffix}");
        let json = logs.join(format!("{prefix}.json"));
        let log = logs.join(format!("{prefix}.log"));
        let mut command = Command::new(&self.executable);
        command
            .args(["--stdin", "--interleaved_in", "--stdout"])
            .arg("--json")
            .arg(&json)
            .arg("--html")
            .arg(logs.join(format!("{prefix}.html")))
            .arg("--thread")
            .arg(self.threads.to_string())
            .arg("--length_required")
            .arg(self.length_required.to_string());
        for (flag, sequence) in [
            ("--adapter_sequence", &self.adapter_sequence),
            ("--adapter_sequence_r2", &self.adapter_sequence_r2),
        ] {
            if let Some(sequence) = sequence {
                command.arg(flag).arg(sequence);
            }
        }
        let mut child = command
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(fs::File::create(&log)?)
            .spawn()
            .with_context(|| format!("start fastp {}", self.executable.display()))?;
        let input = child.stdin.take().expect("piped fastp input");
        let output = child.stdout.take().expect("piped fastp output");
        let (result, before) = thread::scope(|scope| -> Result<_> {
            let feeder = scope.spawn(move || stream_paired(index, chunk, input, cancelled));
            let result = consume(output);
            if result.is_err() {
                let _ = child.kill();
            }
            let status = child.wait()?;
            let fed = feeder
                .join()
                .map_err(|_| anyhow::anyhow!("fastp input thread panicked"))?;
            let check_status = || -> Result<()> {
                if !status.success() {
                    bail!("fastp failed: {status}; inspect {}", log.display());
                }
                Ok(())
            };
            match (result, fed) {
                (Ok(result), Ok(before)) => {
                    check_status()?;
                    Ok((result, before))
                }
                (_, Err(error))
                    if !error
                        .downcast_ref::<std::io::Error>()
                        .is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe) =>
                {
                    Err(error).context("feed indexed FASTQ to fastp")
                }
                (Err(error), _) => Err(error),
                (Ok(_), Err(error)) => {
                    check_status()?;
                    Err(error).context("feed indexed FASTQ to fastp")
                }
            }
        })?;
        let report: serde_json::Value = serde_json::from_reader(fs::File::open(&json)?)?;
        let count = |field: &str| {
            report["summary"][field]["total_reads"]
                .as_u64()
                .with_context(|| format!("missing {field} read count in {}", json.display()))
        };
        let after = count("after_filtering")?;
        if count("before_filtering")? != before * 2 || after % 2 != 0 || after > before * 2 {
            bail!("fastp read counts do not match indexed chunk {chunk}");
        }
        if result.1 != after / 2 {
            bail!(
                "aligner read {} pairs but fastp retained {}",
                result.1,
                after / 2
            );
        }
        Ok(result)
    }
}

#[derive(Default, Deserialize, Serialize)]
pub(crate) struct DetectedAdapters {
    sampled_pairs: usize,
    pub(crate) read1: Option<String>,
    pub(crate) read2: Option<String>,
}

/// Run fastp on a raw, synchronized sample without consuming its cleaned output.
#[allow(clippy::too_many_arguments)]
pub(crate) fn raw_qc(
    executable: &Path,
    index: &Path,
    work: &Path,
    logs: &Path,
    barcode_read: bool,
    detect: bool,
    explicit: [Option<&str>; 2],
) -> Result<DetectedAdapters> {
    let sample = tempfile::Builder::new()
        .prefix("raw-qc-")
        .tempdir_in(work)?;
    let paths = ["genomic-1.fastq", "genomic-2.fastq", "barcode.fastq"]
        .map(|name| sample.path().join(name));
    let inputs = &paths[..if barcode_read { 3 } else { 2 }];
    let sampled_pairs = sample_pairs(
        index,
        &inputs.iter().map(PathBuf::as_path).collect::<Vec<_>>(),
    )?;
    let mut result = DetectedAdapters {
        sampled_pairs,
        ..Default::default()
    };
    if sampled_pairs > 0 {
        let mut paired = Command::new(executable);
        paired
            .arg("--in1")
            .arg(&paths[0])
            .arg("--in2")
            .arg(&paths[1]);
        if detect {
            paired.arg("--detect_adapter_for_pe");
        }
        for (flag, sequence) in ["--adapter_sequence", "--adapter_sequence_r2"]
            .into_iter()
            .zip(explicit)
        {
            if let Some(sequence) = sequence {
                paired.arg(flag).arg(sequence);
            }
        }
        let report = raw_report(paired, logs, "fastp-raw")?;
        let sequence = |mate: &str| {
            let sequence = report["adapter_cutting"][mate].as_str()?;
            ((9..=60).contains(&sequence.len())
                && sequence
                    .bytes()
                    .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')))
            .then(|| sequence.to_owned())
        };
        if detect && explicit[0].is_none() {
            result.read1 = sequence("read1_adapter_sequence");
        }
        if detect && explicit[1].is_none() {
            result.read2 = sequence("read2_adapter_sequence");
        }
        if barcode_read {
            let mut barcode = Command::new(executable);
            barcode
                .arg("--in1")
                .arg(&paths[2])
                .arg("--disable_adapter_trimming");
            raw_report(barcode, logs, "fastp-raw-barcode")?;
        }
    }
    let mut decision = tempfile::NamedTempFile::new_in(logs)?;
    serde_json::to_writer_pretty(&mut decision, &result)?;
    decision.persist(logs.join("fastp-adapters.json"))?;
    Ok(result)
}

fn raw_report(mut command: Command, logs: &Path, prefix: &str) -> Result<serde_json::Value> {
    let json = logs.join(format!("{prefix}.json"));
    let log = logs.join(format!("{prefix}.log"));
    let status = command
        .args(["--dont_eval_duplication", "--thread", "2"])
        .arg("--json")
        .arg(&json)
        .arg("--html")
        .arg(logs.join(format!("{prefix}.html")))
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(fs::File::create(&log)?)
        .status()
        .context("start fastp raw FASTQ QC")?;
    if !status.success() {
        bail!(
            "fastp raw FASTQ QC failed: {status}; inspect {}",
            log.display()
        );
    }
    serde_json::from_reader(fs::File::open(&json)?)
        .with_context(|| format!("read fastp report {}", json.display()))
}
