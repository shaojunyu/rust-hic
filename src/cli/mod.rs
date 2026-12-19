//! Public command-line arguments and entry points.
pub(crate) mod index;
pub(crate) mod map;
pub(crate) mod parse;
pub(crate) mod postprocess;
pub(crate) mod run;

use clap::{builder::StyledStr, Args, Parser, Subcommand};
use std::{fmt::Write, path::PathBuf};

#[derive(Clone, Copy, clap::ValueEnum)]
pub(crate) enum ConfigProtocol {
    Droplet,
    GageSeq,
    SpatialAtacHic,
}

impl ConfigProtocol {
    pub(crate) fn template(self) -> &'static [u8] {
        match self {
            Self::Droplet => include_bytes!("../../docs/example.droplet.yaml"),
            Self::GageSeq => include_bytes!("../../docs/example.gage-seq.yaml"),
            Self::SpatialAtacHic => include_bytes!("../../docs/example.spatial-atac-hic.yaml"),
        }
    }
}

fn push_help_heading(help: &mut StyledStr, heading: &str) {
    let styles = clap::builder::styling::Styles::styled();
    let style = styles.get_header();
    write!(help, "{}{heading}{}", style.render(), style.render_reset())
        .expect("writing to StyledStr cannot fail");
}

fn examples_help(description: &str, examples: &str) -> StyledStr {
    let mut help = StyledStr::new();
    if !description.is_empty() {
        help.push_str(description);
        help.push_str("\n\n");
    }
    push_help_heading(&mut help, "Examples:");
    help.push_str("\n");
    help.push_str(examples);
    help
}

fn root_help() -> StyledStr {
    let mut help = examples_help(
        "",
        "  rust-hic help index\n  rust-hic run config.yaml --check",
    );
    help.push_str("\n\n");
    push_help_heading(&mut help, "Project information:");
    help.push_str(concat!(
        "\n  For documentation and updates, or to report bugs, visit:\n",
        "  https://github.com/shaojunyu/rust-hic"
    ));
    help
}

#[derive(Parser)]
#[command(
    name = "rust-hic",
    version,
    about = "Hi-C processing pipeline",
    after_help = root_help()
)]
pub(crate) struct Cli {
    #[command(subcommand)]
    pub command: Option<Command>,
}

#[derive(Subcommand)]
pub(crate) enum Command {
    /// Print an example YAML configuration to standard output.
    #[command(
        after_help = examples_help(
            "",
            concat!(
                "  rust-hic example-config --minimal > config.yaml\n",
                "  rust-hic example-config > config-full.yaml\n",
                "  rust-hic example-config --protocol spatial-atac-hic > spatial.yaml"
            )
        )
    )]
    ExampleConfig {
        /// Print only required settings; omit to show all YAML settings.
        #[arg(long)]
        minimal: bool,
        /// Print a compact template for a single-cell or spatial protocol.
        #[arg(long, value_enum, conflicts_with = "minimal")]
        protocol: Option<ConfigProtocol>,
    },
    /// Run the pipeline locally or submit it to Slurm.
    Run(Box<run::RunArgs>),
    /// Deprecated alias for `run` with a droplet or two-read configuration.
    #[command(hide = true)]
    #[command(after_help = examples_help(
        concat!(
            "Reads are R1 (gDNA), R2 (cell barcode) and R3 (gDNA mate).\n",
            "The FASTQ index/chunk engine, fastp trimming and a dedicated R2\n",
            "barcode worker are used; CB is written to BAM and pairs."
        ),
        "  rust-hic droplet droplet.yaml\n  rust-hic droplet droplet.yaml --check"
    ))]
    Droplet(DropletArgs),
    /// Internal: parse SAM from stdin (benchmarking against pairtools).
    #[command(hide = true)]
    ParseSam(ParseSamArgs),
    /// Internal Slurm worker; invoked by submitted jobs.
    #[command(hide = true)]
    SlurmTask {
        phase: String,
        work: PathBuf,
        chunk: Option<usize>,
    },
    /// Internal droplet Slurm worker; invoked by submitted jobs.
    #[command(hide = true)]
    DropletSlurmTask {
        phase: String,
        plan: PathBuf,
        chunk: Option<usize>,
    },
    /// Build an index for paired gzip FASTQ files.
    #[command(
        after_help = examples_help(
            concat!(
                "Boundaries are aligned on read IDs. Chunk size accepts bytes, MB, GB, MiB\n",
                "and GiB. Relative paths use the current directory."
            ),
            concat!(
                "  rust-hic index R1.fastq.gz R2.fastq.gz -o fastq-index\n",
                "  rust-hic index R1.fastq.gz R2.fastq.gz --chunks 8 -o fastq-index-8"
            )
        )
    )]
    Index(IndexArgs),
    /// Map indexed paired FASTQ reads to one unsorted pairs file.
    #[command(
        after_help = examples_help(
            concat!(
                "Built-in bwa-mem3 uses a bwa-mem2 index and supports -k, -w, -T, -A, -B,\n",
                "and -c through --aligner-arg. Failed runs retain temporary files and logs."
            ),
            concat!(
                "  rust-hic map fastq-index -r ref.fa -x ref.fa -o mapped.pairs\n",
                "  rust-hic map fastq-index -r ref.fa -x ref.fa --chunk 0 -o chunk-0.pairs"
            )
        )
    )]
    Map(MapArgs),
    /// Generate a reusable restriction fragment BED from a FASTA reference.
    Digest(DigestArgs),
    /// Sort, filter and deduplicate pairs.
    #[command(
        after_help = examples_help(
            "Without --fragments, restriction filtering is skipped.\n--threads is per stage, not a global CPU limit.",
            "  rust-hic clean input.pairs --chromsizes chrom.sizes -o clean.pairs"
        )
    )]
    Clean(CleanArgs),
    /// Build a multi-resolution matrix from cleaned pairs.
    #[command(
        after_help = examples_help(
            "Input pairs must be uncompressed.\nDefault resolutions are listed in the complete example configuration.",
            "  rust-hic matrix clean.pairs --chromsizes chrom.sizes -o contacts.mcool"
        )
    )]
    Matrix(MatrixArgs),
    /// Show version information.
    #[command(after_help = examples_help("", "  rust-hic version"))]
    Version,
}

#[derive(Args)]
pub(crate) struct ParseSamArgs {
    /// Walk policy: 5unique or all.
    #[arg(long, default_value = "5unique")]
    pub walks_policy: String,
    /// Minimum MAPQ for a unique alignment.
    #[arg(long, default_value_t = 1)]
    pub min_mapq: u8,
    /// Maximum molecule size.
    #[arg(long, default_value_t = 750)]
    pub max_molecule_size: i64,
    /// Maximum inter-alignment gap.
    #[arg(long, default_value_t = 20)]
    pub max_inter_align_gap: i64,
    /// Emit a trailing CB column (expects CB:Z tags).
    #[arg(long)]
    pub cb: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub(crate) enum DropletMode {
    Local,
    Slurm,
}

#[derive(Args)]
pub(crate) struct DropletArgs {
    /// Droplet Hi-C YAML configuration.
    pub config: PathBuf,
    /// Run locally or submit a distributed Slurm workflow.
    #[arg(long, value_enum, default_value_t = DropletMode::Local)]
    pub mode: DropletMode,
    /// Validate configuration, inputs and tools, then exit.
    #[arg(long)]
    pub check: bool,
    /// Retain per-chunk and merged BAM (overrides the configuration).
    #[arg(long)]
    pub keep_bam: bool,
    /// Internal: run only the FASTQ index and barcode preprocessing.
    #[arg(long, hide = true, alias = "prepass-only")]
    pub barcode_preprocessing_only: bool,
    #[command(flatten, next_help_heading = "Slurm options")]
    pub slurm: run::SlurmOptions,
}

#[derive(Args)]
pub(crate) struct DigestArgs {
    /// Uncompressed reference FASTA.
    #[arg(short, long)]
    pub reference: PathBuf,
    /// Chromosome sizes (names and lengths).
    #[arg(long)]
    pub chromsizes: PathBuf,
    /// Enzyme name, Arima, or hyphen-separated enzyme names.
    #[arg(short, long)]
    pub enzyme: String,
    /// New output BED file; existing files are not overwritten.
    #[arg(short, long)]
    pub output: PathBuf,
}

#[derive(Args)]
pub(crate) struct IndexArgs {
    /// Input read 1 gzip FASTQ.
    pub read1: PathBuf,
    /// Input read 2 gzip FASTQ.
    pub read2: PathBuf,
    /// Additional synchronized gzip FASTQ files, in input order (repeatable).
    #[arg(long = "extra-read")]
    pub extra_reads: Vec<PathBuf>,
    /// Output directory; existing index files are never overwritten.
    #[arg(short, long)]
    pub output: PathBuf,
    /// Split into N chunks (1–256); conflicts with --chunk-size.
    #[arg(long, conflicts_with = "chunk_size")]
    pub chunks: Option<usize>,
    /// Target compressed chunk size, e.g. 2GiB (default 2GiB).
    #[arg(long)]
    pub chunk_size: Option<String>,
    /// Indexing threads per input file.
    #[arg(long, default_value_t = crate::mapping::align::DEFAULT_INDEX_THREADS_PER_MATE)]
    pub threads_per_mate: usize,
    /// Search window for matching chunk boundaries in MiB.
    #[arg(long, default_value_t = 128)]
    pub search_mib: usize,
}

#[derive(Args)]
pub(crate) struct MapArgs {
    /// Paired FASTQ index directory.
    pub index_dir: PathBuf,
    /// Reference FASTA.
    #[arg(short = 'r', long)]
    pub reference: PathBuf,
    /// Aligner index path.
    #[arg(short = 'x', long)]
    pub aligner_index: PathBuf,
    /// Output pairs file; all selected chunks are combined.
    #[arg(short, long)]
    pub output: PathBuf,
    /// Aligner: chromap, bwa-mem, bwa-mem2, or built-in bwa-mem3.
    #[arg(long, default_value = "bwa-mem3")]
    pub aligner: String,
    /// Path to an external aligner executable.
    #[arg(long)]
    pub aligner_executable: Option<PathBuf>,
    /// Additional shell-quoted aligner arguments; repeatable.
    #[arg(long, allow_hyphen_values = true)]
    pub aligner_arg: Vec<String>,
    /// Map only one chunk, numbered from zero.
    #[arg(long)]
    pub chunk: Option<usize>,
    /// Number of concurrent chunks.
    #[arg(long, default_value_t = 4)]
    pub jobs: usize,
    /// Aligner threads per chunk.
    #[arg(long, default_value_t = 8)]
    pub threads_per_job: usize,
    /// Walk policy: 5unique or all (multi-way contacts).
    #[arg(long, default_value = "5unique")]
    pub walks_policy: String,
    /// Minimum MAPQ for BWA unique classification.
    #[arg(long, default_value_t = 1)]
    pub min_mapq: u8,
    /// Maximum BWA molecule size in bases.
    #[arg(long, default_value_t = 750)]
    pub max_molecule_size: i64,
    /// Maximum BWA inter-alignment gap in bases.
    #[arg(long, default_value_t = 20)]
    pub max_inter_align_gap: i64,
}

#[derive(Args)]
pub(crate) struct CleanArgs {
    /// Input uncompressed pairs files.
    #[arg(required = true)]
    pub inputs: Vec<PathBuf>,
    /// Chromosome names and lengths.
    #[arg(long)]
    pub chromsizes: PathBuf,
    /// Output sorted pairs file.
    #[arg(short, long)]
    pub output: PathBuf,
    /// Restriction fragments for filtering.
    #[arg(long)]
    pub fragments: Option<PathBuf>,
    /// Genome assembly name.
    #[arg(long, default_value = "unknown")]
    pub assembly: String,
    /// Threads per processing stage.
    #[arg(long, default_value_t = 4)]
    pub threads: usize,
    /// Maximum distance on each end in bp.
    #[arg(long, default_value_t = 3)]
    pub max_mismatch: i64,
}

#[derive(Args)]
pub(crate) struct MatrixArgs {
    /// Cleaned, uncompressed pairs file.
    pub input: PathBuf,
    /// Chromosome names and lengths.
    #[arg(long)]
    pub chromsizes: PathBuf,
    /// Output mcool file.
    #[arg(short, long)]
    pub output: PathBuf,
    /// Genome assembly name.
    #[arg(long, default_value = "unknown")]
    pub assembly: String,
    /// Comma-separated bin sizes, smallest first.
    #[arg(long)]
    pub resolutions: Option<String>,
    /// Preserve chromosome sizes file order in the matrix.
    #[arg(long)]
    pub no_sort_chromosomes: bool,
    /// Matrix worker threads.
    #[arg(long, default_value_t = 4)]
    pub threads: usize,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accepts_repeatable_hyphenated_aligner_args() {
        let cli = Cli::try_parse_from([
            "rust-hic",
            "map",
            "idx",
            "-r",
            "ref",
            "-x",
            "ref",
            "-o",
            "out",
            "--aligner-arg",
            "-k 19 -T 30",
            "--aligner-arg=-w 50",
        ])
        .unwrap();
        let Some(Command::Map(args)) = cli.command else {
            panic!("expected map")
        };
        assert_eq!(args.aligner_arg, ["-k 19 -T 30", "-w 50"]);
    }

    #[test]
    fn rejects_duplicate_and_conflicting_options() {
        assert!(Cli::try_parse_from([
            "rust-hic",
            "index",
            "r1",
            "r2",
            "-o",
            "out",
            "--chunks",
            "2",
            "--chunk-size",
            "1GiB"
        ])
        .is_err());
        assert!(Cli::try_parse_from([
            "rust-hic",
            "clean",
            "input",
            "-o",
            "out",
            "--chromsizes",
            "sizes",
            "--threads",
            "1",
            "--threads",
            "2"
        ])
        .is_err());
    }

    #[test]
    fn index_and_clean_defaults_are_stable() {
        let cli = Cli::try_parse_from(["rust-hic", "index", "r1", "r2", "-o", "out"]).unwrap();
        let Some(Command::Index(args)) = cli.command else {
            panic!("expected index")
        };
        assert_eq!((args.threads_per_mate, args.search_mib), (8, 128));
        let cli = Cli::try_parse_from([
            "rust-hic",
            "clean",
            "--chromsizes",
            "sizes",
            "-o",
            "out",
            "--",
            "-input",
        ])
        .unwrap();
        let Some(Command::Clean(args)) = cli.command else {
            panic!("expected clean")
        };
        assert_eq!((args.threads, args.max_mismatch), (4, 3));
        assert_eq!(args.inputs, [PathBuf::from("-input")]);
    }
}
