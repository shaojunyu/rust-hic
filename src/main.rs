//! Command dispatch for the single rust-hic executable.
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;
mod cli;
mod droplet;
mod fastq_index;
mod mapping;
mod matrix;
mod pairs;
mod stage;
mod workflow;

use clap::{CommandFactory, Parser};
use std::io::Write;

fn main() {
    let args: Vec<_> = std::env::args_os().collect();
    if args.get(1).is_some_and(|arg| arg == "index")
        && args.get(2).is_some_and(|arg| arg == "--internal")
    {
        if let Err(e) = fastq_index::main() {
            eprintln!("error: {e:#}");
            std::process::exit(1);
        }
        return;
    }
    let invoked = args.first().cloned().unwrap_or_default();
    if workflow::stage::dispatch(&invoked) {
        return;
    }
    let cli = cli::Cli::parse();
    let result = match cli.command {
        Some(cli::Command::ExampleConfig { minimal, protocol }) => std::io::stdout()
            .lock()
            .write_all(if let Some(protocol) = protocol {
                protocol.template()
            } else if minimal {
                include_bytes!("../docs/example.minimal.config.yaml")
            } else {
                include_bytes!("../docs/example.config.yaml")
            })
            .map_err(Into::into),
        Some(cli::Command::Run(args)) => cli::run::execute(*args),
        Some(cli::Command::Droplet(args)) => {
            if args.mode == cli::DropletMode::Slurm {
                droplet::slurm::submit(&args.config, args.slurm, args.check, args.keep_bam, false)
            } else {
                droplet::run(
                    &args.config,
                    args.check,
                    args.keep_bam,
                    args.barcode_preprocessing_only,
                    false,
                )
            }
        }
        Some(cli::Command::DropletSlurmTask { phase, plan, chunk }) => {
            droplet::slurm::task(&phase, &plan, chunk)
        }
        Some(cli::Command::ParseSam(args)) => cli::parse::run(args),
        Some(cli::Command::SlurmTask { phase, work, chunk }) => {
            workflow::slurm::task(&phase, &work, chunk)
        }
        Some(cli::Command::Index(args)) => cli::index::run(args),
        Some(cli::Command::Map(args)) => cli::map::run(args),
        Some(cli::Command::Digest(args)) => {
            let config = workflow::digest::DigestConfig {
                enzyme: args.enzyme,
                reference: args.reference,
            };
            workflow::digest::digest(&config, &args.chromsizes, &args.output).map(|_| ())
        }
        Some(cli::Command::Clean(args)) => cli::postprocess::clean(args),
        Some(cli::Command::Matrix(args)) => cli::postprocess::matrix(args),
        Some(cli::Command::Version) => {
            println!("rust-hic {}", env!("CARGO_PKG_VERSION"));
            return;
        }
        None => {
            let _ = cli::Cli::command().print_help();
            println!();
            return;
        }
    };
    if let Err(e) = result {
        eprintln!("error: {e:#}");
        std::process::exit(1)
    }
}
