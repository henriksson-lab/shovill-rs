mod memory;
mod pipeline;
mod polish;
mod process;
mod samclip;
mod trim;

use anyhow::{Context, Result, ensure};
use clap::{Args, Parser, Subcommand, ValueEnum};
use noodles::fasta::fai;
use shovill_rs::fastq;
use std::io::{self, BufReader, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;

#[derive(Parser)]
#[command(version, about = "Assemble and polish paired-end Illumina reads")]
struct Cli {
    #[arg(long, global = true, env = "SHOVILL_TOOLS_DIR")]
    tools_dir: Option<PathBuf>,
    #[command(subcommand)]
    command: Mode,
}

#[derive(Subcommand)]
enum Mode {
    /// Assemble paired reads using the Shovill workflow.
    Assemble(Assemble),
    /// Polish a reference FASTA with paired reads or existing SAM.
    Polish(Polish),
    /// Apply Shovill's clipping filter to SAM.
    Samclip(Samclip),
    /// Locate the executables used by this workflow.
    #[command(long_flag = "check")]
    Check {
        #[arg(long, default_value = "skesa")]
        assembler: Assembler,
    },
}

#[derive(Clone, Copy, ValueEnum)]
enum Assembler {
    Skesa,
    Spades,
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum IntermediateStorage {
    Disk,
    Memory,
}

#[derive(Args)]
struct Assemble {
    #[arg(long = "R1")]
    r1: PathBuf,
    #[arg(long = "R2")]
    r2: PathBuf,
    #[arg(long)]
    outdir: PathBuf,
    #[arg(long, env = "SHOVILL_ASSEMBLER", default_value = "skesa")]
    assembler: Assembler,
    #[arg(long, env = "SHOVILL_CPUS", default_value_t = available_cpus().min(8))]
    cpus: usize,
    /// Memory budget in GiB used to configure workflow tools.
    #[arg(long, env = "SHOVILL_RAM", default_value_t = 16.0)]
    ram: f64,
    #[arg(long, default_value_t = 150)]
    depth: u64,
    #[arg(long)]
    gsize: Option<String>,
    #[arg(long, default_value_t = 0)]
    minlen: usize,
    #[arg(long, default_value_t = 2.0)]
    mincov: f64,
    #[arg(long, default_value = "contig%05d")]
    namefmt: String,
    #[arg(long)]
    kmers: Option<String>,
    #[arg(long, allow_hyphen_values = true)]
    opts: Option<String>,
    #[arg(long)]
    plasmid: bool,
    #[arg(long)]
    tmpdir: Option<PathBuf>,
    #[arg(long)]
    force: bool,
    #[arg(long)]
    keepfiles: bool,
    /// Where to keep intermediate data. Memory mode is available for default SKESA assembly.
    #[arg(long, default_value = "disk")]
    intermediate_storage: IntermediateStorage,

    #[arg(long)]
    trim: bool,
    #[arg(long)]
    noreadcorr: bool,
    #[arg(long)]
    nostitch: bool,
    #[arg(long)]
    nocorr: bool,
    /// Parallel Pilon pileups. Additional workers require additional memory.
    #[arg(long, default_value_t = NonZeroUsize::MIN)]
    pilon_workers: NonZeroUsize,
    #[arg(long, default_value = "bwa-mem2-rs")]
    aligner: String,
}

#[derive(Args)]
struct Polish {
    #[arg(long)]
    reference: PathBuf,
    #[arg(
        long = "R1",
        requires = "r2",
        conflicts_with = "sam",
        required_unless_present = "sam"
    )]
    r1: Option<PathBuf>,
    #[arg(long = "R2", requires = "r1", conflicts_with = "sam")]
    r2: Option<PathBuf>,
    #[arg(long)]
    sam: Option<PathBuf>,
    #[arg(long)]
    outdir: PathBuf,
    #[arg(long, default_value_t = available_cpus().min(8))]
    cpus: usize,
    #[arg(long, default_value_t = 2.0)]
    sort_ram: f64,
    /// Parallel Pilon pileups. Additional workers require additional memory.
    #[arg(long, default_value_t = NonZeroUsize::MIN)]
    pilon_workers: NonZeroUsize,
    #[arg(long, default_value = "bwa-mem2-rs")]
    aligner: String,
}

#[derive(Args)]
struct Samclip {
    /// FASTA with a companion .fai, or the .fai directly.
    #[arg(long = "ref")]
    reference: PathBuf,
    #[arg(long, default_value_t = 5)]
    max: u64,
    #[arg(long)]
    invert: bool,
    #[arg(long, default_value_t = 100_000)]
    progress: u64,
    #[arg(long)]
    debug: bool,
    input: Vec<PathBuf>,
}

fn available_cpus() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

/// Preserve the original invocation without a subcommand. Only the leading
/// command position can name a subcommand. Later words can be path values.
fn cli_args(mut args: Vec<std::ffi::OsString>) -> Vec<std::ffi::OsString> {
    let mut pos = 1;
    while let Some(arg) = args.get(pos) {
        if arg == "--tools-dir" {
            pos += 2;
        } else if arg.as_encoded_bytes().starts_with(b"--tools-dir=") {
            pos += 1;
        } else {
            break;
        }
    }

    if let Some(first) = args.get(pos)
        && first.as_encoded_bytes().starts_with(b"--")
        && !matches!(
            first.to_str(),
            Some("--check" | "--help" | "--version" | "--")
        )
        && args[pos..]
            .iter()
            .take_while(|a| *a != "--")
            .any(|arg| arg == "--R1" || arg.as_encoded_bytes().starts_with(b"--R1="))
    {
        args.insert(pos, "assemble".into());
    }
    args
}

fn main() -> Result<std::process::ExitCode> {
    let cli = match Cli::try_parse_from(cli_args(std::env::args_os().collect())) {
        Ok(cli) => cli,
        Err(error) => {
            error.print()?;
            return Ok(std::process::ExitCode::from(error.exit_code() as u8));
        }
    };
    run(cli)?;
    Ok(std::process::ExitCode::SUCCESS)
}

fn run(cli: Cli) -> Result<()> {
    match cli.command {
        Mode::Assemble(opts) => pipeline::run(opts, cli.tools_dir.as_deref()),
        Mode::Check { assembler } => {
            let cwd = std::env::current_dir()?;
            let tools = process::Tools::new(cli.tools_dir.as_deref(), &cwd)?;
            let mut executables = vec!["bwa-mem2-rs", "samtools-rs"];
            if matches!(assembler, Assembler::Spades) {
                executables.push("spades");
            }
            tools.check(&executables)
        }
        Mode::Samclip(opts) => {
            let path = if opts.reference.extension().is_some_and(|ext| ext == "fai") {
                opts.reference
            } else {
                let mut path = opts.reference.into_os_string();
                path.push(".fai");
                path.into()
            };
            let index =
                fai::fs::read(&path).with_context(|| format!("reading {}", path.display()))?;
            let filter = samclip::ClipFilter::new(&index, opts.max);
            let options = samclip::ClipOutput {
                invert: opts.invert,
                progress: opts.progress,
                debug: opts.debug,
            };
            let mut stats = samclip::ClipStats::default();
            let stdout = io::stdout();
            let mut output = stdout.lock();
            if opts.input.is_empty() {
                filter.filter_sam(io::stdin().lock(), &mut output, &options, &mut stats)?;
            } else {
                for path in opts.input {
                    if path == std::path::Path::new("-") {
                        filter.filter_sam(io::stdin().lock(), &mut output, &options, &mut stats)?;
                    } else {
                        let input = BufReader::new(std::fs::File::open(path)?);
                        filter.filter_sam(input, &mut output, &options, &mut stats)?;
                    }
                }
            }
            output.flush()?;
            writeln!(
                io::stderr().lock(),
                "[samclip] Total SAM records {}, removed {}, allowed {}, passed {}. Header contained {} lines.",
                stats.records,
                stats.removed,
                stats.allowed_clipped,
                stats.records - stats.removed,
                stats.headers
            )?;
            Ok(())
        }
        Mode::Polish(opts) => {
            let reference = opts.reference.canonicalize()?;
            let r1 = opts.r1.map(|p| p.canonicalize()).transpose()?;
            let r2 = opts.r2.map(|p| p.canonicalize()).transpose()?;
            let alignments = opts.sam.map(|p| p.canonicalize()).transpose()?;
            ensure!(
                opts.sort_ram.is_finite() && opts.sort_ram > 0.0,
                "sort RAM must be positive"
            );
            let outdir = pipeline::output_directory(&opts.outdir, false)?;
            let tools = process::Tools::new(cli.tools_dir.as_deref(), &outdir)?;
            let polished = polish::run(
                &tools,
                &polish::PolishOptions {
                    reference: &reference,
                    reads: r1.as_deref().zip(r2.as_deref()).map(|(r1, r2)| [r1, r2]),
                    sam: alignments.as_deref(),
                    work: &outdir,
                    threads: if opts.cpus == 0 {
                        available_cpus()
                    } else {
                        opts.cpus
                    },
                    sort_memory: (opts.sort_ram * (1_u64 << 30) as f64) as usize,
                    pilon_workers: opts.pilon_workers,
                    aligner: &opts.aligner,
                },
            )?;
            tools.log(format_args!("Polished FASTA: {}", polished.fasta.display()))?;
            Ok(())
        }
    }
}

#[cfg(test)]
mod cli_paths {
    use super::*;
    use std::ffi::OsString;
    use std::path::Path;

    fn parse(args: &[&str]) -> Cli {
        Cli::try_parse_from(cli_args(args.iter().map(OsString::from).collect())).unwrap()
    }

    #[test]
    fn subcommand_names_are_valid_path_values() {
        let cli = parse(&[
            "prog",
            "--tools-dir",
            "polish",
            "--outdir",
            "samclip",
            "--R1",
            "assemble",
            "--R2",
            "check",
        ]);
        assert_eq!(cli.tools_dir.as_deref(), Some(Path::new("polish")));
        let Mode::Assemble(opts) = cli.command else {
            panic!("wrong command")
        };
        assert_eq!(opts.outdir, Path::new("samclip"));
        assert_eq!(opts.r1, Path::new("assemble"));
    }

    #[test]
    fn check_only_acts_as_a_command_at_top_level() {
        assert!(matches!(
            parse(&["prog", "--tools-dir=samclip", "--check"]).command,
            Mode::Check { .. }
        ));
        let cli = parse(&[
            "prog",
            "assemble",
            "--R1=a",
            "--R2=b",
            "--outdir=x",
            "--opts",
            "--check",
        ]);
        let Mode::Assemble(opts) = cli.command else {
            panic!("wrong command")
        };
        assert_eq!(opts.opts.as_deref(), Some("--check"));
        let cli = parse(&["prog", "samclip", "--ref=a", "--", "--check", "--R1"]);
        let Mode::Samclip(opts) = cli.command else {
            panic!("wrong command")
        };
        assert_eq!(
            opts.input,
            [PathBuf::from("--check"), PathBuf::from("--R1")]
        );
    }

    #[cfg(unix)]
    #[test]
    fn attached_os_path_does_not_require_unicode() {
        use std::os::unix::ffi::OsStringExt;
        let mut args = vec!["prog".into(), "--outdir=x".into(), "--R2=b".into()];
        args.push(OsString::from_vec(b"--R1=\xff".to_vec()));
        let cli = Cli::try_parse_from(cli_args(args)).unwrap();
        let Mode::Assemble(opts) = cli.command else {
            panic!("wrong command")
        };
        assert_eq!(opts.r1.as_os_str().as_encoded_bytes(), &[255]);
    }
}
