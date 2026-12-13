use crate::{Assemble, Assembler, available_cpus, fastq, polish, process::Tools};
use anyhow::{Context, Result, bail, ensure};
use noodles::fasta;
use regex::Regex;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

pub fn run(opts: Assemble, tools_dir: Option<&Path>) -> Result<()> {
    ensure!(
        opts.ram.is_finite() && opts.ram >= 7.0 && opts.ram <= i32::MAX as f64,
        "--ram must be at least 7 GiB"
    );
    ensure!(
        opts.mincov.is_finite() && opts.mincov >= 0.0,
        "--mincov must be non-negative"
    );
    ensure!(
        !opts.plasmid || matches!(opts.assembler, Assembler::Spades),
        "--plasmid requires SPAdes"
    );
    let naming = ContigNaming::parse(&opts.namefmt)?;
    let reads = [opts.r1.canonicalize()?, opts.r2.canonicalize()?];
    let cpus = if opts.cpus == 0 {
        available_cpus()
    } else {
        opts.cpus
    };
    let ram = opts.ram as usize;
    let half_ram = ram / 2;
    let outdir = output_directory(&opts.outdir, opts.force)?;
    let tools = Tools::new(tools_dir, &outdir)?;
    let tmp_parent = if opts.keepfiles {
        &outdir
    } else {
        opts.tmpdir.as_ref().unwrap_or(&outdir)
    };
    let work = tempfile::Builder::new()
        .prefix("shovill-work-")
        .tempdir_in(tmp_parent)?;
    let working = work.path().canonicalize()?;
    tools.log(format_args!("Working directory {}", working.display()))?;
    let result = assemble(
        &opts, &tools, &outdir, &working, &reads, cpus, ram, half_ram, &naming,
    );
    if opts.keepfiles {
        tools.log(format_args!(
            "Intermediate files in {}",
            work.keep().display()
        ))?;
    }
    result
}

pub(crate) fn output_directory(path: &Path, force: bool) -> Result<PathBuf> {
    if path.exists() {
        ensure!(
            path.is_dir() && force,
            "{} already exists; use --force to replace Shovill outputs",
            path.display()
        );
    } else {
        fs::create_dir_all(path)?;
    }
    Ok(path.canonicalize()?)
}

#[allow(clippy::too_many_arguments)]
fn assemble(
    opts: &Assemble,
    tools: &Tools,
    outdir: &Path,
    work: &Path,
    reads: &[PathBuf; 2],
    cpus: usize,
    ram: usize,
    half_ram: usize,
    naming: &ContigNaming<'_>,
) -> Result<()> {
    let r1 = fastq::stats(&reads[0])?;
    let r2 = fastq::stats(&reads[1])?;
    ensure!(
        r1.count == r2.count,
        "mate files have different read counts"
    );
    let rounded_avg = |bases: u64, count: u64| (10.0 * bases as f64 / count as f64).round() / 10.0;
    let avg_len =
        ((rounded_avg(r1.bases, r1.count) + rounded_avg(r2.bases, r2.count)) / 2.0) as usize;
    let min_len = r1.min.min(r2.min);
    let max_len = r1.max.max(r2.max);
    let bases = r1.bases + r2.bases;
    tools.log(format_args!(
        "{} read pairs; {bases} bp; min/avg/max read length {min_len}/{avg_len}/{max_len}",
        r1.count
    ))?;
    let genome_size = match opts.gsize.as_deref().map(parse_genome_size).transpose()? {
        Some(size) if size > 0 => size,
        _ => estimate_genome_size(tools, &reads[0], work, cpus, half_ram)?,
    };
    let original_depth = bases / genome_size;
    tools.log(format_args!(
        "Genome size {genome_size} bp; estimated depth {original_depth}x"
    ))?;
    let mut inputs = [reads[0].as_path(), reads[1].as_path()];
    let sampled = [work.join("R1.sub.fq.gz"), work.join("R2.sub.fq.gz")];
    if opts.depth > 0 && original_depth as f64 > opts.depth as f64 * 1.1 {
        let factor = format!("{:.4}", opts.depth as f64 / original_depth as f64).parse()?;
        let count = fastq::sample_pair(inputs, [&sampled[0], &sampled[1]], factor)?;
        tools.log(format_args!(
            "Subsampled to {count} read pairs at proportion {factor:.4}"
        ))?;
        inputs = [&sampled[0], &sampled[1]];
    }

    let prepared = [work.join("R1.fq.gz"), work.join("R2.fq.gz")];
    if opts.trim {
        let adapters = work.join("trimmomatic.fa");
        fs::write(&adapters, include_bytes!("../shovill/db/trimmomatic.fa"))?;
        let adapter_step = format!("ILLUMINACLIP:{}:1:30:11", adapters.display());
        let discard = [work.join("unpaired1.fq"), work.join("unpaired2.fq")];
        tools.run(
            tools
                .command("trimmomatic-rs")
                .args(["PE", "-phred33", "-threads"])
                .arg(cpus.to_string())
                .args(inputs)
                .arg(&prepared[0])
                .arg(&discard[0])
                .arg(&prepared[1])
                .arg(&discard[1])
                .arg(adapter_step)
                .args(["LEADING:3", "TRAILING:3", "MINLEN:30", "TOPHRED33"]),
        )?;
        for file in discard {
            fs::remove_file(file)?;
        }
    } else {
        fastq::gzip_input(inputs[0], &prepared[0])?;
        fastq::gzip_input(inputs[1], &prepared[1])?;
    }

    let corrected = if opts.noreadcorr {
        prepared.clone()
    } else {
        tools.run(
            tools
                .command("lighter")
                .arg("-od")
                .arg(work)
                .arg("-r")
                .arg(&prepared[0])
                .arg("-r")
                .arg(&prepared[1])
                .args(["-K", "32"])
                .arg(genome_size.to_string())
                .arg("-t")
                .arg(cpus.to_string())
                .args(["-maxcor", "1"]),
        )?;
        [work.join("R1.cor.fq.gz"), work.join("R2.cor.fq.gz")]
    };

    let (paired, merged) = if opts.nostitch {
        (corrected, None)
    } else {
        tools.run(
            tools
                .command("flash")
                .args(["-m", "20", "-M"])
                .arg(max_len.to_string())
                .arg("-d")
                .arg(work)
                .args(["-o", "flash", "-z", "-t"])
                .arg(cpus.to_string())
                .args(&corrected),
        )?;
        (
            [
                work.join("flash.notCombined_1.fastq.gz"),
                work.join("flash.notCombined_2.fastq.gz"),
            ],
            Some(work.join("flash.extendedFrags.fastq.gz")),
        )
    };
    let backend = BackendInputs {
        paired,
        merged,
        work,
        cpus,
        ram,
    };
    let extra = opts
        .opts
        .as_deref()
        .map(|value| shlex::split(value).context("invalid quoting in --opts"))
        .transpose()?
        .unwrap_or_default();
    let (draft, graph, assembler_name) = match opts.assembler {
        Assembler::Skesa => backend.skesa(tools, &extra)?,
        Assembler::Spades => backend.spades(tools, &extra, opts, avg_len)?,
    };
    ensure!(
        draft.metadata()?.len() > 0,
        "assembler emitted an empty FASTA"
    );

    let polished;
    let (fasta_path, changes_path) = if opts.nocorr {
        (draft.as_path(), None)
    } else {
        polished = polish::run(
            tools,
            &polish::PolishOptions {
                reference: &draft,
                reads: Some([&prepared[0], &prepared[1]]),
                sam: None,
                work,
                threads: cpus,
                sort_memory: half_ram.saturating_mul(1 << 30),
                aligner: &opts.aligner,
            },
        )?;
        (polished.fasta.as_path(), Some(polished.changes.as_path()))
    };

    let minlen = if opts.minlen == 0 {
        min_len / 2
    } else {
        opts.minlen
    };
    let final_fasta = work.join("contigs.fa");
    summarize(
        fasta_path,
        changes_path,
        &final_fasta,
        naming,
        assembler_name,
        minlen,
        opts.mincov,
        opts.depth,
        tools,
    )?;
    publish(&final_fasta, outdir, "contigs.fa", reads)?;
    if let Some(graph) = graph {
        let extension = graph
            .extension()
            .and_then(|ext| ext.to_str())
            .unwrap_or("gfa");
        publish(
            &graph,
            outdir,
            &format!("{assembler_name}.{extension}"),
            reads,
        )?;
    }
    if let Some(changes) = changes_path {
        publish(changes, outdir, "shovill.corrections", reads)?;
    }
    Ok(())
}

fn parse_genome_size(input: &str) -> Result<u64> {
    let (number, scale) = match input.as_bytes().last() {
        Some(b'G' | b'g') => (&input[..input.len() - 1], 1e9),
        Some(b'M' | b'm') => (&input[..input.len() - 1], 1e6),
        Some(b'K' | b'k') => (&input[..input.len() - 1], 1e3),
        _ => (input, 1.0),
    };
    let bases = number.parse::<f64>()? * scale;
    ensure!(
        bases.is_finite() && bases >= 0.0 && bases < u64::MAX as f64,
        "invalid genome size {input:?}"
    );
    Ok(bases as u64)
}

fn estimate_genome_size(
    tools: &Tools,
    r1: &Path,
    work: &Path,
    cpus: usize,
    ram: usize,
) -> Result<u64> {
    let output = tools.output(
        tools
            .command("kmc")
            .args(["-sm", "-k21", "-ci10"])
            .arg(format!("-t{cpus}"))
            .arg(format!("-m{ram}"))
            .arg(r1)
            .arg(work.join("genome-size"))
            .arg(work),
    )?;
    let output = String::from_utf8_lossy(&output);
    let bases = output
        .lines()
        .find(|line| line.contains("unique counted k-mers"))
        .and_then(|line| line.split_whitespace().last())
        .context("KMC did not report unique counted k-mers")?;
    let bases = parse_genome_size(bases)?;
    ensure!(
        bases > 0,
        "KMC estimated zero bases; provide --gsize for shallow data"
    );
    Ok(bases)
}

struct BackendInputs<'a> {
    paired: [PathBuf; 2],
    merged: Option<PathBuf>,
    work: &'a Path,
    cpus: usize,
    ram: usize,
}
type Draft = (PathBuf, Option<PathBuf>, &'static str);

impl BackendInputs<'_> {
    fn skesa(&self, tools: &Tools, extra: &[String]) -> Result<Draft> {
        let mut pairs = self.paired[0].as_os_str().to_os_string();
        pairs.push(",");
        pairs.push(&self.paired[1]);
        let draft = self.work.join("skesa.fasta");
        let graph = self.work.join("skesa.gfa");
        let args = |subcommand| {
            let mut command = tools.command("skesa-rs");
            command.arg(subcommand).arg("--reads").arg(&pairs);
            if let Some(merged) = &self.merged {
                command.arg("--reads").arg(merged);
            }
            command.arg("--cores").arg(self.cpus.to_string());
            command
        };
        tools.run(
            args("skesa")
                .args(extra)
                .arg("--contigs_out")
                .arg(&draft)
                .args(["--min_contig", "1", "--vector_percent", "1"])
                .arg("--memory")
                .arg(self.ram.to_string()),
        )?;
        tools.run(
            args("gfa-connector")
                .arg("--contigs")
                .arg(&draft)
                .arg("--gfa")
                .arg(&graph),
        )?;
        Ok((draft, Some(graph), "skesa"))
    }

    fn spades(
        &self,
        tools: &Tools,
        extra: &[String],
        opts: &Assemble,
        avg_len: usize,
    ) -> Result<Draft> {
        let dir = self.work.join("spades");
        let kmers = spades_kmers(opts.kmers.as_deref(), avg_len)?;
        let mut cmd = tools.command("spades");
        cmd.arg(if opts.plasmid {
            "--plasmid"
        } else {
            "--isolate"
        })
        .arg("-1")
        .arg(&self.paired[0])
        .arg("-2")
        .arg(&self.paired[1])
        .arg("-o")
        .arg(&dir)
        .arg("--threads")
        .arg(self.cpus.to_string())
        .arg("--memory")
        .arg(self.ram.to_string())
        .arg("-k")
        .arg(kmers);
        if let Some(merged) = &self.merged {
            cmd.arg("--merged").arg(merged);
        }
        tools.run(cmd.args(extra))?;
        let graph = [
            "assembly_graph_with_scaffolds.gfa",
            "assembly_graph.gfa",
            "assembly_graph.fastg",
        ]
        .into_iter()
        .map(|name| dir.join(name))
        .find(|path| path.is_file());
        Ok((dir.join("contigs.fasta"), graph, "spades"))
    }
}

fn spades_kmers(explicit: Option<&str>, avg_len: usize) -> Result<String> {
    let kmers = if let Some(input) = explicit {
        input
            .split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(str::parse)
            .collect::<std::result::Result<Vec<usize>, _>>()?
    } else {
        let min = if avg_len < 75 { 21 } else { 31 };
        let max = (avg_len * 3 / 4).min(127);
        if max < min {
            bail!("reads are too short for automatic SPAdes k-mers; supply --kmers");
        }
        let step = ((max - min) / 4).max(5).next_multiple_of(2);
        (min..=max).step_by(step).collect()
    };
    ensure!(
        !kmers.is_empty()
            && kmers
                .iter()
                .all(|&k| (15..=127).contains(&k) && k < avg_len && k % 2 == 1),
        "SPAdes k-mers must be odd, between 15 and 127 and shorter than the mean read length"
    );
    Ok(kmers
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(","))
}

fn publish(source: &Path, outdir: &Path, name: &str, inputs: &[PathBuf]) -> Result<()> {
    let destination = outdir.join(name);
    if let Ok(existing) = destination.canonicalize() {
        ensure!(
            !inputs.contains(&existing),
            "output would replace an input: {}",
            destination.display()
        );
    }
    let mut builder = tempfile::Builder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        builder.permissions(fs::Permissions::from_mode(0o666));
    }
    let mut temp = builder.tempfile_in(outdir)?;
    std::io::copy(&mut File::open(source)?, temp.as_file_mut())?;
    temp.persist(&destination)?;
    Ok(())
}

struct ContigNaming<'a> {
    prefix: &'a str,
    suffix: &'a str,
    width: usize,
    pad_zero: bool,
}

impl<'a> ContigNaming<'a> {
    fn parse(pattern: &'a str) -> Result<Self> {
        let (prefix, rest) = pattern
            .split_once('%')
            .context("contig format requires %d or %0Nd")?;
        let (width, suffix) = rest
            .split_once('d')
            .context("contig format requires %d or %0Nd")?;
        ensure!(
            !suffix.contains('%') && !pattern.contains(['\n', '\r']),
            "invalid contig format"
        );
        let pad_zero = width.starts_with('0');
        let width = if width.is_empty() { 0 } else { width.parse()? };
        ensure!(width <= 1024, "contig number width exceeds 1024");
        Ok(Self {
            prefix,
            suffix,
            width,
            pad_zero,
        })
    }

    fn name(&self, number: usize) -> String {
        let width = self.width;
        let number = if self.pad_zero {
            format!("{number:0width$}")
        } else {
            format!("{number:width$}")
        };
        format!("{}{number}{}", self.prefix, self.suffix)
    }
}

#[allow(clippy::too_many_arguments)]
fn summarize(
    input: &Path,
    changes: Option<&Path>,
    output: &Path,
    naming: &ContigNaming<'_>,
    assembler: &str,
    minlen: usize,
    mincov: f64,
    depth: u64,
    tools: &Tools,
) -> Result<()> {
    let mut changes_by_name = HashMap::<String, usize>::new();
    if let Some(path) = changes {
        for line in fs::read_to_string(path)?.lines() {
            if let Some((id, _)) = line
                .split_whitespace()
                .nth(1)
                .and_then(|field| field.rsplit_once(':'))
            {
                *changes_by_name.entry(id.to_owned()).or_default() += 1;
            }
        }
    }
    let coverage = Regex::new(r"(?:multi=|cov_|Contig_[0-9]+_)([0-9]+(?:\.[0-9]+)?)")?;
    let mut reader = fasta::io::Reader::new(BufReader::new(File::open(input)?));
    let mut contigs: Vec<_> = reader.records().collect::<std::io::Result<_>>()?;
    contigs.sort_by_key(|a| std::cmp::Reverse(a.sequence().len()));
    let mut fasta = BufWriter::new(File::create(output)?);
    let date = chrono::Local::now().format("%Y%m%d");
    let version = env!("CARGO_PKG_VERSION");
    let mut lengths = Vec::new();
    let mut gc = 0;
    let mut ns = 0;
    let mut gaps = 0;
    for contig in contigs {
        let mut id = String::from_utf8_lossy(contig.name()).into_owned();
        if let Some(description) = contig.description() {
            id.push('_');
            id.extend(
                String::from_utf8_lossy(description.as_ref())
                    .chars()
                    .map(|chr| if chr.is_whitespace() { '_' } else { chr }),
            );
        }
        let seq = contig.sequence().as_ref();
        let len = seq.len();
        let cov = coverage
            .captures(&id)
            .map(|cap| cap[1].parse::<f64>())
            .transpose()?
            .filter(|&value| value != 0.0)
            .unwrap_or(depth as f64);
        if len < minlen || cov < mincov || (len > 1 && seq.iter().all(|&base| base == seq[0])) {
            continue;
        }
        let corr = changes_by_name.get(&id).copied().unwrap_or(0);
        lengths.push(len);
        gc += seq
            .iter()
            .filter(|&&b| matches!(b, b'G' | b'g' | b'C' | b'c'))
            .count();
        ns += seq
            .iter()
            .filter(|&&b| b.eq_ignore_ascii_case(&b'N'))
            .count();
        gaps += seq
            .iter()
            .filter(|&&b| matches!(b, b'-' | b' ' | b'.'))
            .count();
        let new_id = naming.name(lengths.len());
        writeln!(
            fasta,
            ">{new_id} len={len} cov={cov:.1} corr={corr} origname={id} sw=shovill-{assembler}/{version} date={date}"
        )?;
        for line in seq.chunks(60) {
            fasta.write_all(line)?;
            fasta.write_all(b"\n")?;
        }
    }
    fasta.flush()?;
    let total: usize = lengths.iter().sum();
    let half = total.div_ceil(2);
    let mut cumulative = 0;
    let l50 = lengths
        .iter()
        .position(|&len| {
            cumulative += len;
            cumulative >= half
        })
        .map_or(0, |i| i + 1);
    let n50 = if l50 == 0 { 0 } else { lengths[l50 - 1] };
    let gc_pct = if total > 0 {
        100.0 * gc as f64 / total as f64
    } else {
        0.0
    };
    let longest = lengths.first().copied().unwrap_or(0);
    let shortest = lengths.last().copied().unwrap_or(0);
    let mean = if lengths.is_empty() {
        0.0
    } else {
        total as f64 / lengths.len() as f64
    };
    let median = |values: &[usize]| -> f64 {
        let middle = values.len() / 2;
        match values.len() {
            0 => 0.0,
            n if n % 2 == 1 => values[middle] as f64,
            _ => (values[middle - 1] as f64 + values[middle] as f64) / 2.0,
        }
    };
    let q1 = median(&lengths[lengths.len() / 2..]);
    let q2 = median(&lengths);
    let q3 = median(&lengths[..lengths.len().div_ceil(2)]);
    tools.log(format_args!(
        "{} contigs, {total} bp, min/avg/max {shortest}/{mean:.1}/{longest}, N50 {n50}, L50 {l50}, GC {gc_pct:.2}%, {ns} ambiguous N bases, {gaps} gap bases",
        lengths.len()
    ))?;
    tools.log(format_args!(
        "Contig length quartiles: {q1:.0}, {q2:.0}, {q3:.0} bp"
    ))?;
    Ok(())
}
