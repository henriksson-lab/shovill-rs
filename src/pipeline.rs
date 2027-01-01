use crate::{
    Assemble, Assembler, IntermediateStorage, available_cpus, fastq, memory, polish,
    process::Tools, trim,
};
use anyhow::{Context, Result, anyhow, bail, ensure};
use noodles::fasta;
use regex::Regex;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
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
    if opts.intermediate_storage == IntermediateStorage::Memory {
        ensure!(
            matches!(opts.assembler, Assembler::Skesa) && opts.opts.is_none(),
            "memory storage requires the default SKESA backend without --opts"
        );
        ensure!(!opts.keepfiles, "--keepfiles requires disk storage");
        ensure!(
            opts.nocorr || opts.aligner == "bwa-mem2-rs",
            "memory storage requires the built-in BWA-MEM2 aligner"
        );
    }
    let outdir = output_directory(&opts.outdir, opts.force)?;
    let tools = Tools::new(tools_dir, &outdir)?;
    tools.validate_log(&reads)?;
    if opts.intermediate_storage == IntermediateStorage::Memory {
        return assemble(
            &opts, &tools, &outdir, None, &reads, cpus, ram, half_ram, &naming,
        );
    }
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
        &opts,
        &tools,
        &outdir,
        Some(&working),
        &reads,
        cpus,
        ram,
        half_ram,
        &naming,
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
    // mkdir("out/.") fails when "out" is new. Normalize dot components
    // without collapsing "..", which can cross a symlink.
    let path: PathBuf = path.components().collect();
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent)?;
    }
    match fs::create_dir(&path) {
        Ok(()) => {}
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && path.is_dir() => {
            ensure!(
                force,
                "{} already exists; use --force to replace Shovill outputs",
                path.display()
            );
        }
        Err(e) => {
            return Err(e).with_context(|| format!("creating output directory {}", path.display()));
        }
    }
    Ok(path.canonicalize()?)
}

#[allow(clippy::too_many_arguments)]
fn assemble(
    opts: &Assemble,
    tools: &Tools,
    outdir: &Path,
    work: Option<&Path>,
    reads: &[PathBuf; 2],
    cpus: usize,
    ram: usize,
    half_ram: usize,
    naming: &ContigNaming<'_>,
) -> Result<()> {
    tools.log("Reading input statistics")?;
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
        _ => estimate_genome_size(
            tools,
            &reads[0],
            work.unwrap_or(outdir),
            cpus,
            half_ram,
            opts.keepfiles,
            work.is_none(),
        )?,
    };
    let original_depth = bases / genome_size;
    tools.log(format_args!(
        "Genome size {genome_size} bp; estimated depth {original_depth}x"
    ))?;
    let mut fraction = (opts.depth > 0 && original_depth as f64 > opts.depth as f64 * 1.1)
        .then(|| format!("{:.4}", opts.depth as f64 / original_depth as f64).parse::<f64>())
        .transpose()?;
    let minlen = if opts.minlen == 0 {
        min_len / 2
    } else {
        opts.minlen
    };
    let Some(work) = work else {
        return memory::assemble(memory::Input {
            opts,
            tools,
            outdir,
            reads,
            cpus,
            ram,
            naming,
            genome_size,
            fraction,
            max_len,
            minlen,
        });
    };
    let mut inputs = [reads[0].as_path(), reads[1].as_path()];
    let sampled = [work.join("R1.sub.fq.gz"), work.join("R2.sub.fq.gz")];
    let prepared = [work.join("R1.fq.gz"), work.join("R2.fq.gz")];
    let output = [prepared[0].as_path(), prepared[1].as_path()];
    let log_sample = |count, factor| {
        tools.log(format_args!(
            "Subsampled to {count} read pairs at proportion {factor:.4}"
        ))
    };
    if let Some(factor) = fraction.filter(|_| opts.keepfiles) {
        let count = fastq::sample_pair(inputs, [&sampled[0], &sampled[1]], factor)?;
        log_sample(count, factor)?;
        inputs = [&sampled[0], &sampled[1]];
        fraction = None;
    }

    if opts.trim {
        tools.log("Trimming paired reads with Trimmomatic")?;
        if opts.keepfiles {
            fs::write(work.join("trimmomatic.fa"), trim::ADAPTERS)?;
        }
        if let Some(factor) = fraction {
            let count = trim::sample_and_trim(inputs, output, factor, cpus)?;
            log_sample(count, factor)?;
        } else {
            trim::files(inputs, output, cpus)?;
        }
    } else if let Some(factor) = fraction {
        let count = fastq::sample_pair(inputs, output, factor)?;
        log_sample(count, factor)?;
    } else {
        fastq::gzip_input(inputs[0], output[0])?;
        fastq::gzip_input(inputs[1], output[1])?;
    }

    let corrected = if opts.noreadcorr {
        prepared.clone()
    } else {
        tools.log("Correcting reads with Lighter")?;
        let stats = lighter::run(&lighter::Options {
            read_files: prepared.to_vec(),
            kmer_length: 32,
            genome_size,
            output_directory: work.to_path_buf(),
            threads: cpus,
            max_correction: Some(1),
            ..lighter::Options::default()
        })
        .context("Lighter read correction")?;
        tools.log(format_args!(
            "Lighter processed {} reads and corrected {} bases",
            stats.total_reads, stats.corrected_bases
        ))?;
        [work.join("R1.cor.fq.gz"), work.join("R2.cor.fq.gz")]
    };

    let (paired, merged) = if opts.nostitch {
        (corrected, None)
    } else {
        tools.log("Stitching read pairs with FLASH")?;
        let stats = flash::run(&flash::Options {
            input_files: corrected.to_vec(),
            combine: flash::CombineParams {
                min_overlap: 20,
                max_overlap: max_len,
                ..flash::CombineParams::default()
            },
            output_prefix: "flash".into(),
            output_directory: work.to_path_buf(),
            output_suffix: ".gz".into(),
            compression: flash::iostream_h::OutCompressionType::Gzip,
            threads: cpus,
            verbose: false,
            ..flash::Options::default()
        })
        .context("FLASH read stitching")?;
        tools.log(format_args!(
            "FLASH stitched {} pairs and retained {} unmerged pairs",
            stats.num_innie + stats.num_outie,
            stats.num_uncombined
        ))?;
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
                pilon_workers: opts.pilon_workers,
                aligner: &opts.aligner,
            },
        )?;
        (polished.fasta.as_path(), Some(polished.changes.as_path()))
    };

    let final_fasta = work.join("contigs.fa");
    let changes = changes_path.map(fs::read_to_string).transpose()?;
    summarize(
        BufReader::new(File::open(fasta_path)?),
        changes.as_deref(),
        BufWriter::new(File::create(&final_fasta)?),
        naming,
        assembler_name,
        minlen,
        opts.mincov,
        opts.depth,
        tools,
    )?;
    publish(
        File::open(&final_fasta)?,
        outdir,
        "contigs.fa",
        reads,
        opts.force,
    )?;
    if let Some(graph) = graph {
        let extension = graph
            .extension()
            .and_then(|ext| ext.to_str())
            .unwrap_or("gfa");
        publish(
            File::open(&graph)?,
            outdir,
            &format!("{assembler_name}.{extension}"),
            reads,
            opts.force,
        )?;
    }
    if let Some(changes) = changes_path {
        publish(
            File::open(changes)?,
            outdir,
            "shovill.corrections",
            reads,
            opts.force,
        )?;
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
    keepfiles: bool,
    in_memory: bool,
) -> Result<u64> {
    use kmc::kmc_core::{
        runner_run_stage1, runner_run_stage2, runner_runner, stage1_params, stage2_params,
        stage2_params_set_nthreads,
    };

    let path = |path: &Path| {
        path.to_str()
            .map(str::to_owned)
            .with_context(|| format!("KMC requires a UTF-8 path: {}", path.display()))
    };
    let n_threads = u32::try_from(cpus).context("invalid KMC thread count")?;
    let max_ram_gb = u32::try_from(ram).context("invalid KMC memory budget")?;
    let stage1 = stage1_params {
        input_files: vec![path(r1)?],
        tmp_path: path(work)?,
        kmer_len: 21,
        ram_only_mode: in_memory,
        n_threads,
        max_ram_gb,
        ..Default::default()
    };
    let mut stage2 = stage2_params {
        max_ram_gb,
        strict_memory_mode: !in_memory,
        cutoff_min: 10,
        output_file_name: path(&work.join("genome-size"))?,
        without_output: !keepfiles,
        ..Default::default()
    };
    stage2_params_set_nthreads(&mut stage2, n_threads).map_err(|error| anyhow!(error))?;

    tools.log("Estimating genome size with KMC")?;
    let mut runner = runner_runner();
    runner_run_stage1(&mut runner, &stage1)
        .map_err(|error| anyhow!(error))
        .context("KMC counting")?;
    let stats = runner_run_stage2(&runner, &stage2)
        .map_err(|error| anyhow!(error))
        .context("KMC sorting")?;
    let bases = stats
        .n_unique_kmers
        .checked_sub(stats.n_below_cutoff_min)
        .and_then(|retained| retained.checked_sub(stats.n_above_cutoff_max))
        .context("KMC reported inconsistent k-mer counts")?;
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
        let path = |path: &Path| {
            path.to_str()
                .map(str::to_owned)
                .with_context(|| format!("SKESA requires a UTF-8 input path: {}", path.display()))
        };
        let mut files = vec![format!(
            "{},{}",
            path(&self.paired[0])?,
            path(&self.paired[1])?
        )];
        if let Some(merged) = &self.merged {
            files.push(path(merged)?);
        }
        files.sort();
        let cores = self.cpus.min(available_cpus()).max(1);
        let draft = self.work.join("skesa.fasta");
        let graph = self.work.join("skesa.gfa");

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(cores)
            .build()
            .context("starting SKESA workers")?;
        tools.log("Assembling draft with SKESA")?;
        let packed = if extra.is_empty() {
            Some(pool.install(|| self.assemble_skesa(tools, &files, &draft, cores))?)
        } else {
            // Options explicitly forwarded to the CLI can use its full argument set.
            let mut command = tools.command("skesa-rs");
            command.arg("skesa");
            for file in &files {
                command.arg("--reads").arg(file);
            }
            command
                .arg("--cores")
                .arg(cores.to_string())
                .args(extra)
                .arg("--contigs_out")
                .arg(&draft)
                .args(["--min_contig", "1", "--vector_percent", "1"])
                .arg("--memory")
                .arg(self.ram.to_string());
            tools.run(&mut command)?;
            None
        };
        ensure!(draft.metadata()?.len() > 0, "SKESA emitted an empty FASTA");

        tools.log("Constructing SKESA GFA")?;
        let config = skesa::gfa::connector::ConnectorConfig {
            cores,
            ..Default::default()
        };
        let mut gfa = BufWriter::new(File::create(&graph)?);
        pool.install(|| {
            if let Some(reads) = packed {
                skesa::gfa::connector::connect_contigs_from_reads(
                    reads,
                    BufReader::new(File::open(&draft)?),
                    &config,
                    &mut gfa,
                    None,
                )
            } else {
                skesa::gfa::connector::connect_contigs(
                    &files, &draft, None, &config, &mut gfa, None,
                )
            }
            .map_err(|error| anyhow!(error))
            .context("SKESA GFA connector")
        })?;
        gfa.flush()?;
        Ok((draft, Some(graph), "skesa"))
    }

    fn assemble_skesa(
        &self,
        tools: &Tools,
        files: &[String],
        draft: &Path,
        ncores: usize,
    ) -> Result<Vec<skesa::reads_getter::ReadPair>> {
        let log = skesa::output::SharedWriterOutput::new(tools.log_file()?);
        let mut input = skesa::reads_getter::ReadsGetter::new_with_ncores_and_output(
            files, false, ncores, &log,
        )
        .map_err(|error| anyhow!(error))
        .context("loading SKESA reads")?;
        let reads = std::mem::take(input.reads_mut());
        write_skesa_draft(
            &reads,
            BufWriter::new(File::create(draft)?),
            tools,
            ncores,
            self.ram,
        )?;
        Ok(reads)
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

pub(crate) fn write_skesa_draft(
    reads: &[skesa::reads_getter::ReadPair],
    mut fasta: impl Write,
    tools: &Tools,
    ncores: usize,
    ram: usize,
) -> Result<()> {
    let log = skesa::output::SharedWriterOutput::new(tools.log_file()?);
    let params = skesa::assembler::AssemblerParams {
        ncores,
        memory_gb: ram,
        retain_all_iterations: false,
        retain_all_graphs: false,
        ..Default::default()
    };
    let raw_kmers: usize = reads
        .iter()
        .map(|pair| pair[0].kmer_num(params.min_kmer) + pair[1].kmer_num(params.min_kmer))
        .sum();
    ensure!(
        raw_kmers > 0,
        "reads are too short for SKESA's minimum k-mer length"
    );
    skesa::sorted_counter::sorted_counter_plan(raw_kmers, reads.len(), params.min_kmer, ram)
        .map_err(|error| anyhow!(error))?;

    let result = skesa::assembler::run_assembly_with_output(reads, &params, &[], &log)
        .map_err(|error| anyhow!(error))
        .context("SKESA assembly")?;
    if let Some((kmer_len, kmers)) = result.graphs.first() {
        skesa::contig_output::write_contigs_with_abundance(
            &mut fasta,
            &result.contigs,
            kmers,
            *kmer_len,
            1,
            params.original_circular_snps,
        )?;
    } else {
        skesa::contig_output::write_contigs(&mut fasta, &result.contigs, 1)?;
    }
    fasta.flush()?;
    Ok(())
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

/// Stage each output on its destination filesystem. A failed copy must
/// leave the previous result intact, including when using --force.
pub(crate) fn publish(
    mut source: impl std::io::Read,
    outdir: &Path,
    name: &str,
    inputs: &[PathBuf],
    force: bool,
) -> Result<()> {
    ensure!(
        Path::new(name).file_name() == Some(std::ffi::OsStr::new(name)),
        "expected an output filename"
    );
    let destination = outdir.join(name);
    let existing = match destination.symlink_metadata() {
        Ok(meta) => {
            ensure!(force, "{} already exists", destination.display());
            ensure!(
                meta.is_file(),
                "refusing to replace non-regular file {}",
                destination.display()
            );
            ensure!(
                !meta.permissions().readonly(),
                "read-only output: {}",
                destination.display()
            );
            crate::process::protect_inputs(&destination, &meta, inputs)?;
            Some(meta)
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => return Err(e.into()),
    };
    #[cfg(unix)]
    let mut temp = {
        use std::os::unix::fs::PermissionsExt;
        // Never grant more access than the existing destination.
        let mode = existing
            .as_ref()
            .map_or(0o666, |meta| meta.permissions().mode() & 0o666);
        tempfile::Builder::new()
            .permissions(fs::Permissions::from_mode(mode))
            .tempfile_in(outdir)?
    };
    #[cfg(not(unix))]
    let previous = existing
        .as_ref()
        .map(|_| same_file::Handle::from_path(&destination))
        .transpose()?;
    #[cfg(not(unix))]
    let mut temp = tempfile::NamedTempFile::new_in(outdir)?;
    std::io::copy(&mut source, temp.as_file_mut())
        .with_context(|| format!("writing {}", destination.display()))?;
    // A successful write can still fail during delayed allocation or writeback.
    // Ask the filesystem for those errors before replacing an older result.
    temp.as_file()
        .sync_all()
        .with_context(|| format!("syncing {}", destination.display()))?;
    if let Some(original) = existing {
        // Staging may take a long time. Recheck the file approved for
        // replacement, including permissions used to create the temporary.
        let current = destination.symlink_metadata()?;
        #[cfg(unix)]
        let unchanged = {
            use std::os::unix::fs::MetadataExt;
            (original.dev(), original.ino()) == (current.dev(), current.ino())
        };
        #[cfg(not(unix))]
        let unchanged = Some(same_file::Handle::from_path(&destination)?) == previous;
        ensure!(
            current.is_file()
                && unchanged
                && original.permissions() == current.permissions()
                && original.len() == current.len()
                && original.modified()? == current.modified()?,
            "{} changed while writing",
            destination.display()
        );
        temp.persist(&destination)
    } else {
        // Even with --force a file that appeared during the copy has never
        // been checked for input aliases or private permissions.
        temp.persist_noclobber(&destination)
    }
    .with_context(|| format!("publishing {}", destination.display()))?;
    Ok(())
}

pub(crate) struct ContigNaming<'a> {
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
pub(crate) fn summarize(
    input: impl BufRead,
    changes: Option<&str>,
    mut fasta: impl Write,
    naming: &ContigNaming<'_>,
    assembler: &str,
    minlen: usize,
    mincov: f64,
    depth: u64,
    tools: &Tools,
) -> Result<()> {
    let mut changes_by_name = HashMap::<String, usize>::new();
    if let Some(changes) = changes {
        for line in changes.lines() {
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
    let mut reader = fasta::io::Reader::new(input);
    let mut contigs: Vec<_> = reader.records().collect::<std::io::Result<_>>()?;
    contigs.sort_by_key(|a| std::cmp::Reverse(a.sequence().len()));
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

#[cfg(test)]
mod file_safety {
    use super::*;
    use std::io::{self, Read};

    struct FailedRead;

    impl Read for FailedRead {
        fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
            Err(io::Error::other("simulated source failure"))
        }
    }

    #[test]
    fn output_directory_accepts_trailing_dot() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("nested/out/.");
        let created = output_directory(&path, false)?;
        assert_eq!(created, path.canonicalize()?);
        assert!(output_directory(&path, false).is_err());
        assert_eq!(created, output_directory(&path, true)?);
        Ok(())
    }

    #[test]
    fn failed_replacement_preserves_old_output() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = output_directory(&root.path().join("nested/out"), false)?;
        assert!(output_directory(&dir, false).is_err());
        assert_eq!(output_directory(&dir, true)?, dir);
        publish(&b"old"[..], &dir, "result", &[], false)?;
        let file = dir.join("result");
        assert!(publish(&b"new"[..], &dir, "result", &[], false).is_err());
        assert!(
            publish(
                b"partial".as_slice().chain(FailedRead),
                &dir,
                "result",
                &[],
                true
            )
            .is_err()
        );
        assert_eq!(fs::read(&file)?, b"old");
        assert_eq!(fs::read_dir(&dir)?.count(), 1);
        publish(&b"new"[..], &dir, "result", &[], true)?;
        assert_eq!(fs::read(file)?, b"new");
        Ok(())
    }

    #[test]
    fn protects_inputs_and_directories() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let file = dir.join("shovill.log");
        fs::write(&file, b"input")?;
        let inputs = [file.canonicalize()?];
        let tools = Tools::new(None, dir)?;
        assert!(tools.validate_log(&inputs).is_err());
        assert!(publish(&b"new"[..], dir, "shovill.log", &inputs, true).is_err());
        assert_eq!(fs::read(&file)?, b"input");
        assert!(output_directory(&file, true).is_err());
        fs::create_dir(dir.join("result"))?;
        assert!(publish(&b"new"[..], dir, "result", &[], true).is_err());
        assert!(dir.join("result").is_dir());
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn log_and_results_do_not_follow_links() -> Result<()> {
        use std::os::unix::fs::symlink;
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let log = dir.join("shovill.log");
        let file = dir.join("existing");
        fs::write(&file, b"old")?;
        let tools = Tools::new(None, dir)?;
        symlink(&file, &log)?;
        assert!(tools.log_file().is_err());
        assert!(publish(&b"new"[..], dir, "shovill.log", &[], true).is_err());
        assert!(log.is_symlink());
        fs::remove_file(&log)?;
        fs::hard_link(&file, &log)?;
        assert!(tools.log_file().is_err());
        assert_eq!(fs::read(&file)?, b"old");
        Ok(())
    }

    #[test]
    fn rejects_hard_linked_inputs_before_writing() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let source = dir.join("source");
        fs::write(&source, b"input")?;
        let inputs = [source.canonicalize()?];
        for name in ["result", "shovill.log"] {
            fs::hard_link(&source, dir.join(name))?;
        }
        let tools = Tools::new(None, dir)?;
        assert!(tools.validate_log(&inputs).is_err());
        assert!(publish(&b"new"[..], dir, "result", &inputs, true).is_err());
        assert_eq!(fs::read(dir.join("result"))?, b"input");
        assert_eq!(fs::read(source)?, b"input");
        Ok(())
    }

    #[test]
    fn replacement_honors_read_only_files() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let tools = Tools::new(None, dir)?;
        let path = dir.join("shovill.log");
        fs::write(&path, b"old")?;
        let original = path.metadata()?.permissions();
        let mut locked = original.clone();
        locked.set_readonly(true);
        fs::set_permissions(&path, locked)?;
        let log = tools.log_file();
        let result = publish(&b"new"[..], dir, "shovill.log", &[], true);
        fs::set_permissions(&path, original)?;
        assert!(log.is_err());
        assert!(result.is_err());
        assert_eq!(fs::read(path)?, b"old");
        Ok(())
    }

    #[test]
    fn replacement_does_not_clobber_a_concurrent_writer() -> Result<()> {
        struct ConcurrentWrite(PathBuf);
        impl Read for ConcurrentWrite {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                fs::write(&self.0, b"another writer")?;
                Ok(0)
            }
        }
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let file = dir.join("result");
        for existing in [false, true] {
            if existing {
                fs::write(&file, b"old")?;
            }
            assert!(publish(ConcurrentWrite(file.clone()), dir, "result", &[], true).is_err());
            assert_eq!(fs::read(&file)?, b"another writer");
            assert_eq!(fs::read_dir(dir)?.count(), 1);
        }
        Ok(())
    }

    #[test]
    fn replacement_stays_in_output_directory() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = output_directory(&root.path().join("out"), false)?;
        let file = root.path().join("result");
        fs::write(&file, b"old")?;
        assert!(publish(&b"new"[..], &dir, "../result", &[], true).is_err());
        assert_eq!(fs::read(file)?, b"old");
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn replacement_keeps_private_output_private() -> Result<()> {
        use std::os::unix::fs::PermissionsExt;
        let root = tempfile::tempdir()?;
        let file = root.path().join("private");
        fs::write(&file, b"old")?;
        fs::set_permissions(&file, fs::Permissions::from_mode(0o600))?;
        publish(&b"new"[..], root.path(), "private", &[], true)?;
        assert_eq!(file.metadata()?.permissions().mode() & 0o077, 0);
        Ok(())
    }
}
