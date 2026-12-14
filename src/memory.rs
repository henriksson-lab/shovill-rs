use crate::{
    Assemble, fastq,
    pipeline::{ContigNaming, summarize, write_skesa_draft},
    polish,
    process::Tools,
    trim,
};
use anyhow::{Context, Result, anyhow, ensure};
use rayon::prelude::*;
use shovill_rs::fastq::PairedReader;
use shovill_rs::read_batch::{PairBatch, ReadView};
use skesa::reads_getter::ReadsBuilder;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};

pub(crate) struct Input<'a> {
    pub opts: &'a Assemble,
    pub tools: &'a Tools,
    pub outdir: &'a Path,
    pub reads: &'a [PathBuf; 2],
    pub cpus: usize,
    pub ram: usize,
    pub naming: &'a ContigNaming<'a>,
    pub genome_size: u64,
    pub fraction: Option<f64>,
    pub max_len: usize,
    pub minlen: usize,
}

pub(crate) fn assemble(input: Input<'_>) -> Result<()> {
    let Input {
        opts,
        tools,
        outdir,
        reads,
        cpus,
        ram,
        naming,
        fraction,
        minlen,
        ..
    } = input;
    tools.log("Keeping intermediates in memory")?;
    let mut source =
        PairedReader::from_readers(fastq::reader(&reads[0])?, fastq::reader(&reads[1])?);
    let cores = cpus.min(crate::available_cpus()).max(1);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(cores).build()?;
    let (prepared, count) = if opts.trim {
        tools.log(if fraction.is_some() {
            "Trimming paired reads with Trimmomatic while subsampling"
        } else {
            "Trimming paired reads with Trimmomatic"
        })?;
        trim::memory(&mut source, fraction, &pool)?
    } else {
        let mut prepared = PairBatch::default();
        if fraction.is_some() {
            tools.log("Subsampling reads")?;
        }
        let count = source.sample_chunks(
            fraction,
            std::num::NonZeroUsize::new(1024).unwrap(),
            |batch| {
                for pair in batch {
                    prepared.push(pair.each_ref().map(ReadView::from))?;
                }
                Ok(())
            },
        )?;
        (prepared, count)
    };
    if let Some(fraction) = fraction {
        ensure!(count > 0, "depth reduction discarded all read pairs");
        tools.log(format_args!(
            "Subsampled to {count} read pairs at proportion {fraction:.4}"
        ))?;
    }

    let packed = packed_reads(&prepared, &input, &pool)?;
    let (draft, graph) = pool.install(|| -> Result<_> {
        tools.log("Assembling draft with SKESA")?;
        let mut draft = Vec::new();
        write_skesa_draft(&packed, &mut draft, tools, cores, ram)?;
        ensure!(!draft.is_empty(), "SKESA emitted an empty FASTA");
        tools.log("Constructing SKESA GFA")?;
        let config = skesa::gfa::connector::ConnectorConfig {
            cores,
            ..Default::default()
        };
        let mut graph = Vec::new();
        skesa::gfa::connector::connect_contigs_from_reads(
            packed,
            draft.as_slice(),
            &config,
            &mut graph,
            None,
        )
        .map_err(|error| anyhow!(error))
        .context("SKESA GFA connector")?;
        Ok((draft, graph))
    })?;

    let (fasta, changes) = if opts.nocorr {
        (draft, None)
    } else {
        let polished = polish::in_memory(&draft, prepared, cpus, opts.pilon_workers, tools)?;
        (polished.fasta, Some(polished.changes))
    };
    tools.log("Finalizing assembly outputs")?;
    let mut final_fasta = Vec::new();
    summarize(
        fasta.as_slice(),
        changes.as_deref().map(std::str::from_utf8).transpose()?,
        &mut final_fasta,
        naming,
        "skesa",
        minlen,
        opts.mincov,
        opts.depth,
        tools,
    )?;

    write_output(outdir, "contigs.fa", &final_fasta, reads, opts.force)?;
    write_output(outdir, "skesa.gfa", &graph, reads, opts.force)?;
    if let Some(changes) = changes {
        write_output(outdir, "shovill.corrections", &changes, reads, opts.force)?;
    }
    Ok(())
}

fn write_output(
    outdir: &Path,
    name: &str,
    contents: &[u8],
    reads: &[PathBuf; 2],
    force: bool,
) -> Result<()> {
    let path = outdir.join(name);
    if force && path.symlink_metadata().is_ok() {
        if let Ok(existing) = path.canonicalize() {
            ensure!(
                !reads.contains(&existing),
                "output would replace an input: {}",
                path.display()
            );
        }
        fs::remove_file(&path)?;
    }
    let mut output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&path)
        .with_context(|| format!("creating {}", path.display()))?;
    output.write_all(contents)?;
    Ok(())
}

fn packed_reads(
    pairs: &PairBatch,
    input: &Input<'_>,
    pool: &rayon::ThreadPool,
) -> Result<Vec<skesa::reads_getter::ReadPair>> {
    let skip_correction = input.opts.noreadcorr;
    let skip_stitching = input.opts.nostitch;
    let mut packed = ReadsBuilder::new();
    if skip_correction && skip_stitching {
        for [first, second] in pairs.iter() {
            packed
                .push_pair(first.sequence, second.sequence)
                .map_err(|error| anyhow!(error))?;
        }
        return packed
            .finish(pool.current_num_threads())
            .map_err(|error| anyhow!(error));
    }

    if !skip_correction {
        input.tools.log("Correcting reads with Lighter")?;
    }
    let mut groups = vec![
        Vec::with_capacity(pairs.len()),
        Vec::with_capacity(pairs.len()),
    ];
    for pair in pairs.iter() {
        for (reads, read) in groups.iter_mut().zip(pair) {
            let mut id = Vec::with_capacity(2 + read.name.len() + read.description.len());
            id.push(b'@');
            id.extend_from_slice(read.name);
            if !read.description.is_empty() {
                id.push(b' ');
                id.extend_from_slice(read.description);
            }
            reads.push(lighter::Read::new(id, read.sequence, read.quality_scores));
        }
    }

    if !skip_correction {
        let mut config = lighter::CorrectionConfig::new(32, input.genome_size);
        config.threads = input.cpus;
        config.max_correction = Some(1);
        let stats =
            lighter::run_in_memory(&mut groups, &config).context("Lighter read correction")?;
        input.tools.log(format_args!(
            "Lighter processed {} reads and corrected {} bases",
            stats.total_reads, stats.corrected_bases
        ))?;
    }

    let [first, second] = groups.as_mut_slice() else {
        unreachable!()
    };
    if skip_stitching {
        for (left, right) in first.iter().zip(second) {
            packed
                .push_pair(&left.seq, &right.seq)
                .map_err(|error| anyhow!(error))?;
        }
    } else {
        input.tools.log("Stitching read pairs with FLASH")?;
        let config = flash::CombineParams {
            min_overlap: 20,
            max_overlap: input.max_len,
            ..Default::default()
        };
        let outcomes = pool.install(|| {
            first
                .par_iter_mut()
                .zip(second.par_iter_mut())
                .map_init(
                    || (flash::Read::default(), flash::Read::default()),
                    |(reverse, merged), (left, right)| {
                        stitch(left, right, reverse, merged, &config)
                    },
                )
                .collect::<Result<Vec<_>>>()
        })?;
        // The file backend loads the stitched-fragment file before the mate files.
        let mut stitched = 0;
        for (left, &merged) in first.iter().zip(&outcomes) {
            if merged {
                packed
                    .push_single(&left.seq)
                    .map_err(|error| anyhow!(error))?;
                stitched += 1;
            }
        }
        for ((left, right), merged) in first.iter().zip(second).zip(outcomes) {
            if !merged {
                packed
                    .push_pair(&left.seq, &right.seq)
                    .map_err(|error| anyhow!(error))?;
            }
        }
        input.tools.log(format_args!(
            "FLASH stitched {stitched} pairs and retained {} unmerged pairs",
            pairs.len() - stitched
        ))?;
    }
    packed
        .finish(pool.current_num_threads())
        .map_err(|error| anyhow!(error))
}

fn stitch(
    left: &mut lighter::Read,
    right: &mut lighter::Read,
    reverse: &mut flash::Read,
    merged: &mut flash::Read,
    config: &flash::CombineParams,
) -> Result<bool> {
    let make_read = |read: &mut lighter::Read| -> Result<_> {
        let mut read = flash::Read::new(
            std::mem::take(&mut read.id),
            std::mem::take(&mut read.seq),
            std::mem::take(&mut read.qual),
        );
        flash::read_util::clean_read(&mut read, 33, "prepared reads", 0)?;
        Ok(read)
    };
    let first = make_read(left)?;
    let second = make_read(right)?;
    let stitched = flash::stitch_pair_into(&first, &second, reverse, merged, config)
        != flash::CombineStatus::NotCombined;
    left.seq = if stitched {
        std::mem::take(&mut merged.seq)
    } else {
        first.seq
    };
    right.seq = second.seq;
    Ok(stitched)
}
