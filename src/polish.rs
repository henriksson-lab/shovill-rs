use crate::{
    process::Tools,
    samclip::{ClipFilter, require_reference_name},
};
use anyhow::{Context, Result, ensure};
use noodles::sam::alignment::Record as _;
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, bgzf, csi, fasta, sam};
use shovill_rs::fastq::ReadPair;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::process::Stdio;

pub struct PolishOptions<'a> {
    pub reference: &'a Path,
    pub reads: Option<[&'a Path; 2]>,
    pub sam: Option<&'a Path>,
    pub work: &'a Path,
    pub threads: usize,
    pub sort_memory: usize,
    pub pilon_workers: NonZeroUsize,
    pub aligner: &'a str,
}

pub struct Polished {
    pub fasta: PathBuf,
    pub changes: PathBuf,
}

pub fn run(tools: &Tools, opts: &PolishOptions<'_>) -> Result<Polished> {
    let fasta = opts.work.join("pilon.fasta");
    let changes = opts.work.join("pilon.changes");
    let index = fasta::fs::index(opts.reference).context("indexing polishing reference")?;
    let fai_path = opts.work.join("polishing-reference.fai");
    let mut fai = fasta::fai::io::Writer::new(BufWriter::new(File::create(fai_path)?));
    fai.write_index(&index)?;
    fai.get_mut().flush()?;
    let clip = ClipFilter::new(&index, 5);
    let unsorted = opts.work.join("alignments.unsorted.bam");
    let sorted = opts.work.join("shovill.bam");
    if let Some(path) = opts.sam {
        write_filtered_bam(BufReader::new(File::open(path)?), &unsorted, &clip)?;
    } else {
        let reads = opts.reads.context("two reads are required for alignment")?;
        let prefix = opts.work.join("polishing-index");
        tools.run(
            tools
                .command(opts.aligner)
                .arg("index")
                .arg("-p")
                .arg(&prefix)
                .arg(opts.reference),
        )?;
        let mut command = tools.command(opts.aligner);
        command
            .args(["mem", "-v", "3", "-x", "intractg", "-t"])
            .arg(opts.threads.to_string())
            .arg(prefix)
            .args(reads)
            .stdout(Stdio::piped())
            .stderr(tools.log_file()?);
        tools.log(format_args!("{command:?}"))?;
        let mut child = command
            .spawn()
            .with_context(|| format!("could not run {command:?}"))?;
        let sam = BufReader::new(child.stdout.take().context("missing aligner stdout")?);
        let result = write_filtered_bam(sam, &unsorted, &clip);
        if result.is_err() {
            let _ = child.kill();
        }
        let status = child.wait()?;
        result?;
        ensure!(status.success(), "alignment failed with {status}");
    }
    let sort_threads = (opts.threads / 4).max(1);
    tools.run(
        tools
            .command("samtools-rs")
            .args(["sort", "--no-PG", "--write-index", "-@"])
            .arg((sort_threads - 1).to_string())
            .arg("-m")
            .arg(opts.sort_memory.to_string())
            .arg("-T")
            .arg(opts.work.join("sort-"))
            .arg("-o")
            .arg(&sorted)
            .arg(&unsorted),
    )?;
    fs::remove_file(unsorted)?;
    tools.log(format_args!(
        "Polishing assembly with Pilon ({} pileup workers)",
        opts.pilon_workers
    ))?;
    let config = pilon_config()?;
    let mut inputs = [pilon::bam_file::BamFile::new(
        sorted,
        pilon::bam_file::BamType::Frags,
        pilon::bam_file::ReadType::Short,
    )?];
    let mut genome = pilon::genome_file::GenomeFile::new(opts.reference, &config)?;
    let mut fasta_writer = BufWriter::new(File::create(&fasta)?);
    let mut changes_writer = BufWriter::new(File::create(&changes)?);
    genome
        .polish_into_with_workers(
            &mut inputs,
            &config,
            &mut fasta_writer,
            &mut changes_writer,
            opts.pilon_workers,
        )
        .context("Pilon assembly polishing")?;
    Ok(Polished { fasta, changes })
}

fn pilon_config() -> std::io::Result<pilon::pilon::Config> {
    pilon::pilon::Config::new(
        pilon::pilon::Options {
            minmq: 60,
            minqual: 3,
            mindepth: 0.25,
            fix: vec!["bases".into()],
            changes: true,
            ..Default::default()
        },
        Vec::new(),
    )
}

pub(crate) fn in_memory(
    reference: &[u8],
    pairs: &[ReadPair],
    threads: usize,
    workers: NonZeroUsize,
    tools: &Tools,
) -> Result<pilon::pilon::PolishedGenome> {
    use bwa::mem_api::{MemAligner, MemReadPair};
    use csi::binning_index::{
        Indexer,
        index::reference_sequence::{bin::Chunk, index::BinnedIndex},
    };
    tools.log("Indexing the polishing reference in memory")?;
    let mut aligner =
        MemAligner::from_fasta(reference, threads).map_err(|error| anyhow::anyhow!(error))?;
    aligner.set_intra_contig_preset();
    let header_text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n{}",
        aligner
            .sam_header()
            .map_err(|error| anyhow::anyhow!(error))?
    );
    let header = header_text.parse::<sam::Header>()?;
    let lengths = fasta::fai::Index::from(
        header
            .reference_sequences()
            .iter()
            .map(|(name, sequence)| {
                fasta::fai::Record::new(
                    name.clone(),
                    usize::from(sequence.length()) as u64,
                    0,
                    0,
                    0,
                )
            })
            .collect::<Vec<_>>(),
    );
    let clip = ClipFilter::new(&lengths, 5);
    tools.log("Aligning reads with BWA-MEM2 in memory")?;
    let mut records = Vec::new();
    let mut record = sam::Record::default();
    let mut consume = |lines: &str| -> std::result::Result<(), String> {
        (|| -> Result<()> {
            let mut reader = sam::io::Reader::new(lines.as_bytes());
            while reader.read_record(&mut record)? != 0 {
                if retain_alignment(&record, &clip)? {
                    let reference = record.reference_sequence_id(&header).transpose()?;
                    let start = record.alignment_start().transpose()?.map_or(0, usize::from);
                    let reverse = sam::alignment::Record::flags(&record)?.is_reverse_complemented();
                    let key = (reference.unwrap_or(usize::MAX), start, reverse);
                    records.push((key, std::mem::take(&mut record)));
                }
            }
            Ok(())
        })()
        .map_err(|error| format!("{error:#}"))
    };
    let mut batch = Vec::new();
    let mut bases = 0u64;
    let limit = aligner.batch_bases();
    for [first, second] in pairs {
        let name = mate_name(first.name());
        ensure!(
            name == mate_name(second.name()),
            "polishing mate names do not match"
        );
        batch.push(MemReadPair {
            name: std::str::from_utf8(name)?,
            r1: first.sequence(),
            q1: first.quality_scores(),
            r2: second.sequence(),
            q2: second.quality_scores(),
        });
        bases += (first.sequence().len() + second.sequence().len()) as u64;
        if bases >= limit {
            aligner
                .align_pairs_into(&batch, &mut consume)
                .map_err(|error| anyhow::anyhow!(error))?;
            batch.clear();
            bases = 0;
        }
    }
    aligner
        .align_pairs_into(&batch, &mut consume)
        .map_err(|error| anyhow::anyhow!(error))?;
    drop(aligner);

    tools.log("Sorting and indexing polishing alignments in memory")?;
    // The strand tie-break matches coordinate sorting in SAMtools.
    records.sort_by_key(|(key, _)| *key);
    let mut bam = bam::io::Writer::new(Vec::new());
    bam.write_header(&header)?;
    let mut indexer = Indexer::<BinnedIndex>::new(14, 6);
    for (_, record) in records {
        let start = bam.get_ref().virtual_position();
        bam.write_alignment_record(&header, &record)?;
        let end = bam.get_ref().virtual_position();
        let context = match (
            record.reference_sequence_id(&header).transpose()?,
            record.alignment_start().transpose()?,
            record.alignment_end().transpose()?,
        ) {
            (Some(id), Some(start), Some(end)) => Some((
                id,
                start,
                end,
                !sam::alignment::Record::flags(&record)?.is_unmapped(),
            )),
            _ => None,
        };
        indexer.add_record(context, Chunk::new(start, end))?;
    }
    bam.try_finish()?;
    let mut input = [pilon::bam_file::BamFile::from_bytes(
        "Shovill in-memory alignments",
        bam.into_inner().into_inner().into(),
        indexer.build(header.reference_sequences().len()),
        pilon::bam_file::BamType::Frags,
        pilon::bam_file::ReadType::Short,
    )?];
    tools.log(format_args!(
        "Polishing assembly with Pilon ({workers} pileup workers)"
    ))?;
    let config = pilon_config()?;
    let mut genome = pilon::genome_file::GenomeFile::from_fasta(reference, &config)?;
    let mut fasta = Vec::new();
    let mut changes = Vec::new();
    genome.polish_into_with_workers(&mut input, &config, &mut fasta, &mut changes, workers)?;
    Ok(pilon::pilon::PolishedGenome { fasta, changes })
}

fn mate_name(name: &[u8]) -> &[u8] {
    match name {
        [rest @ .., b'/', suffix] if !rest.is_empty() && suffix.is_ascii_digit() => rest,
        _ => name,
    }
}

fn retain_alignment(record: &sam::Record, clip: &ClipFilter) -> Result<bool> {
    let cigar = record.cigar();
    if !ClipFilter::clipped(cigar.as_ref()) {
        return Ok(true);
    }
    let name = require_reference_name(record.reference_sequence_name().map(AsRef::as_ref))?;
    let start = record.alignment_start().transpose()?.map_or(0, usize::from) as u64;
    // Perl's length("*") is one for an absent SAM SEQ.
    clip.keep_clipped(cigar.as_ref(), name, start, record.sequence().len().max(1))
}

fn write_filtered_bam(input: impl BufRead, output: &Path, clip: &ClipFilter) -> Result<()> {
    let mut reader = sam::io::Reader::new(input);
    let header = reader.read_header().context("reading SAM header")?;
    ensure!(
        !header.reference_sequences().is_empty(),
        "SAM header has no reference sequences"
    );
    let writer = bgzf::io::writer::Builder::default()
        .set_compression_level(bgzf::io::writer::CompressionLevel::NONE)
        .build_from_writer(BufWriter::new(File::create(output)?));
    let mut writer = bam::io::Writer::from(writer);
    writer.write_header(&header)?;
    let mut record = sam::Record::default();
    while reader.read_record(&mut record)? != 0 {
        if !retain_alignment(&record, clip)? {
            continue;
        }
        writer.write_alignment_record(&header, &record)?;
    }
    writer.try_finish()?;
    writer.into_inner().into_inner().flush()?;
    Ok(())
}
