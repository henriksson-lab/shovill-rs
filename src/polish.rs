use crate::{
    process::Tools,
    samclip::{ClipFilter, require_reference_name},
};
use anyhow::{Context, Result, ensure};
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, bgzf, fasta, sam};
use pilon::alignment_batch::{AlignmentBatch, PileupRead};
use sam::alignment::record::cigar::{Op, op::Kind};
use shovill_rs::read_batch::PairBatch;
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
    pairs: PairBatch,
    threads: usize,
    workers: NonZeroUsize,
    tools: &Tools,
) -> Result<pilon::pilon::PolishedGenome> {
    use bwa::mem_api::MemAligner;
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
    let assembled = std::thread::scope(|scope| {
        // The adapter converts and packs one batch while BWA aligns the next.
        let (send, receive) = std::sync::mpsc::sync_channel(0);
        let collector = std::thread::Builder::new()
            .name("polishing-alignments".into())
            .spawn_scoped(scope, || collect_alignments(receive, header, &clip))?;
        let aligned = send_alignment_batches(&mut aligner, &pairs, send);
        let assembled = collector
            .join()
            .map_err(|_| anyhow::anyhow!("polishing alignment collector panicked"))??;
        aligned?;
        Ok::<_, anyhow::Error>(assembled)
    })?;
    drop(aligner);
    drop(pairs);

    tools.log("Sorting and indexing polishing alignments in memory")?;
    let mut input = [pilon::bam_file::BamFile::from_alignments(
        "Shovill in-memory alignments",
        assembled,
        pilon::bam_file::BamType::Frags,
        pilon::bam_file::ReadType::Short,
    )];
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

fn send_alignment_batches(
    aligner: &mut bwa::mem_api::MemAligner,
    pairs: &PairBatch,
    send: std::sync::mpsc::SyncSender<Vec<bwa::mem_api::MemAlignedRead>>,
) -> Result<()> {
    use bwa::mem_api::MemReadPair;
    let mut batch = Vec::new();
    let mut bases = 0u64;
    let limit = aligner.batch_bases();
    for [first, second] in pairs.iter() {
        let name = mate_name(first.name);
        ensure!(
            name == mate_name(second.name),
            "polishing mate names do not match"
        );
        batch.push(MemReadPair {
            name: std::str::from_utf8(name)?,
            r1: first.sequence,
            q1: first.quality_scores,
            r2: second.sequence,
            q2: second.quality_scores,
        });
        bases += (first.sequence.len() + second.sequence.len()) as u64;
        if bases >= limit {
            send.send(
                aligner
                    .align_pairs_records(&batch)
                    .map_err(|error| anyhow::anyhow!(error))?,
            )
            .context("polishing encoder stopped")?;
            batch.clear();
            bases = 0;
        }
    }
    if !batch.is_empty() {
        send.send(
            aligner
                .align_pairs_records(&batch)
                .map_err(|error| anyhow::anyhow!(error))?,
        )
        .context("polishing encoder stopped")?;
    }
    Ok(())
}

fn collect_alignments(
    batches: impl IntoIterator<Item = Vec<bwa::mem_api::MemAlignedRead>>,
    header: sam::Header,
    clip: &ClipFilter,
) -> Result<AlignmentBatch> {
    let lengths: Vec<_> = header
        .reference_sequences()
        .values()
        .map(|sequence| usize::from(sequence.length()) as u64)
        .collect();
    let mut result = AlignmentBatch::new(header);
    let mut bases = Vec::new();
    let mut qualities = Vec::new();
    let mut cigar = Vec::new();
    for batch in batches {
        for read in batch {
            for alignment in read.alignments() {
                let flags = sam::alignment::record::Flags::from(alignment.flags);
                let Some(reference) = alignment.reference else {
                    continue;
                };
                if flags.is_secondary()
                    || !retain_typed_alignment(alignment, lengths[reference], clip)
                {
                    continue;
                }
                cigar.clear();
                let mut reference_span = 0;
                for &word in &alignment.cigar {
                    let kind = match word & 0xf {
                        0 => Kind::Match,
                        1 => Kind::Insertion,
                        2 => Kind::Deletion,
                        3 => Kind::SoftClip,
                        4 => Kind::HardClip,
                        _ => anyhow::bail!("unexpected BWA-MEM2 CIGAR operation"),
                    };
                    let len = (word >> 4) as usize;
                    if kind.consumes_reference() {
                        reference_span += len;
                    }
                    cigar.push(Op::new(kind, len));
                }
                read.write_read(alignment, &mut bases, &mut qualities);
                result.push(
                    reference,
                    PileupRead {
                        flags,
                        start: i32::try_from(alignment.start)?,
                        end: i32::try_from(alignment.start + reference_span - 1)?,
                        insert: alignment.template_length,
                        mapq: i64::from(alignment.mapq),
                        same_reference: Some(reference) == alignment.mate_reference,
                        cigar: &cigar,
                        bases: &bases,
                        qualities: &qualities,
                    },
                )?;
            }
        }
    }
    Ok(result)
}

fn retain_typed_alignment(
    alignment: &bwa::mem_api::MemAlignment,
    reference_length: u64,
    clip: &ClipFilter,
) -> bool {
    let mut operations = alignment.cigar.as_slice();
    let take_clip = |operations: &mut &[u32], code, end| {
        let word = if end {
            operations.last()
        } else {
            operations.first()
        };
        match word {
            Some(&word) if word & 0xf == code => {
                *operations = if end {
                    &operations[..operations.len() - 1]
                } else {
                    &operations[1..]
                };
                u64::from(word >> 4)
            }
            _ => 0,
        }
    };
    let left = take_clip(&mut operations, 4, false) + take_clip(&mut operations, 3, false);
    let right = take_clip(&mut operations, 4, true) + take_clip(&mut operations, 3, true);
    clip.keep_clip_lengths(
        reference_length,
        alignment.start as u64,
        alignment.sequence_len().max(1),
        left,
        right,
    )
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
