use crate::{
    process::Tools,
    samclip::{ClipFilter, require_reference_name},
};
use anyhow::{Context, Result, ensure};
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, bgzf, fasta, sam};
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
    let config = pilon::pilon::Config::new(
        pilon::pilon::Options {
            minmq: 60,
            minqual: 3,
            mindepth: 0.25,
            fix: vec!["bases".into()],
            changes: true,
            ..Default::default()
        },
        Vec::new(),
    )?;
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
        let cigar = record.cigar();
        if ClipFilter::clipped(cigar.as_ref()) {
            let name = require_reference_name(record.reference_sequence_name().map(AsRef::as_ref))?;
            let start = record.alignment_start().transpose()?.map_or(0, usize::from) as u64;
            // Perl's length("*") is one for an absent SAM SEQ.
            if !clip.keep_clipped(cigar.as_ref(), name, start, record.sequence().len().max(1))? {
                continue;
            }
        }
        writer.write_alignment_record(&header, &record)?;
    }
    writer.try_finish()?;
    writer.into_inner().into_inner().flush()?;
    Ok(())
}
