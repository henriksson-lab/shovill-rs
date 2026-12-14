use crate::fastq::{self, PairedReader};
use anyhow::{Context, Result, anyhow, ensure};
use shovill_rs::read_batch::{PairBatch, ReadView};
use std::{io::BufRead, num::NonZeroUsize, path::Path};
use trimmomatic::{
    Options,
    adapter::{AdapterClip, AdapterClipConfig},
    fastq::{Output, Record},
    pipeline::{self, PairStatus, Trimmer},
    trim::Trim,
};

pub const ADAPTERS: &str = include_str!("../shovill/db/trimmomatic.fa");
const BATCH_SIZE: usize = 1024;

fn steps() -> Result<Vec<Trim>> {
    let clip = AdapterClip::from_fasta(ADAPTERS, AdapterClipConfig::new(1, 30, 11))
        .map_err(|error| anyhow!("{error}"))?;
    Ok(vec![
        Trim::Adapter(clip),
        Trim::Leading(3),
        Trim::Trailing(3),
        Trim::MinLength(30),
        Trim::ToPhred(33),
    ])
}

pub fn files(input: [&Path; 2], output: [&Path; 2], cpus: usize) -> Result<()> {
    pipeline::run_paired_only(Options {
        paired: true,
        threads: cpus,
        phred: Some(33),
        quiet: true,
        validate_pairs: false,
        log: None,
        summary: None,
        input: input.into_iter().map(Path::to_owned).collect(),
        output: output.into_iter().map(Path::to_owned).collect(),
        steps: steps()?,
    })
    .map_err(|error| anyhow!("{error}"))
    .context("Trimmomatic read trimming")
}

pub fn sample_and_trim(
    input: [&Path; 2],
    output: [&Path; 2],
    fraction: f64,
    cpus: usize,
) -> Result<u64> {
    let mut reads = PairedReader::from_readers(fastq::reader(input[0])?, fastq::reader(input[1])?);
    let mut output = [Output::open(output[0])?, Output::open(output[1])?];
    let trimmer = Trimmer::new(steps()?);
    let pool = (cpus > 1)
        .then(|| rayon::ThreadPoolBuilder::new().num_threads(cpus).build())
        .transpose()
        .context("starting Trimmomatic workers")?;
    let mut batch = Vec::<[Record; 2]>::with_capacity(BATCH_SIZE);
    let mut outcomes = Vec::with_capacity(BATCH_SIZE);
    let mut buffered = 0;
    let mut headers = [String::new(), String::new()];
    let mut process = |batch: &mut [[Record; 2]]| -> Result<()> {
        let result = if let Some(pool) = &pool {
            trimmer.trim_pairs_with_pool(batch, &mut outcomes, pool)
        } else {
            trimmer.trim_pairs(batch, &mut outcomes)
        };
        result
            .map_err(|error| anyhow!("{error}"))
            .context("Trimmomatic read trimming")?;
        for (pair, status) in batch.iter().zip(&outcomes) {
            if *status == PairStatus::Both {
                output[0].record(&pair[0])?;
                output[1].record(&pair[1])?;
            }
        }
        Ok(())
    };
    let count = reads.sample(fraction, |pair| {
        fill_pair(
            &mut batch,
            buffered,
            pair.each_ref().map(ReadView::from),
            &mut headers,
        )?;
        buffered += 1;
        if buffered == BATCH_SIZE {
            process(&mut batch)?;
            buffered = 0;
        }
        Ok(())
    })?;
    ensure!(count > 0, "depth reduction discarded all read pairs");
    if buffered > 0 {
        process(&mut batch[..buffered])?;
    }
    for writer in output {
        writer.finish()?;
    }
    Ok(count)
}

pub fn memory(
    source: &mut PairedReader<impl BufRead, impl BufRead>,
    fraction: Option<f64>,
    pool: &rayon::ThreadPool,
) -> Result<(PairBatch, u64)> {
    let trimmer = Trimmer::new(steps()?);
    let mut batch = Vec::with_capacity(BATCH_SIZE);
    let mut outcomes = Vec::with_capacity(BATCH_SIZE);
    let mut headers = [String::new(), String::new()];
    let mut quality = [Vec::new(), Vec::new()];
    let mut trimmed = PairBatch::default();
    let count = source.sample_chunks(fraction, NonZeroUsize::new(BATCH_SIZE).unwrap(), |raw| {
        for (i, pair) in raw.iter().enumerate() {
            fill_pair(
                &mut batch,
                i,
                pair.each_ref().map(ReadView::from),
                &mut headers,
            )?;
        }
        trimmer
            .trim_pairs_with_pool(&mut batch[..raw.len()], &mut outcomes, pool)
            .map_err(|error| anyhow!(error))
            .context("Trimmomatic read trimming")?;
        for ((raw, reads), &status) in raw.iter().zip(&batch).zip(&outcomes) {
            if status != PairStatus::Both {
                continue;
            }
            for (bytes, read) in quality.iter_mut().zip(reads) {
                bytes.clear();
                for &value in read.qualities() {
                    bytes.push(u8::try_from(value)?);
                }
            }
            trimmed.push([0, 1].map(|i| ReadView {
                sequence: reads[i].bases(),
                quality_scores: &quality[i],
                ..ReadView::from(&raw[i])
            }))?;
        }
        Ok(())
    })?;
    Ok((trimmed, count))
}

fn fill_pair(
    batch: &mut Vec<[Record; 2]>,
    slot: usize,
    pair: [ReadView<'_>; 2],
    headers: &mut [String; 2],
) -> Result<()> {
    // Match the FASTQ writer's normalization in the saved sampling path.
    for (header, read) in headers.iter_mut().zip(pair) {
        header.clear();
        header.push_str(std::str::from_utf8(read.name)?);
        if !read.description.is_empty() {
            header.push(' ');
            header.push_str(std::str::from_utf8(read.description)?);
        }
    }
    if let Some(records) = batch.get_mut(slot) {
        for ((record, read), header) in records.iter_mut().zip(pair).zip(headers) {
            record.reset_fastq(header, read.sequence, "", read.quality_scores, 33)?;
        }
    } else {
        let make = |i: usize| {
            Record::from_fastq(
                headers[i].clone(),
                pair[i].sequence.to_vec(),
                String::new(),
                pair[i].quality_scores,
                33,
            )
        };
        batch.push([make(0)?, make(1)?]);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{fs, io::Write as _};

    #[test]
    fn fused_sampling_and_trimming_match_file_backed_reads() -> Result<()> {
        let scratch = tempfile::tempdir()?;
        let path = |name| scratch.path().join(name);
        let input = [path("left.fq"), path("right.fq")];
        for (mate, path) in input.iter().enumerate() {
            let mut writer = std::io::BufWriter::new(fs::File::create(path)?);
            let bases = "ACGT".repeat(12);
            for index in 0..1800 {
                let quality = if mate == 1 && index % 17 == 0 {
                    '!'
                } else {
                    'I'
                };
                writeln!(
                    writer,
                    "@read{index}/{}\tfixture comment\n{bases}\n+ignored by sampling\n{}",
                    mate + 1,
                    quality.to_string().repeat(bases.len()),
                )?;
            }
            writer.flush()?;
        }

        let [left, right] = input.each_ref().map(|path| path.as_path());
        let sampled = [path("left.sampled.gz"), path("right.sampled.gz")];
        let saved = [path("left.saved.fq"), path("right.saved.fq")];
        let fused = [path("left.fused.fq"), path("right.fused.fq")];
        let count =
            fastq::sample_pair([left, right], sampled.each_ref().map(|p| p.as_path()), 0.9)?;
        assert!(count > BATCH_SIZE as u64);
        files(
            sampled.each_ref().map(|p| p.as_path()),
            saved.each_ref().map(|p| p.as_path()),
            2,
        )?;
        assert_eq!(
            sample_and_trim([left, right], fused.each_ref().map(|p| p.as_path()), 0.9, 2)?,
            count,
        );
        assert!(!fs::read(&saved[0])?.is_empty());
        for (saved, fused) in saved.iter().zip(&fused) {
            assert_eq!(fs::read(saved)?, fs::read(fused)?);
        }
        let mut source = PairedReader::from_readers(fastq::reader(left)?, fastq::reader(right)?);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
        let (trimmed, memory_count) = memory(&mut source, Some(0.9), &pool)?;
        assert_eq!(memory_count, count);
        let saved =
            PairedReader::from_readers(fastq::reader(&saved[0])?, fastq::reader(&saved[1])?)
                .read_all()?;
        assert_eq!(trimmed.len(), saved.len());
        for (pair, expected) in trimmed.iter().zip(saved) {
            for (read, expected) in pair.into_iter().zip(&expected) {
                assert_eq!(read.name, expected.name());
                assert_eq!(read.description, expected.description());
                assert_eq!(read.sequence, expected.sequence());
                assert_eq!(read.quality_scores, expected.quality_scores());
            }
        }
        Ok(())
    }
}
