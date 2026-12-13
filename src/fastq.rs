use crate::seqkit_seed::INITIAL;
use anyhow::{Result, ensure};
use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use noodles::fastq;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

pub fn reader(path: &Path) -> Result<fastq::io::Reader<Box<dyn BufRead>>> {
    let mut file = BufReader::new(File::open(path)?);
    let stream: Box<dyn BufRead> = if file.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    };
    Ok(fastq::io::Reader::new(stream))
}

#[derive(Default)]
pub struct ReadStats {
    pub count: u64,
    pub bases: u64,
    pub min: usize,
    pub max: usize,
}

pub fn stats(path: &Path) -> Result<ReadStats> {
    let mut input = reader(path)?;
    let mut record = fastq::Record::default();
    let mut stats = ReadStats {
        min: usize::MAX,
        ..Default::default()
    };
    while input.read_record(&mut record)? != 0 {
        let len = record.sequence().len();
        ensure!(
            len == record.quality_scores().len(),
            "FASTQ sequence/quality length mismatch in {}",
            path.display()
        );
        stats.count += 1;
        stats.bases += len as u64;
        stats.min = stats.min.min(len);
        stats.max = stats.max.max(len);
    }
    ensure!(stats.count > 0, "no reads in {}", path.display());
    Ok(stats)
}

const RNG_LENGTH: usize = INITIAL.len();
const RNG_TAP: usize = 273;

struct SeqKitSampler {
    words: [u64; RNG_LENGTH],
    index: usize,
}

impl SeqKitSampler {
    fn new() -> Self {
        Self {
            words: INITIAL,
            index: 0,
        }
    }

    fn next(&mut self) -> f64 {
        loop {
            let value = self.words[self.index];
            let lagged = self.words[(self.index + RNG_LENGTH - RNG_TAP) % RNG_LENGTH];
            self.words[self.index] = value.wrapping_add(lagged);
            self.index = (self.index + 1) % RNG_LENGTH;
            let fraction = (value & (i64::MAX as u64)) as f64 / (1_u64 << 63) as f64;
            if fraction < 1.0 {
                return fraction;
            }
        }
    }
}

pub fn sample_pair(inputs: [&Path; 2], outputs: [&Path; 2], fraction: f64) -> Result<u64> {
    let mut left = reader(inputs[0])?;
    let mut right = reader(inputs[1])?;
    let writer = |path| -> Result<_> {
        Ok(fastq::io::Writer::new(GzEncoder::new(
            BufWriter::new(File::create(path)?),
            Compression::fast(),
        )))
    };
    let mut out1 = writer(outputs[0])?;
    let mut out2 = writer(outputs[1])?;
    let mut r1 = fastq::Record::default();
    let mut r2 = fastq::Record::default();
    let mut rng = SeqKitSampler::new();
    let mut count = 0;
    loop {
        let has_left = left.read_record(&mut r1)? != 0;
        let has_right = right.read_record(&mut r2)? != 0;
        ensure!(
            has_left == has_right,
            "mate files have different read counts"
        );
        if !has_left {
            break;
        }
        if rng.next() <= fraction {
            out1.write_record(&r1)?;
            out2.write_record(&r2)?;
            count += 1;
        }
    }
    out1.into_inner().finish()?.flush()?;
    out2.into_inner().finish()?.flush()?;
    ensure!(count > 0, "depth reduction discarded all read pairs");
    Ok(count)
}

pub fn gzip_input(input: &Path, output: &Path) -> Result<()> {
    let mut bytes = BufReader::new(File::open(input)?);
    if bytes.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        // Hard links avoid copying existing gzip data while keeping inputs safe.
        if std::fs::hard_link(input, output).is_err() {
            std::fs::copy(input, output)?;
        }
    } else {
        let mut writer = GzEncoder::new(BufWriter::new(File::create(output)?), Compression::fast());
        std::io::copy(&mut bytes, &mut writer)?;
        writer.finish()?.flush()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_seqkit_seed_through_ring_wrap() {
        let known = [
            (0, 0.09147746500107735),
            (1, 0.8049295058741669),
            (606, 0.4019471823327728),
            (607, 0.47300959963389333),
            (1023, 0.024970814974213804),
            (2048, 0.14063511728908779),
        ];
        let mut sampler = SeqKitSampler::new();
        let mut position = 0;
        for (index, expected) in known {
            while position < index {
                sampler.next();
                position += 1;
            }
            assert_eq!(sampler.next(), expected);
            position += 1;
        }
    }
}
