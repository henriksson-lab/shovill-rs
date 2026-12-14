//! Alignment clipping follows samclip 0.4.0, including its read-length end test.
use anyhow::{Context, Result, bail};
use noodles::fasta::fai;
use regex::bytes::Regex;
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::sync::LazyLock;

#[derive(Default)]
pub struct ClipStats {
    pub records: u64,
    pub headers: u64,
    pub removed: u64,
    pub allowed_clipped: u64,
}

pub struct ClipOutput {
    pub invert: bool,
    pub progress: u64,
    pub debug: bool,
}

pub struct ClipFilter {
    lengths: HashMap<Vec<u8>, u64>,
    max_clip: u64,
}

impl ClipFilter {
    pub fn new(index: &fai::Index, max_clip: u64) -> Self {
        Self {
            lengths: index
                .as_ref()
                .iter()
                .map(|r| (r.name().to_vec(), r.length()))
                .collect(),
            max_clip,
        }
    }

    pub fn clipped(cigar: &[u8]) -> bool {
        cigar
            .windows(2)
            .any(|p| p[0].is_ascii_digit() && matches!(p[1], b'S' | b'H'))
    }

    pub fn keep_clipped(
        &self,
        cigar: &[u8],
        name: &[u8],
        start: u64,
        read_len: usize,
    ) -> Result<bool> {
        static ENDS: LazyLock<Regex> = LazyLock::new(|| {
            Regex::new(r"^(?:([0-9]+)H)?(?:([0-9]+)S)?.*?(?:([0-9]+)S)?(?:([0-9]+)H)?$").unwrap()
        });
        let length = *self.lengths.get(name).with_context(|| {
            format!(
                "reference {} is missing from the FASTA index",
                String::from_utf8_lossy(name)
            )
        })?;
        let parts = ENDS.captures(cigar).context("invalid clipped CIGAR")?;
        let clip = |i| -> Result<u64> {
            parts
                .get(i)
                .map_or(Ok(0), |m| Ok(std::str::from_utf8(m.as_bytes())?.parse()?))
        };
        let left = clip(1)?.saturating_add(clip(2)?);
        let right = clip(3)?.saturating_add(clip(4)?);
        Ok(self.keep_clip_lengths(length, start, read_len, left, right))
    }

    pub fn keep_clip_lengths(
        &self,
        reference_length: u64,
        start: u64,
        read_len: usize,
        left: u64,
        right: u64,
    ) -> bool {
        let end = start.saturating_add(read_len as u64).saturating_sub(1);
        (left <= self.max_clip || start <= 1_u64.saturating_add(left))
            && (right <= self.max_clip || end >= reference_length.saturating_sub(right))
    }

    pub fn filter_sam(
        &self,
        mut input: impl BufRead,
        mut output: impl Write,
        options: &ClipOutput,
        stats: &mut ClipStats,
    ) -> Result<()> {
        let mut line = Vec::new();
        while input.read_until(b'\n', &mut line)? != 0 {
            if line.starts_with(b"@") {
                stats.headers += 1;
                output.write_all(&line)?;
            } else {
                stats.records += 1;
                if options.progress != 0 && stats.records.is_multiple_of(options.progress) {
                    eprintln!("[samclip] Processed {} records", stats.records);
                }
                let mut fields = line.split(|&b| b == b'\t').skip(2);
                let name = fields.next().context("missing SAM reference name")?;
                let start = fields.next().context("missing SAM position")?;
                let cigar = fields.nth(1).context("missing SAM CIGAR")?;
                let clipped = Self::clipped(cigar);
                if clipped {
                    let seq = fields.nth(3).context("missing SAM sequence")?;
                    let start = std::str::from_utf8(start)?.parse()?;
                    let keep = self.keep_clipped(cigar, name, start, seq.len())?;
                    if options.debug {
                        eprintln!(
                            "[samclip] {} {}:{start} {}",
                            if keep { "GOOD" } else { "BAD" },
                            String::from_utf8_lossy(name),
                            String::from_utf8_lossy(cigar)
                        );
                    }
                    if keep {
                        // samclip 0.4.0 also emits accepted clipped records with --invert.
                        stats.allowed_clipped += 1;
                        output.write_all(&line)?;
                    } else {
                        stats.removed += 1;
                    }
                } else if !options.invert {
                    output.write_all(&line)?;
                }
            }
            line.clear();
        }
        output.flush()?;
        Ok(())
    }
}

pub fn require_reference_name(name: Option<&[u8]>) -> Result<&[u8]> {
    match name {
        Some(name) => Ok(name),
        None => bail!("clipped SAM record has no reference name"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checks_combined_clips_and_samclip_end_exceptions() -> Result<()> {
        let index = fai::io::Reader::new(&b"chr1\t1000\t6\t60\t61\n"[..]).read_index()?;
        let clip = ClipFilter::new(&index, 5);
        assert!(clip.keep_clipped(b"3H2S10M", b"chr1", 50, 12)?);
        assert!(!clip.keep_clipped(b"3H3S10M", b"chr1", 50, 13)?);
        assert!(clip.keep_clipped(b"3H3S10M", b"chr1", 7, 13)?);
        assert!(!clip.keep_clipped(b"10M4S2H", b"chr1", 980, 14)?);
        assert!(clip.keep_clipped(b"10M4S2H", b"chr1", 980, 15)?);
        Ok(())
    }
}
