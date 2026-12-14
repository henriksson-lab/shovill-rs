use anyhow::{Result, ensure};
use noodles::fastq;

const CHUNK_BYTES: usize = 1024 * 1024;

/// Borrowed FASTQ fields without line terminators or the header marker.
#[derive(Clone, Copy)]
pub struct ReadView<'a> {
    pub name: &'a [u8],
    pub description: &'a [u8],
    pub sequence: &'a [u8],
    pub quality_scores: &'a [u8],
}

impl<'a> From<&'a fastq::Record> for ReadView<'a> {
    fn from(read: &'a fastq::Record) -> Self {
        Self {
            name: read.name(),
            description: read.description(),
            sequence: read.sequence(),
            quality_scores: read.quality_scores(),
        }
    }
}

impl<'a> ReadView<'a> {
    fn fields(self) -> [&'a [u8]; 4] {
        [
            self.name,
            self.description,
            self.sequence,
            self.quality_scores,
        ]
    }
}

/// Decoded read pairs packed into chunks. Field offsets keep views valid
/// without allocating independent buffers for each read.
#[derive(Default)]
pub struct PairBatch {
    chunks: Vec<PairChunk>,
    len: usize,
}

impl PairBatch {
    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn push(&mut self, pair: [ReadView<'_>; 2]) -> Result<()> {
        for read in pair {
            ensure!(
                read.sequence.len() == read.quality_scores.len(),
                "FASTQ sequence/quality length mismatch"
            );
        }
        let fields = pair.map(ReadView::fields);
        let size = fields
            .iter()
            .flatten()
            .map(|field| field.len())
            .fold(0usize, usize::saturating_add);
        ensure!(
            u32::try_from(size).is_ok(),
            "FASTQ pair is too large for a read chunk"
        );
        if self.chunks.last().is_none_or(|chunk| {
            chunk.data.len().saturating_add(size) > CHUNK_BYTES || chunk.ends.len() == 4096
        }) {
            self.chunks.push(PairChunk {
                data: Vec::with_capacity(CHUNK_BYTES.max(size)),
                ends: Vec::new(),
            });
        }
        let chunk = self.chunks.last_mut().expect("chunk reserved above");
        let ends = fields.map(|mate| {
            mate.map(|field| {
                chunk.data.extend_from_slice(field);
                chunk.data.len() as u32
            })
        });
        chunk.ends.push(ends);
        self.len += 1;
        Ok(())
    }

    pub fn iter(&self) -> impl Iterator<Item = [ReadView<'_>; 2]> {
        self.chunks.iter().flat_map(PairChunk::iter)
    }

    /// Consume chunks independently so callers can release each chunk when done.
    pub fn into_chunks(self) -> impl Iterator<Item = PairChunk> {
        self.chunks.into_iter()
    }
}

/// An owned chunk of decoded records and the offsets of their fields.
pub struct PairChunk {
    data: Vec<u8>,
    ends: Vec<[[u32; 4]; 2]>,
}

impl PairChunk {
    pub fn iter(&self) -> impl ExactSizeIterator<Item = [ReadView<'_>; 2]> {
        let mut start = 0;
        self.ends.iter().map(move |pair| {
            pair.map(|mate| {
                let [name, description, sequence, quality_scores] = mate.map(|end| {
                    let end = end as usize;
                    let field = &self.data[start..end];
                    start = end;
                    field
                });
                ReadView {
                    name,
                    description,
                    sequence,
                    quality_scores,
                }
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_views_survive_chunk_boundaries() -> Result<()> {
        let mut batch = PairBatch::default();
        let bases = vec![b'A'; CHUNK_BYTES / 3];
        let quality = vec![b'I'; bases.len()];
        let read = ReadView {
            name: b"first",
            description: b"",
            sequence: &bases,
            quality_scores: &quality,
        };
        let empty = ReadView {
            name: b"second",
            description: b"annotation",
            sequence: b"",
            quality_scores: b"",
        };
        for _ in 0..3 {
            batch.push([read, empty])?;
        }
        assert_eq!(batch.len(), 3);
        assert!(batch.chunks.len() > 1);
        for [first, second] in batch.iter() {
            assert_eq!(first.sequence, bases);
            assert_eq!(first.quality_scores, quality);
            assert!(first.description.is_empty());
            assert_eq!(second.name, b"second");
            assert_eq!(second.description, b"annotation");
            assert!(second.sequence.is_empty());
        }
        assert!(
            batch
                .push([
                    ReadView {
                        quality_scores: b"",
                        ..read
                    },
                    empty
                ])
                .is_err()
        );
        assert_eq!(batch.len(), 3);
        Ok(())
    }
}
