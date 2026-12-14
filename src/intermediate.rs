//! Replayable paired-read storage for stages that make multiple passes.
//! It stores raw FASTQ fields with length prefixes, with no compression or
//! text parsing between stages.

use crate::fastq::{ReadPair, fill_chunk};
use std::io::{self, Cursor, Read, Write};
use std::num::NonZeroUsize;
#[cfg(feature = "spill")]
use std::{
    io::{BufReader, BufWriter},
    path::PathBuf,
};

/// Policy for buffered intermediates. The automatic limit applies to this
/// store's in-memory payload, independently of algorithm working memory.
#[cfg(feature = "spill")]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum StoragePolicy {
    Memory,
    Disk,
    Auto { memory_bytes: usize },
}

pub struct PairStore {
    data: Data,
    pairs: u64,
    failed: bool,
    #[cfg(feature = "spill")]
    automatic: Option<(usize, PathBuf)>,
}

enum Data {
    Memory(Vec<u8>),
    #[cfg(feature = "spill")]
    Disk(BufWriter<tempfile::NamedTempFile>),
}

impl PairStore {
    pub fn in_memory() -> Self {
        Self {
            data: Data::Memory(Vec::new()),
            pairs: 0,
            failed: false,
            #[cfg(feature = "spill")]
            automatic: None,
        }
    }

    #[cfg(feature = "spill")]
    pub fn with_policy(policy: StoragePolicy, directory: impl Into<PathBuf>) -> io::Result<Self> {
        let mut store = Self::in_memory();
        match policy {
            StoragePolicy::Memory => {}
            StoragePolicy::Disk => {
                let file = tempfile::NamedTempFile::new_in(directory.into())?;
                store.data = Data::Disk(BufWriter::new(file));
            }
            StoragePolicy::Auto { memory_bytes } => {
                store.automatic = Some((memory_bytes, directory.into()));
            }
        }
        Ok(store)
    }

    #[cfg(feature = "spill")]
    pub fn spilled(&self) -> bool {
        matches!(self.data, Data::Disk(_))
    }

    pub fn len(&self) -> u64 {
        self.pairs
    }

    pub fn is_empty(&self) -> bool {
        self.pairs == 0
    }

    /// Append borrowed records without cloning their buffers.
    pub fn push(&mut self, pair: &ReadPair) -> io::Result<()> {
        self.check()?;
        let fields = pair.each_ref().map(|read| {
            [
                read.name().as_ref(),
                read.description().as_ref(),
                read.sequence(),
                read.quality_scores(),
            ]
        });
        let mut lengths = [[0u32; 4]; 2];
        for (lengths, fields) in lengths.iter_mut().zip(fields) {
            for (length, field) in lengths.iter_mut().zip(fields) {
                *length = u32::try_from(field.len()).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "read field exceeds 4 GiB")
                })?;
            }
        }
        #[cfg(feature = "spill")]
        if let (Data::Memory(data), Some((limit, directory))) = (&mut self.data, &self.automatic) {
            let record_size = fields
                .iter()
                .flatten()
                .map(|field| field.len() + 4)
                .fold(0usize, usize::saturating_add);
            let needed = data.len().saturating_add(record_size);
            let reserve = needed.max(data.capacity().saturating_mul(2).min(*limit));
            if needed > *limit
                || (needed > data.capacity()
                    && data.try_reserve_exact(reserve - data.len()).is_err())
            {
                let mut file = BufWriter::new(tempfile::NamedTempFile::new_in(directory)?);
                file.write_all(data)?;
                self.data = Data::Disk(file);
            }
        }
        let output: &mut dyn Write = match &mut self.data {
            Data::Memory(data) => data,
            #[cfg(feature = "spill")]
            Data::Disk(file) => file,
        };
        let result = fields
            .iter()
            .flatten()
            .zip(lengths.into_iter().flatten())
            .try_for_each(|(field, len)| {
                output.write_all(&len.to_le_bytes())?;
                output.write_all(field)
            });
        self.failed = result.is_err();
        result?;
        self.pairs += 1;
        Ok(())
    }

    /// Start a new pass over the stored pairs.
    pub fn replay(&mut self) -> io::Result<PairReplay<'_>> {
        self.check()?;
        let input = match &mut self.data {
            Data::Memory(data) => ReplayInput::Memory(Cursor::new(data)),
            #[cfg(feature = "spill")]
            Data::Disk(file) => {
                file.flush()?;
                ReplayInput::Disk(BufReader::new(file.get_ref().reopen()?))
            }
        };
        Ok(PairReplay {
            input,
            remaining: self.pairs,
        })
    }

    fn check(&self) -> io::Result<()> {
        if self.failed {
            return Err(io::Error::other("previous intermediate write failed"));
        }
        Ok(())
    }
}

enum ReplayInput<'a> {
    Memory(Cursor<&'a [u8]>),
    #[cfg(feature = "spill")]
    Disk(BufReader<std::fs::File>),
}

pub struct PairReplay<'a> {
    input: ReplayInput<'a>,
    remaining: u64,
}

impl PairReplay<'_> {
    /// Fill a caller-owned buffer with up to `limit` stored pairs.
    pub fn read_chunk(&mut self, pairs: &mut Vec<ReadPair>, limit: NonZeroUsize) -> io::Result<()> {
        fill_chunk(pairs, limit, |pair| self.read_pair(pair))
    }

    /// Decode into caller-owned record buffers, reusing their allocations.
    pub fn read_pair(&mut self, pair: &mut ReadPair) -> io::Result<bool> {
        if self.remaining == 0 {
            return Ok(false);
        }
        let input: &mut dyn Read = match &mut self.input {
            ReplayInput::Memory(data) => data,
            #[cfg(feature = "spill")]
            ReplayInput::Disk(file) => file,
        };
        for read in pair {
            read_field(input, read.name_mut())?;
            read_field(input, read.description_mut())?;
            read_field(input, read.sequence_mut())?;
            read_field(input, read.quality_scores_mut())?;
        }
        self.remaining -= 1;
        Ok(true)
    }
}

fn read_field(input: &mut dyn Read, field: &mut Vec<u8>) -> io::Result<()> {
    let mut length = [0; 4];
    input.read_exact(&mut length)?;
    field.resize(u32::from_le_bytes(length) as usize, 0);
    input.read_exact(field)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastq::PairedReader;

    fn fill(store: &mut PairStore) -> ReadPair {
        let first = &b"@r/1 comment\nTC\n+\n##\n"[..];
        let second = &b"@r/2\nAG\n+\n!!\n"[..];
        let mut reader = PairedReader::new(first, second);
        let mut pair = ReadPair::default();
        assert!(reader.read_pair(&mut pair).unwrap());
        store.push(&pair).unwrap();
        pair
    }

    fn verify_replay(store: &mut PairStore, pair: &ReadPair) {
        for _ in 0..2 {
            let mut replay = store.replay().unwrap();
            let mut output = ReadPair::default();
            assert!(replay.read_pair(&mut output).unwrap());
            assert_eq!(output, *pair);
            assert!(!replay.read_pair(&mut output).unwrap());
        }
    }

    #[test]
    fn memory_keeps_read_fields_and_allows_multiple_passes() {
        let mut store = PairStore::in_memory();
        let pair = fill(&mut store);
        verify_replay(&mut store, &pair);
    }

    #[cfg(feature = "spill")]
    #[test]
    fn forced_modes_and_chunked_replay_keep_all_records() {
        let directory = tempfile::tempdir().unwrap();
        for policy in [StoragePolicy::Memory, StoragePolicy::Disk] {
            let mut store = PairStore::with_policy(policy, directory.path()).unwrap();
            let pair = fill(&mut store);
            store.push(&pair).unwrap();
            assert_eq!(store.spilled(), policy == StoragePolicy::Disk);
            let mut replay = store.replay().unwrap();
            let mut chunk = Vec::new();
            replay
                .read_chunk(&mut chunk, NonZeroUsize::new(3).unwrap())
                .unwrap();
            assert_eq!(chunk, [pair.clone(), pair]);
            replay
                .read_chunk(&mut chunk, NonZeroUsize::new(3).unwrap())
                .unwrap();
            assert!(chunk.is_empty());
        }
    }

    #[cfg(feature = "spill")]
    #[test]
    fn automatic_storage_spills_existing_records_and_cleans_up() {
        let directory = tempfile::tempdir().unwrap();
        let mut store =
            PairStore::with_policy(StoragePolicy::Auto { memory_bytes: 64 }, directory.path())
                .unwrap();
        let pair = fill(&mut store);
        assert!(!store.spilled());
        store.push(&pair).unwrap();
        assert!(store.spilled());
        let mut replay = store.replay().unwrap();
        for _ in 0..2 {
            let mut output = ReadPair::default();
            assert!(replay.read_pair(&mut output).unwrap());
            assert_eq!(output, pair);
        }
        drop(store);
        assert_eq!(directory.path().read_dir().unwrap().count(), 0);
    }
}
