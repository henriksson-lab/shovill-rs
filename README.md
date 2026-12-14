# shovill-rs

A Rust implementation of the paired-end assembly workflow from
[Shovill 1.4.3](https://github.com/tseemann/shovill/tree/9f0e6c72227309f2c95bc7ce22f804b587e84a0e)
(`9f0e6c7`). It supports SKESA with its GFA connector and SPAdes, with depth
estimation, read sampling, trimming, read correction, stitching, and Pilon
polishing. [Original Shovill Perl source](https://github.com/tseemann/shovill/blob/9f0e6c72227309f2c95bc7ce22f804b587e84a0e/bin/shovill)

* 2026-12-14 — Linked KMC, Trimmomatic, SKESA, and Pilon into the workflow.
* 2026-12-13 — Switched to the standalone FLASH, Lighter, and Pilon ports.

## About this translation

This experimental, LLM-assisted port aims to reproduce the upstream assembly
workflow with Rust tools. The standalone programs expose each step for separate
testing and reuse. Please report discrepancies with the assembler and tool
versions, the command line, and a small fixture.
[Henriksson Lab’s Rust translation notes](https://github.com/henriksson-lab/rustification)

## Benchmark

The SKESA benchmark used isolate `A_E01_S49` with 1,491,728 input read pairs.
All runs used 8 threads, `--ram 16`, 150× target depth, trimming, a 200 bp
minimum contig length, and minimum coverage of 2. They estimated the genome
at 1,973,268 bp and sampled 1,049,382 read pairs.

### Full SKESA workflow

These are single runs on a shared Xeon Gold 6138 host with RAM-backed storage.
The first two columns are the earlier Shovill 1.4.3 and Rust disk-backed runs
(`shovill-rs` at `90ac3d8`, `skesa-rs` at `f6c932f`). The third used
`shovill-rs` at `128ccfa` with `--intermediate-storage memory` and the default
single Pilon worker. Runs took place at different times under shared-host
contention. Stage times are intervals between log markers. Pilon was timed
separately for the earlier runs.

| Step | Shovill 1.4.3 wall time (s) | Rust disk-backed wall time (s) | Rust memory wall time (s) |
| --- | ---: | ---: | ---: |
| Startup and dependency checks | 3.8 | 0.1 | <0.1 |
| Read statistics | 8.3 | 5.3 | 5.1 |
| Genome-size estimation (KMC) | 10.7 | 4.7 | 7.7 |
| Read subsampling | 14.0 | 13.8 | 8.3 |
| Read trimming (Trimmomatic) | 84.9 | 37.8 | 33.9 |
| Read error correction (Lighter) | 92.1 | 23.2 | 19.1 |
| Paired-read stitching (FLASH) | 75.8 | 21.8 | 11.0 |
| SKESA draft assembly | 165.1 | 84.5 | 118.5 |
| GFA graph construction | 108.7 | 41.4 | 67.2 |
| Polishing reference indexing | 1.5 | 0.9 | 1.2 |
| Align, clip, sort, and index BAM | 31.0 | 57.8 | 93.7 |
| Pilon polishing | 18.5 | 8.6 | 13.5 |
| Finalize and write outputs | 0.2 | <0.1 | 1.8 |
| **Total wall time** | **614.6** | **300.0** | **381.0** |

The memory run took 921.3 s of user and system CPU time with a 5.32 GiB peak
RSS. The earlier Rust run took 974.1 CPU seconds with a 3.42 GiB peak RSS.
In the memory run, alignment and clipping took 48.2 s, and BAM sorting and
indexing took 45.5 s.

All three runs produced 25 polished contigs with zero Pilon corrections. The
upstream, Rust disk-backed, and Rust memory runs assembled 1,976,350 bp,
1,976,058 bp, and 1,976,329 bp, respectively. Up to contig order and strand,
the memory run shared 22 contig sequences with upstream and 20 with the
earlier Rust run.

### GFA connector on identical inputs

Two runs per build used the same saved FLASH reads and draft assembly. The
optimized Rust connector at `f6c932f` averaged 273.8 user CPU seconds, down
from 388.0 in the previous Rust build and 355.3 in upstream C++ 1.1.1.
All six GFA files matched byte for byte. The Rust builds used 16 codegen
units and disabled cross-crate LTO.

## Build and run

```sh
cargo build --release --locked --features cli
```

The build links Rust libraries for genome-size estimation, trimming, read
correction, stitching, SKESA assembly, GFA construction, and Pilon polishing.
[KMC](https://github.com/henriksson-lab/kmc-rs),
[Trimmomatic](https://github.com/henriksson-lab/trimmomatic-rs),
[Lighter](https://github.com/henriksson-lab/lighter-rs),
[FLASH](https://github.com/henriksson-lab/flash-rs),
[SKESA](https://github.com/henriksson-lab/skesa-rs), and
[Pilon](https://github.com/henriksson-lab/pilon-rs).

Put the executables for the selected workflow on `PATH` or in a directory
passed as `--tools-dir`.

| Executable | Role | Build from its checkout |
| --- | --- | --- |
| `skesa-rs` | SKESA assembly with custom `--opts` | `cargo build --release --features cli --bin skesa-rs` |
| `spades` | SPAdes assembly | `cargo build --release --manifest-path rust/Cargo.toml -p spades-cli --features cli` |
| `bwa-mem2-rs` | Read alignment for polishing | `cargo build --release --features cli --bin bwa-mem2-rs` |
| `samtools-rs` | Coordinate sorting and BAM indexing | `cargo build --release --features cli` |

Check the executable paths with `shovill-rs --check --assembler skesa`.

## Library APIs

The default build exposes the read APIs. `fastq::PairedReader` accepts buffered
inputs, including in-memory byte slices. Use `read_all` for small inputs,
`read_chunk` to reuse buffers, or `sample` to send decoded read pairs directly
to a caller-provided sink.

`intermediate::PairStore` makes decoded pairs replayable for multi-pass
algorithms. With the optional `spill` feature, `StoragePolicy::Auto`
switches to a temporary file at a caller-supplied byte budget. `Memory` and
`Disk` force either storage mode. The budget covers the store's buffered
payload. The assembly command streams selected pairs to trimming in bounded
batches and uses files for downstream read and alignment handoffs. Its
`--ram` option supplies memory settings to KMC, the assembler, and the sorter.

## Assemble

```sh
shovill-rs assemble --assembler skesa --R1 reads_1.fq.gz --R2 reads_2.fq.gz \
  --outdir assembly --depth 150 --cpus 8 --ram 16
```

The default backend is SKESA. Use `--assembler spades` to select SPAdes.
Add `--trim` to trim adapters or `--gsize` to supply a genome-size estimate.
Input may be plain or gzip-compressed FASTQ. A depth of zero disables
subsampling. The sampler uses one decision per pair and the same default seed
and sequence as SeqKit. In a normal run, selected reads go directly to
trimming or to the prepared FASTQ files. Use `--keepfiles` to save a separate
copy of the sampled reads. Read statistics and assembly summaries run in Rust.

Use `--intermediate-storage memory` to run the default SKESA assembly and
polishing workflow in one process. It reads the input FASTQs and writes the
final FASTA, GFA, correction report, and log. It keeps sampled reads, the draft,
the BWA-MEM2 reference index, and the sorted alignment and index in memory.
Disk storage is the default and supports `--keepfiles`, SPAdes, and custom
SKESA `--opts`. Memory storage can use more RAM than disk storage. `--ram`
configures the individual tools' budgets.

The output directory contains `contigs.fa`, the assembler graph when
available, `shovill.corrections` after polishing, and `shovill.log`. Use
`--keepfiles` to retain the working directory and intermediate files. Use
`--force` to run into an existing output directory.

## Polish

```sh
shovill-rs polish --reference draft.fa --R1 reads_1.fq.gz --R2 reads_2.fq.gz \
  --outdir polish --cpus 8
```

Use `--sam alignments.sam` in place of the paired read arguments to reuse an
existing alignment. The polishing stage builds a FASTA index with
`noodles`, applies the samclip 0.4.0 clipping rules, converts the retained
SAM records to BAM, and runs coordinate sorting, BAM indexing, and Pilon.
The output includes `pilon.fasta`, `pilon.changes`, and the indexed
`shovill.bam`. On either `assemble` or `polish`, use `--pilon-workers` to
process several region pileups in parallel. Each worker may hold a full-region
pileup in memory. [Upstream samclip](https://github.com/tseemann/samclip)

The clipping filter can also run on its own.

```sh
shovill-rs samclip --ref draft.fa.fai < alignments.sam > filtered.sam
```

## Verify against upstream

Run the Rust unit tests with `cargo test --locked --features cli`. The `shovill/` directory
contains the upstream adapters and test fixture. See the
[verification snapshot](VERIFICATION.md) for the SKESA and SPAdes comparisons.

For an end-to-end fixture run, use the same tool setup as the assembly
command.

```sh
shovill-rs assemble --assembler skesa --R1 shovill/test/R1.fq.gz \
  --R2 shovill/test/R2.fq.gz --outdir fixture-skesa \
  --depth 25 --trim --cpus 2 --ram 8 --keepfiles
```

The expected points of comparison are the sampled, trimmed and corrected
paired reads, the stitched read records, the assembler FASTA and graph, and
the polished FASTA and correction list. Compare compressed reads after
decompression. Upstream parallel FLASH may emit the same pairs in a
different order. Contig order can also vary on ties.

Use the comparison script on both output directories.

```sh
python3 tests/compare_shovill_fixture.py upstream-output fixture-skesa
```

### SKESA regression in CI

The Linux CI job builds the pinned BWA-MEM2 executable and uses native
SAMtools for the disk-backed fixture. It also compares the memory workflow's
final files byte for byte and checks with `strace` that the workflow starts
no subprocesses and writes only the final outputs and log. The linked SKESA backend reuses the
same packed reads for assembly and graph construction. On Linux, run
`bash tests/build_skesa_fixture_tools.sh /path/to/new-directory` to prepare
the same executable set locally, then pass its `bin` directory as `--tools-dir`.

```sh
python3 -B tests/check_skesa_fixture.py fixture-skesa
```

The checker uses hashes from the upstream Shovill 1.4.3 run described in the
[verification snapshot](VERIFICATION.md). It checks genome size, sampled and
processed reads, FLASH output, draft and polished contig sequences, GFA
records, and the Pilon change report. It ignores gzip encoding and FLASH pair
order, keeps mates together, and compares contig sequences up to order and
strand. To regenerate the reference hashes from an upstream run with `--keepfiles`, pass its output
directory with `--print-upstream`.

# Citing

Please cite the original Shovill preprint when using this workflow.

> Seemann T. Shovill: Robust Microbial Short-Read Genome Assembly.
> [Preprints.org preprint 202607.1422 (2026)](https://www.preprints.org/manuscript/202607.1422).

```bibtex
@misc{Seemann2026shovill,
  title = {{Shovill}: Robust Microbial Short-Read Genome Assembly},
  author = {Seemann, Torsten},
  year = {2026},
  howpublished = {Preprints.org preprint 202607.1422},
  url = {https://www.preprints.org/manuscript/202607.1422}
}
```

When using the Rust port, also cite the repository URL and the exact release
version or Git commit you ran. [shovill-rs repository](https://github.com/henriksson-lab/shovill-rs)

You can also cite the preprint describing the translation approach. If space
is limited, prioritize the original Shovill citation.

> Henriksson J. Static analysis-guided agentic AI translation enables Rust as
> a full stack bioinformatics language. [arXiv:2608.13029 (2026)](https://doi.org/10.48550/arXiv.2608.13029).

## License

The upstream Shovill adapter and test data include their [license](shovill/LICENSE).
