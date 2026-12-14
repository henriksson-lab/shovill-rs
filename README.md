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

Both modes used the same `shovill-rs` build (`c77dc66`) and ran consecutively
on a shared Xeon Gold 6138 host with RAM-backed storage. The disk run used
temporary files on that storage. Both used the default single Pilon worker.
Stage timings come from log markers. CPU time includes user and system time
across threads and subprocesses.

| Step | Disk wall (s) | Memory wall (s) | Disk CPU (s) | Memory CPU (s) |
| --- | ---: | ---: | ---: | ---: |
| Startup and dependency checks | <0.1 | <0.1 | <0.1 | <0.1 |
| Read statistics | 5.0 | 5.3 | 3.8 | 4.5 |
| Genome-size estimation (KMC) | 3.3 | 7.6 | 18.1 | 26.0 |
| Read sampling and trimming | 51.1 | 47.9 | 135.8 | 119.2 |
| Read error correction (Lighter) | 33.7 | 18.8 | 83.8 | 79.1 |
| Paired-read stitching (FLASH) | 14.0 | 11.1 | 58.7 | 22.1 |
| SKESA draft assembly | 99.4 | 124.4 | 225.5 | 243.5 |
| GFA graph construction | 42.1 | 44.5 | 227.0 | 229.8 |
| Polishing reference indexing | 0.7 | 0.7 | 0.7 | 0.7 |
| Align and clip BAM | 29.2 | 22.0 | 183.5 | 127.8 |
| Sort and index BAM | 11.7 | 3.2 | 22.6 | 2.2 |
| Pilon and final outputs | 8.8 | 11.2 | 8.3 | 9.2 |
| **Total** | **299.0** | **296.7** | **967.8** | **863.9** |

Memory mode used 10.7% less CPU and peaked at 5.07 GiB RSS. The disk run
peaked at 3.58 GiB. Both produced byte-identical FASTA, GFA, and correction
reports, with 25 polished contigs totaling 1,976,329 bp and zero Pilon
corrections.

Memory mode gained the most CPU time in alignment, sorting, and stitching.
Both paths use the same Rust read-statistics and SKESA assembly code. The
single run per mode includes variation from shared-host contention. In two
additional KMC runs per mode, the RAM-only counter used 20.5–21.2 CPU seconds
and the disk-backed counter used 18.3–19.3 CPU seconds. Both counted the same
number of distinct k-mers.

Earlier runs on the same isolate measured 614.6 s for Shovill 1.4.3 and
381.0 s for the previous Rust memory workflow.
[Historical per-stage results](https://github.com/henriksson-lab/shovill-rs/blob/74e98a2/README.md#benchmark)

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
to a caller-provided sink. Use `sample_chunks` when the consumer processes
a batch at a time, as Trimmomatic does.

`read_batch::PairBatch` packs decoded pairs into contiguous byte chunks.
Each read view borrows its name, description, sequence, and quality scores
through field offsets. Consumers can iterate across the batch or take
ownership of its chunks separately.

`intermediate::PairStore` makes decoded pairs replayable for multi-pass
algorithms. With the optional `spill` feature, `StoragePolicy::Auto`
switches to a temporary file at a caller-supplied byte budget. `Memory` and
`Disk` force either storage mode. The budget covers the store's buffered
payload.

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
and the BWA-MEM2 reference index in memory. Sampling and trimming reuse the
same input buffers and only the retained trimmed pairs are packed. BWA-MEM2
hands typed batches to the clipping and packing thread. Pilon reads the
bases, qualities, and CIGARs directly by contig and coordinate.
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
