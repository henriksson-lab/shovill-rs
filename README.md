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

Both modes used the same `shovill-rs` build (`c81ec90`) on a shared Xeon
Gold 6138 host with RAM-backed storage. The disk mode wrote its temporary
files to that storage. The run order was disk, memory, memory, disk, with
the default single Pilon worker in all four runs. Each column averages the
two runs for that mode. Stage times come from log markers. CPU time combines
user and system time across threads and subprocesses.

| Step | Disk wall (s) | Memory wall (s) | Disk CPU (s) | Memory CPU (s) |
| --- | ---: | ---: | ---: | ---: |
| Startup and dependency checks | <0.1 | <0.1 | <0.1 | <0.1 |
| Read statistics | 2.4 | 2.5 | 2.4 | 2.5 |
| Genome-size estimation (KMC) | 2.6 | 2.8 | 14.6 | 16.2 |
| Read sampling and trimming | 44.0 | 17.4 | 150.1 | 91.8 |
| Read error correction (Lighter) | 15.1 | 7.9 | 73.5 | 47.7 |
| Paired-read stitching (FLASH) | 12.9 | 3.5 | 59.4 | 14.3 |
| SKESA draft assembly | 52.4 | 50.7 | 177.0 | 174.4 |
| GFA graph construction | 28.0 | 28.0 | 181.7 | 181.4 |
| Polishing reference indexing | 0.7 | 0.6 | 0.7 | 0.6 |
| Align and clip reads | 26.4 | 13.0 | 166.6 | 81.5 |
| Sort and index alignments | 10.5 | 0.3 | 20.1 | 0.3 |
| Pilon and final outputs | 5.7 | 3.3 | 5.7 | 3.3 |
| **Total** | **200.6** | **129.9** | **851.8** | **614.0** |

The disk runs took 197.4 s and 203.7 s. The memory runs took 132.5 s and
127.3 s, averaging 35.2% less wall time and 27.9% less CPU time. Peak RSS
was 3.58–3.64 GiB on disk and 5.05–5.07 GiB in memory.

All four runs produced 25 polished contigs and zero Pilon corrections. Both
memory runs reproduced the previous memory run's FASTA, GFA, and corrections
byte for byte and assembled 1,976,329 bp. The two disk runs differed before
polishing and assembled 1,976,058 bp and 1,976,350 bp. Up to contig order and
strand, they shared 20 and 22 contigs with the memory runs, respectively.

Earlier runs on the same isolate measured 614.6 s for Shovill 1.4.3 and
296.7 s for the previous Rust memory workflow. These runs took place under
different shared-host load.
[Shovill 1.4.3 per-stage results](https://github.com/henriksson-lab/shovill-rs/blob/74e98a2/README.md#benchmark) ·
[Previous Rust memory and disk comparison](https://github.com/henriksson-lab/shovill-rs/blob/fc18d21/README.md#benchmark) ·
[SKESA profile with identical packed reads](VERIFICATION.md#skesa-replay-on-fixed-read-order)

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
