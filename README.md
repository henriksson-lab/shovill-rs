# shovill-rs

A Rust implementation of the paired-end assembly workflow from
[Shovill 1.4.3](https://github.com/tseemann/shovill/tree/9f0e6c72227309f2c95bc7ce22f804b587e84a0e)
(`9f0e6c7`). It supports SKESA with its GFA connector and SPAdes, with depth
estimation, read sampling, trimming, read correction, stitching, and Pilon
polishing. [Original Shovill Perl source](https://github.com/tseemann/shovill/blob/9f0e6c72227309f2c95bc7ce22f804b587e84a0e/bin/shovill)

* 2027-01-02 — Kept the Shovill 1.4.3 baseline. Both storage modes now stage
  each output before replacement and check for hard links to inputs. The CLI
  handles paths named after subcommands and reports help-output failures.
* 2027-01-01 — 0.1.1 uses crates.io releases of BWA-MEM2, FLASH, Lighter, SKESA and Trimmomatic. Updated the paired-read alignment calls and fixture setup.
* 2026-12-14 — Linked KMC, Trimmomatic, SKESA, and Pilon into the workflow.
* 2026-12-13 — Switched to the standalone FLASH, Lighter, and Pilon ports.

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## About this translation

This experimental, LLM-assisted port aims to reproduce the upstream assembly
workflow with Rust tools. The standalone programs expose each step for separate
testing and reuse. Please report discrepancies with the assembler and tool
versions, the command line, and a small fixture.
[Henriksson Lab’s Rust translation notes](https://github.com/henriksson-lab/rustification)

See [upstream findings](UPSTREAM_BUGS.md) and [compatibility notes](DEVIATIONS.md) for the scope of the review.

## Benchmark

The timings below predate the 2027-01-02 CLI and filesystem review.

The SKESA benchmark used isolate `A_E01_S49` with 1,491,728 input read pairs.
All runs used 8 threads, `--ram 16`, 150× target depth, trimming, a 200 bp
minimum contig length, and minimum coverage of 2. They estimated the genome
at 1,973,268 bp and sampled 1,049,382 read pairs.

### Full SKESA workflow

The Rust columns show mean wall seconds over two runs per mode on a shared
Xeon Gold 6138 host with RAM-backed storage. The disk workflow used
BWA-MEM2 0.3.0 and native SAMtools 1.21, as in the CI fixture setup.
Both modes used the same locked dependency versions. The Shovill 1.4.3
column retains the earlier upstream run for context. Shared machine load and
tool versions vary, so these numbers do not isolate the effect of dependency changes.

| Step | Shovill-rs disk (s) | Shovill-rs memory (s) | Shovill 1.4.3 (s) |
| --- | ---: | ---: | ---: |
| Startup and dependency checks | <0.1 | <0.1 | 3.8 |
| Read statistics | 2.5 | 2.1 | 8.3 |
| Genome-size estimation (KMC) | 3.5 | 3.3 | 10.7 |
| Read sampling and trimming (Trimmomatic) | 44.4 | 20.8 | 98.9 |
| Read error correction (Lighter) | 17.1 | 7.4 | 92.1 |
| Paired-read stitching (FLASH) | 11.9 | 3.7 | 75.8 |
| SKESA draft assembly | 23.5 | 21.5 | 165.1 |
| GFA graph construction | 27.0 | 27.4 | 108.7 |
| Polishing reference indexing | 0.6 | 0.5 | 1.5 |
| Align, clip, sort, and index reads | 24.7 | 10.5 | 31.0 |
| Pilon polishing and final outputs | 5.4 | 2.7 | 18.7 |
| **Total wall time** | **160.6** | **99.9** | **614.6** |

The first disk run took 263.3 s including 111.6 s reading cold input.
After warming the inputs, the two memory runs took 99.4 and 100.4 s and
the two disk runs took 166.9 and 154.3 s. Only the warm runs contribute
to the table. Peak RSS was 3.44–3.52 GiB on disk and 5.07–5.08 GiB in memory.

All runs produced 25 polished contigs and zero Pilon corrections. Both
memory runs produced byte-identical FASTA, GFA and correction files,
totaling 1,976,064 assembled bases. They shared 20 of 25 contig sequences
with the saved upstream output, allowing for order and strand. The two
warm disk runs assembled 1,976,329 and 1,976,350 bases with 22 and 25
matching contigs respectively. The smaller bundled regression fixture
matched upstream at every checked stage and gave identical final files
in both modes. See the [fixed-order comparison](VERIFICATION.md#skesa-replay-on-fixed-read-order)
and [previous timings](https://github.com/henriksson-lab/shovill-rs/blob/6f0597d/README.md#benchmark).

### GFA connector on identical inputs

SKESA 0.5.0 averaged 183.9 user CPU seconds over two runs using the saved
FLASH reads and draft assembly. Both graphs matched the saved graph byte
for byte. The first run included cold input reads and took 147.2 s wall
time, compared with 30.9 s on the second run. Earlier measurements on the
same inputs averaged 273.8 user CPU seconds for Rust `f6c932f` and 355.3
for C++ 1.1.1. The Rust builds used 16 codegen units with cross-crate LTO
disabled.

## Build and run

```sh
cargo build --release --locked --features cli
```

The build links Rust libraries for genome-size estimation, trimming, read
correction, stitching, SKESA assembly, GFA construction, and Pilon polishing.
The lockfile uses crates.io releases for BWA-MEM2, Trimmomatic, Lighter,
FLASH and SKESA. [KMC](https://github.com/henriksson-lab/kmc-rs) and
[Pilon](https://github.com/henriksson-lab/pilon-rs) still use pinned Git
revisions.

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
`--force` to run into an existing output directory. Each output file is
written to a temporary file in that directory before replacement. If a
write fails, any earlier files from the same run may already have been
replaced. Symlinks and other non-regular output files are rejected.
On Unix, the log must also have only one hard link.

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

## Compatibility

Upstream parallel FLASH may emit the same pairs in a
different order. Contig order can also vary on ties.

## Verification

[Upstream comparison results and regression tests](VERIFICATION.md)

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
