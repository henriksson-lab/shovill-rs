# shovill-rs

A Rust implementation of the paired-end assembly workflow from
[Shovill 1.4.3](https://github.com/tseemann/shovill/tree/9f0e6c72227309f2c95bc7ce22f804b587e84a0e)
(`9f0e6c7`). It supports SKESA with its GFA connector and SPAdes, with depth
estimation, read sampling, trimming, read correction, stitching, and Pilon
polishing.

* 2026-12-13 — Switched to the standalone FLASH, Lighter, and Pilon ports.

## About this translation

This experimental, LLM-assisted port aims to reproduce the upstream assembly
workflow with Rust tools. The standalone programs expose each step for separate
testing and reuse. Please report discrepancies with the assembler and tool
versions, the command line, and a small fixture.
[Henriksson Lab’s Rust translation notes](https://github.com/henriksson-lab/rustification)

## Verification snapshot

On the 50,000-pair Shovill fixture, both workflows estimated 165,326 bp and
selected the same 13,737 pairs at the requested 25× depth. Trimming and read
correction matched byte-for-byte after decompression. FLASH produced one
identical stitched read and the same 13,736 unstitched pairs. Its parallel
output order differed.

After restoring the upstream automatic maximum k-mer coverage check in
`skesa-rs`, both SKESA runs selected 63 and produced a byte-identical draft
FASTA of 14 contigs and 162,748 bp. The Pilon FASTA and all three corrections
also matched byte-for-byte.

With paired-read graph filtering enabled, Rust and upstream SKESA produced
a byte-identical GFA with 34 segments and 40 links. The graph comparison
also passed on a full workflow rerun with the previously measured genome
size supplied directly.

For the upstream SKESA comparison, a scratch copy of Shovill 1.4.3 skipped
installation checks for unused assemblers. The assembly and polishing
commands ran as supplied by upstream.

On the same fixture, swapping only the assembler between upstream SPAdes
4.3.0 and Rust SPAdes 4.4.0-dev produced byte-identical draft and polished
FASTA files and nine identical Pilon corrections. Both runs produced 25
polished contigs totaling 170,178 bp. All 48 segments, 62 links, and 25 paths
in the GFA matched. The header recorded each assembler's version.

## Benchmark

The SKESA benchmark used isolate `A_E01_S49` with 1,491,728 input read pairs.
Both workflows used 8 threads, 16 GB of RAM, 150× target depth, trimming,
a 200 bp minimum contig length, and minimum coverage of 2. They estimated
the genome at 1,973,268 bp and sampled 1,049,382 read pairs.

### Full SKESA workflow

Shovill 1.4.3 and `shovill-rs` ran sequentially on a shared Xeon Gold 6138
host with RAM-backed storage for inputs, intermediate files, and outputs.
The Rust run used `shovill-rs` at `90ac3d8` and `skesa-rs` at `f6c932f`.
Stage times measure intervals between workflow log markers, with Pilon timed
directly. The alignment row includes clipping, coordinate sorting, and BAM
indexing. Upstream pipelines the first three operations. Rust sorts the BAM
after alignment and clipping. Each column is one observed run under shared-host
contention.

| Step | Upstream wall time (s) | Rust wall time (s) |
| --- | ---: | ---: |
| Startup and dependency checks | 3.8 | 0.1 |
| Read statistics | 8.3 | 5.3 |
| Genome-size estimation (KMC) | 10.7 | 4.7 |
| Read subsampling | 14.0 | 13.8 |
| Read trimming (Trimmomatic) | 84.9 | 37.8 |
| Read error correction (Lighter) | 92.1 | 23.2 |
| Paired-read stitching (FLASH) | 75.8 | 21.8 |
| SKESA draft assembly | 165.1 | 84.5 |
| GFA graph construction | 108.7 | 41.4 |
| Polishing reference indexing | 1.5 | 0.9 |
| Align, clip, sort, and index BAM | 31.0 | 57.8 |
| Pilon polishing | 18.5 | 8.6 |
| Finalize and write outputs | 0.2 | <0.1 |
| **Total wall time** | **614.6** | **300.0** |

Total user and system CPU time was 1,517 s upstream and 974 s in Rust.
Sampled, trimmed, and corrected reads matched after decompression. FLASH
produced the same merged reads and unmerged pairs in a different order.
Both runs produced 25 polished contigs with zero Pilon corrections. Upstream
assembled 1,976,350 bp and Rust assembled 1,976,058 bp. Twenty-three contig
sequences matched up to order and strand.

### GFA connector on identical inputs

Two runs per build used the same saved FLASH reads and draft assembly. The
optimized Rust connector at `f6c932f` averaged 273.8 user CPU seconds, down
from 388.0 in the previous Rust build and 355.3 in upstream C++ 1.1.1.
All six GFA files matched byte for byte. The Rust builds used 16 codegen
units and disabled cross-crate LTO.

## Build and run

```sh
cargo build --release --locked
```

This builds the `shovill-rs` executable. It calls Rust tools from the separate
packages below. Put their executables on `PATH` or in a directory passed as
`--tools-dir`.

| Executable | Role | Build from its checkout |
| --- | --- | --- |
| `kmc` | Genome-size estimation | `cargo build --release --bin kmc` |
| `trimmomatic-rs` | Adapter and quality trimming | `cargo build --release` |
| [`lighter`](https://github.com/henriksson-lab/lighter-rs) | Read error correction | `cargo build --release --locked --bin lighter` |
| [`flash`](https://github.com/henriksson-lab/flash-rs) | Paired-read stitching | `cargo build --release --locked --bin flash` |
| [`pilon`](https://github.com/henriksson-lab/pilon-rs) | Assembly polishing | `cargo build --release --locked --bin pilon` |
| `skesa-rs` | SKESA assembly and `gfa-connector` | `cargo build --release --features cli --bin skesa-rs` |
| `spades` | SPAdes assembly | `cargo build --release --manifest-path rust/Cargo.toml -p spades-cli` |
| `bwa-mem2-rs` | Read alignment for polishing | `cargo build --release --bin bwa-mem2-rs` |
| `samtools-rs` | Coordinate sorting and BAM indexing | `cargo build --release` |

Check the executable paths with `shovill-rs --check --assembler skesa`.

## Assemble

```sh
shovill-rs assemble --assembler skesa --R1 reads_1.fq.gz --R2 reads_2.fq.gz \
  --outdir assembly --depth 150 --cpus 8 --ram 16
```

The default backend is SKESA. Use `--assembler spades` to select SPAdes.
Add `--trim` to trim adapters or `--gsize` to supply a genome-size estimate.
Input may be plain or gzip-compressed FASTQ. A depth of zero disables
subsampling. The sampler uses one decision per pair and the same default seed
and sequence as SeqKit. Read statistics and assembly summaries run in Rust.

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
SAM records to BAM, and runs coordinate sorting, BAI indexing, and Pilon.
The output includes `pilon.fasta`, `pilon.changes`, and the indexed
`shovill.bam`. [Upstream samclip](https://github.com/tseemann/samclip)

The clipping filter can also run on its own.

```sh
shovill-rs samclip --ref draft.fa.fai < alignments.sam > filtered.sam
```

## Verify against upstream

Run the Rust unit tests with `cargo test --locked`. The `shovill/` directory
contains the pinned upstream source, adapters, and fixture.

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

The Linux CI job builds pinned revisions of the KMC, SKESA, BWA-MEM2, FLASH,
Lighter, and Pilon ports. It uses upstream Trimmomatic 0.39 and Ubuntu's
SAMtools while the corresponding Rust ports await published revisions.
`tests/build_skesa_fixture_tools.sh` builds the same tools locally on Linux
into a new directory. It requires Rust, Git, a JDK, and `samtools` on `PATH`.
Pass the resulting `bin` directory as `--tools-dir` to the fixture command above.

```sh
python3 -B tests/check_skesa_fixture.py fixture-skesa
```

The checker uses hashes from the upstream Shovill 1.4.3 run described in the
verification snapshot. It checks genome size, sampled and processed reads,
FLASH output, draft and polished contig sequences, GFA records, and the Pilon
change report. It ignores gzip encoding and FLASH pair order, keeps mates
together, and compares contig sequences up to order and strand. To regenerate
the reference hashes from an upstream run with `--keepfiles`, pass its output
directory with `--print-upstream`.

## License

The upstream Shovill snapshot includes its [license](shovill/LICENSE).
