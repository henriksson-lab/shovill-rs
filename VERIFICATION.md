# Verification snapshot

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

## SKESA replay on fixed read order

SKESA `7474b61` loaded the same saved FLASH fragments and mate files for
`A_E01_S49` in the same order in both runs. The replay used eight workers,
a 16 GiB assembly setting, and the release build with `phase-timing`.
The assembly and connector used the same packed read collection. The
reported stage times exclude loading that collection.

| Measurement | First run | Second run |
| --- | ---: | ---: |
| Draft assembly wall time (s) | 65.8 | 47.6 |
| Read cleaning across assembly iterations (s) | 27.4 | 23.7 |
| Assembly k-mer counting (s) | 8.5 | 4.7 |
| GFA connector wall time (s) | 32.6 | 28.9 |
| Connector adapter clipping (s) | 14.3 | 10.4 |
| Whole replay instructions (billions) | 940.8 | 940.9 |
| Whole replay cache misses (billions) | 3.95 | 4.02 |

Both draft FASTAs and GFAs matched byte for byte. The Linux `perf stat`
hardware counters include read loading and cover the whole process. Cache
miss counts cannot identify which phase generated them. The combination of
nearly identical instruction counts and different wall times shows the
variation present even with the read order held fixed.
