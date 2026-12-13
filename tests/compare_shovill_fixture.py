#!/usr/bin/env python3
"""Compare --keepfiles outputs from upstream Shovill and shovill-rs."""

import argparse
from collections import Counter
import gzip
from pathlib import Path
import sys


def fastq(path):
    with gzip.open(path, "rb") as stream:
        return list(zip(stream, stream, stream, stream, strict=True))


def contigs(path):
    translation = bytes.maketrans(b"ACGTRYMKSWBDHVNacgtrymkswbdhvn", b"TGCAYRKMSWVHDBNtgcayrkmswvhdbn")
    for record in path.read_bytes().split(b">")[1:]:
        seq = b"".join(record.splitlines()[1:])
        yield min(seq, seq.translate(translation)[::-1])


def graph(path):
    return path.read_bytes().splitlines()


def compare(name, expected, actual, *, allow_reordering=False):
    if expected == actual:
        print(f"MATCH {name}: {len(actual)} records")
        return True
    left, right = Counter(expected), Counter(actual)
    if allow_reordering and left == right:
        print(f"MATCH {name}: {len(actual)} records with different order")
        return True
    shared = (left & right).total()
    print(f"DIFF  {name}: {shared} shared, {len(expected)} upstream, {len(actual)} Rust")
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("rust", type=Path)
    parser.add_argument("--workdir", type=Path, help="Override the Rust --keepfiles directory")
    args = parser.parse_args()
    upstream, rust = args.upstream, args.rust
    work = args.workdir
    if work is None:
        candidates = sorted(rust.glob("shovill-work-*"))
        if len(candidates) != 1:
            parser.error("expected one Rust shovill-work-* directory; pass --workdir to select it")
        work = candidates[0]

    matches = []
    for mate in (1, 2):
        for suffix in ("sub.fq.gz", "fq.gz", "cor.fq.gz"):
            name = f"R{mate}.{suffix}"
            if not (upstream / name).exists() and not (work / name).exists():
                continue
            matches.append(compare(name, fastq(upstream / name), fastq(work / name)))
    extended = "flash.extendedFrags.fastq.gz"
    if (upstream / extended).exists() or (work / extended).exists():
        matches.append(compare("FLASH stitched reads", fastq(upstream / extended), fastq(work / extended),
                               allow_reordering=True))
        def uncombined(directory):
            first = fastq(directory / "flash.notCombined_1.fastq.gz")
            second = fastq(directory / "flash.notCombined_2.fastq.gz")
            return list(zip(first, second, strict=True))

        matches.append(compare("FLASH unstitched pairs", uncombined(upstream), uncombined(work),
                               allow_reordering=True))

    matches.append(compare("SKESA draft contigs", list(contigs(upstream / "skesa.fasta.uncorrected")),
                           list(contigs(work / "skesa.fasta")), allow_reordering=True))
    for label, file, read in [
        ("GFA rows", "skesa.gfa", graph),
        ("polished contigs", "contigs.fa", lambda path: list(contigs(path))),
        ("Pilon corrections", "shovill.corrections", graph),
    ]:
        matches.append(compare(label, read(upstream / file), read(rust / file), allow_reordering=True))
    return 0 if all(matches) else 1


if __name__ == "__main__":
    sys.exit(main())
