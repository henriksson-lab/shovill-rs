#!/usr/bin/env python3
"""Check the bundled SKESA fixture against hashes from upstream Shovill."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

from compare_shovill_fixture import contigs, fastq, graph, uncombined


BASELINE = Path(__file__).with_name("skesa_fixture_upstream.json")


def fingerprint(records):
    digest = sha256()
    for record in records:
        digest.update(len(record).to_bytes(8, "big"))
        digest.update(record)
    return {"records": len(records), "sha256": digest.hexdigest()}


def snapshot(output, work, draft):
    genome_size = re.search(
        r"\[shovill\] (?:Using genome size|Genome size) (\d+) bp\b",
        (output / "shovill.log").read_text(),
    )
    if genome_size is None:
        raise ValueError(f"No estimated genome size in {output / 'shovill.log'}")
    stages = {"genome_size_bp": int(genome_size[1])}

    for suffix in ("sub.fq.gz", "fq.gz", "cor.fq.gz"):
        for mate in (1, 2):
            name = f"R{mate}.{suffix}"
            stages[name] = fingerprint([b"".join(read) for read in fastq(work / name)])
    stitched = fastq(work / "flash.extendedFrags.fastq.gz")
    stages["FLASH stitched reads"] = fingerprint([b"".join(read) for read in sorted(stitched)])
    pairs = uncombined(work)
    stages["FLASH unstitched pairs"] = fingerprint(
        [b"".join(first + second) for first, second in sorted(pairs)]
    )
    stages["SKESA draft contigs"] = fingerprint(sorted(contigs(draft)))
    stages["SKESA GFA rows"] = fingerprint(sorted(graph(output / "skesa.gfa")))
    stages["Polished contigs"] = fingerprint(sorted(contigs(output / "contigs.fa")))
    stages["Pilon corrections"] = fingerprint(sorted(graph(output / "shovill.corrections")))
    return stages


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--print-upstream", action="store_true", help="Print hashes for upstream output")
    args = parser.parse_args()
    output = args.output
    if args.print_upstream:
        print(json.dumps(snapshot(output, output, output / "skesa.fasta.uncorrected"), indent=2))
        return 0

    workdirs = list(output.glob("shovill-work-*"))
    if len(workdirs) != 1:
        parser.error("expected one shovill-work-* directory from a run with --keepfiles")
    work = workdirs[0]
    actual = snapshot(output, work, work / "skesa.fasta")
    expected = json.loads(BASELINE.read_text())
    matches = True
    for stage in dict.fromkeys((*expected, *actual)):
        wanted, got = expected.get(stage), actual.get(stage)
        if wanted == got:
            print(f"MATCH {stage}: {got if isinstance(got, int) else got['records']}")
        else:
            print(f"DIFF  {stage}: expected {wanted}, got {got}")
            matches = False
    return 0 if matches else 1


if __name__ == "__main__":
    raise SystemExit(main())
