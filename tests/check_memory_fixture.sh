#!/usr/bin/env bash
# Verify file-free assembly against an already verified disk-backed fixture.
set -euo pipefail

binary=$1
disk_fixture=$2
output=$3
trace=$(mktemp)
trap 'rm -f "$trace"' EXIT

strace -f -qq -e trace=%file -o "$trace" "$binary" assemble --assembler skesa \
    --R1 shovill/test/R1.fq.gz --R2 shovill/test/R2.fq.gz \
    --outdir "$output" --depth 25 --trim --cpus 2 --ram 8 \
    --pilon-workers 2 --intermediate-storage memory

for name in contigs.fa skesa.gfa shovill.corrections; do
    cmp "$disk_fixture/$name" "$output/$name"
done

python3 -B - "$trace" "$output" <<'PY'
from pathlib import Path
import re
import sys

trace = Path(sys.argv[1]).read_text().splitlines()
output = Path(sys.argv[2]).resolve()
allowed = {output / name for name in (
    "shovill.log", "contigs.fa", "skesa.gfa", "shovill.corrections",
)}
execs = 0
for line in trace:
    if re.search(r"\bexecve(at)?\(", line):
        execs += 1
        continue
    call = re.search(r'\b(open|openat|openat2|mkdir|mkdirat)\([^"]*"([^"]+)"', line)
    if call:
        name, path = call.groups()
        path = Path(path).resolve()
        if name.startswith("mkdir") and path == output:
            continue
        if name.startswith("open"):
            if not re.search(r"\bO_(WRONLY|RDWR|CREAT|TRUNC|TMPFILE|APPEND)\b", line):
                continue
            if path in allowed:
                continue
        raise SystemExit(f"Unexpected file creation: {line}")
    if re.search(r'\b(creat|mknod|mknodat|unlink|unlinkat|rename|renameat|renameat2|rmdir|link|linkat|symlink|symlinkat)\(', line):
        raise SystemExit(f"Unexpected filesystem mutation: {line}")

if execs != 1:
    raise SystemExit(f"Expected one executable invocation, found {execs}")
print("Memory assembly matched disk-backed output and wrote only final files and the log")
PY
