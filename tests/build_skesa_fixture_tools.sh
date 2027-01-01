#!/usr/bin/env bash
# Build the pinned aligner and expose SAMtools under Shovill's tool name.
set -euo pipefail

root=$(realpath -m "$1")
mkdir "$root"
mkdir "$root/bin"
target="$root/target"
cargo +stable install --locked --root "$root" --target-dir "$target" \
    --version '=0.3.0' --features cli --bin bwa-mem2-rs bwa-mem2-pure-rs

# Shovill's sort invocation uses the same arguments as native SAMtools.
ln -s "$(command -v samtools)" "$root/bin/samtools-rs"
"$root/bin/samtools-rs" --version | sed -n '1,2p'
