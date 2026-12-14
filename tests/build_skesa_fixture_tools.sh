#!/usr/bin/env bash
# Build the pinned aligner and expose SAMtools under Shovill's tool name.
set -euo pipefail

root=$(realpath -m "$1")
mkdir "$root"
mkdir "$root/bin"
target="$root/target"
source="$root/bwa-mem2-rs"

git init --quiet "$source"
git -C "$source" fetch --quiet --depth 1 \
    https://github.com/henriksson-lab/bwa-mem2-pure-rs.git 748caa9d48579df8d723297f3057ec930040c7d4
git -C "$source" checkout --quiet --detach FETCH_HEAD
cargo +stable build --manifest-path "$source/Cargo.toml" --target-dir "$target" \
    --release --bin bwa-mem2-rs
install "$target/release/bwa-mem2-rs" "$root/bin/bwa-mem2-rs"

# Shovill's sort invocation uses the same arguments as native SAMtools.
ln -s "$(command -v samtools)" "$root/bin/samtools-rs"
"$root/bin/samtools-rs" --version | sed -n '1,2p'
