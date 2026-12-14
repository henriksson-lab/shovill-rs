#!/usr/bin/env bash
# Build the pinned tools for the SKESA fixture in a new directory.
set -euo pipefail

root=$(realpath -m "$1")
mkdir "$root"
mkdir "$root/bin"
target="$root/target"

checkout() {
    local repo=$1 revision=$2 source=$3
    git init --quiet "$source"
    git -C "$source" fetch --quiet --depth 1 "https://github.com/$repo.git" "$revision"
    git -C "$source" checkout --quiet --detach FETCH_HEAD
}

build_rust() {
    local bin=$1 repo=$2 revision=$3
    shift 3
    local source="$root/$bin"
    checkout "$repo" "$revision" "$source"
    cargo +stable build --manifest-path "$source/Cargo.toml" --target-dir "$target" \
        --release --bin "$bin" "$@"
    install "$target/release/$bin" "$root/bin/$bin"
}

build_rust kmc henriksson-lab/kmc-rs 4fcb55294ecd7e92e131443183734db11079e5cb --locked
build_rust skesa-rs henriksson-lab/skesa-rs e60d76bb37f74d19804ecd709fb61fd2299c3709 --features cli
build_rust bwa-mem2-rs henriksson-lab/bwa-mem2-pure-rs 748caa9d48579df8d723297f3057ec930040c7d4
build_rust flash henriksson-lab/flash-rs 93297b1a1bfdc901fa09edb8c71143e3e205997e --locked
build_rust lighter henriksson-lab/lighter-rs 05927d48f27acd7a191daefdde98b1ce8b47ca35 --locked
build_rust pilon henriksson-lab/pilon-rs 0bcd555d76b132d50934792c00802526ec624b7f --locked

# The Rust trimming and BAM-sort ports do not yet have published revisions.
trimmomatic="$root/trimmomatic"
checkout usadellab/Trimmomatic e77bb89c70f60cb139393a22e89af47c5c1c69e8 "$trimmomatic"
mkdir "$trimmomatic/classes"
find "$trimmomatic/src" -name '*.java' -print0 | xargs -0 javac \
    -cp "$trimmomatic/lib/jbzip2-0.9.jar" -d "$trimmomatic/classes"
cat > "$root/bin/trimmomatic-rs" <<'WRAPPER'
#!/usr/bin/env bash
source_dir=$(dirname "$0")/../trimmomatic
exec java -cp "$source_dir/classes:$source_dir/lib/jbzip2-0.9.jar" \
    org.usadellab.trimmomatic.Trimmomatic "$@"
WRAPPER
chmod +x "$root/bin/trimmomatic-rs"

# Shovill's sort invocation uses the same arguments as native SAMtools.
ln -s "$(command -v samtools)" "$root/bin/samtools-rs"
"$root/bin/samtools-rs" --version | sed -n '1,2p'
