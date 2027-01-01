#!/usr/bin/env bash
# install.sh (native) - set up SYBR without any container.
#
# What it does:
#   1. checks the platform (Linux x86_64, glibc >= 2.17)
#   2. creates the conda environment from environment.yml (every package
#      pinned to the version validated for this release) in ./env
#   3. links the `sybr` command into ~/.local/bin (or --bin-dir)
#   4. checks every tool the pipeline uses (`sybr test`)
#
# Usage:
#   ./install.sh
#   ./install.sh --prefix /path/to/env      put the conda env elsewhere
#   ./install.sh --bin-dir DIR --skip-test
#   ./install.sh --force                    recreate the conda env
#
# Needs conda, mamba or micromamba (e.g. Miniforge) and network access
# while installing. Nothing needs root, Apptainer/Singularity or Docker.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="$HERE/env"
BIN_DIR="$HOME/.local/bin"
SKIP_TEST=0
FORCE=0

say()  { printf '\033[1;34m==>\033[0m %s\n' "$*"; }
ok()   { printf '\033[1;32m  ✔\033[0m %s\n' "$*"; }
warn() { printf '\033[1;33m  !\033[0m %s\n' "$*" >&2; }
die()  { printf '\033[1;31m  ✗ %s\033[0m\n' "$*" >&2; exit 1; }

usage() { sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'; exit 0; }

while [ $# -gt 0 ]; do
    case "$1" in
        --prefix)    PREFIX="${2:?--prefix needs a directory}"; shift 2 ;;
        --bin-dir)   BIN_DIR="${2:?--bin-dir needs a directory}"; shift 2 ;;
        --skip-test) SKIP_TEST=1; shift ;;
        --force)     FORCE=1; shift ;;
        -h|--help)   usage ;;
        *)           die "unknown option: $1 (see --help)" ;;
    esac
done

# ── 1. platform ─────────────────────────────────────────────────────────────
say "Checking platform"
[ "$(uname -s)" = Linux ] || die "SYBR runs on Linux only (found $(uname -s))"
[ "$(uname -m)" = x86_64 ] || die "this release is for x86_64 (found $(uname -m))"
glibc="$(getconf GNU_LIBC_VERSION 2>/dev/null | awk '{print $2}')"
if [ -n "$glibc" ] && [ "$(printf '%s\n2.17\n' "$glibc" | sort -V | head -1)" != 2.17 ]; then
    die "glibc $glibc found; SYBR needs glibc >= 2.17"
fi
ok "Linux x86_64, glibc ${glibc:-unknown}"

# ── 2. conda environment ────────────────────────────────────────────────────
say "Setting up the conda environment"
CM="$(command -v mamba || command -v micromamba || command -v conda || true)"
[ -n "$CM" ] || die "need conda, mamba or micromamba on PATH (e.g. install Miniforge:
       https://github.com/conda-forge/miniforge)"
ok "using $CM"

if [ -x "$PREFIX/bin/snakemake" ] && [ "$FORCE" -eq 0 ]; then
    ok "environment already present: $PREFIX (use --force to recreate)"
else
    [ "$FORCE" -eq 1 ] && rm -rf "$PREFIX"
    say "Creating $PREFIX from environment.yml (downloads ~1.5 GB, takes a while)"
    # Pinned versions are spread over conda-forge, bioconda and jitendralab;
    # strict channel priority could rule some out, so solve flexibly.
    export CONDA_CHANNEL_PRIORITY=flexible
    if [ "$(basename "$CM")" = micromamba ]; then
        "$CM" create -y -p "$PREFIX" -f "$HERE/environment.yml"
    else
        "$CM" env create -p "$PREFIX" -f "$HERE/environment.yml"
    fi
    ok "environment created: $PREFIX"
fi
# the env's libstdc++/libgcc_s for the bundled C++ tools (see native_setup in sybr)
mkdir -p "$PREFIX/lib/sybr-cxx"
ln -sf ../libstdc++.so.6 ../libgcc_s.so.1 "$PREFIX/lib/sybr-cxx/"

# ── 3. command ──────────────────────────────────────────────────────────────
say "Installing the 'sybr' command"
chmod +x "$HERE/sybr" "$HERE/run_sybr.sh" "$HERE/sybr_slurm.sh" 2>/dev/null || true
find "$HERE/pipeline/tools" -type f \( -perm -u+r \) \
    \( -path "*/product/bin/*" -o -path "*/DESCHRAMBLER/code/*" -o -name "*.pl" -o -name "*.sh" \) \
    -exec chmod +x {} + 2>/dev/null || true
mkdir -p "$BIN_DIR"
ln -sf "$HERE/sybr" "$BIN_DIR/sybr"
if [ "$PREFIX" != "$HERE/env" ]; then
    warn "conda env is outside this folder; export SYBR_ENV=$PREFIX in your shell / job scripts"
fi
ok "$BIN_DIR/sybr -> $HERE/sybr"
case ":$PATH:" in
    *":$BIN_DIR:"*) ;;
    *)
        warn "$BIN_DIR is not on your PATH. Add it with:"
        warn "  echo 'export PATH=\"$BIN_DIR:\$PATH\"' >> ~/.bashrc && source ~/.bashrc"
        ;;
esac

# ── 4. check ────────────────────────────────────────────────────────────────
if [ "$SKIP_TEST" -eq 0 ]; then
    say "Checking every tool the pipeline uses"
    SYBR_ENV="$PREFIX" "$HERE/sybr" test || die "some tools failed - see above"
fi

cat <<EOF

SYBR (native) is installed.

  sybr init my_project        # create a project folder
  cd my_project               # add your data to inputs/, edit run_sybr_config.yaml
  sybr run -j 8               # run the pipeline (-n for a dry run)
  sybr help                   # all commands
EOF
