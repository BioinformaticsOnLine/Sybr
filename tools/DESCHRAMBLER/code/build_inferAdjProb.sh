#!/usr/bin/env bash
# build_inferAdjProb.sh - rebuild inferAdjProb so it runs on glibc >= 2.17
# (CentOS 7 and anything newer), e.g. for the native (no-container) SYBR.
#
#   tools/DESCHRAMBLER/code/build_inferAdjProb.sh [workdir]
#
# Needs conda/mamba and network access. Creates a throwaway build env with
# conda-forge's GCC targeting a glibc 2.17 sysroot, downloads the UCSC kent
# library source (userApps.src.tgz), compiles the kent library, and links
# inferAdjProb against it with unused code discarded (so kent's network/SSL
# code is not pulled in) and the four tabix functions stubbed (htsstub.c).
# Writes ./inferAdjProb next to this script.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="${1:-$(mktemp -d)}"
KENT_URL="https://hgdownload.soe.ucsc.edu/admin/exe/userApps.src.tgz"
mkdir -p "$WORK"

CM="$(command -v mamba || command -v micromamba || command -v conda || true)"
[ -n "$CM" ] || { echo "need conda, mamba or micromamba" >&2; exit 1; }

if [ ! -x "$WORK/env/bin/x86_64-conda-linux-gnu-gcc" ]; then
    "$CM" create -y -q -p "$WORK/env" -c conda-forge -c bioconda --override-channels \
        gcc_linux-64 "sysroot_linux-64=2.17" zlib htslib patchelf
fi
[ -x "$WORK/env/bin/patchelf" ] || "$CM" install -y -q -p "$WORK/env" -c conda-forge --override-channels patchelf
CC="$WORK/env/bin/x86_64-conda-linux-gnu-gcc"
AR="$WORK/env/bin/x86_64-conda-linux-gnu-ar"

if [ ! -d "$WORK/userApps/kent/src/lib" ]; then
    curl -fsSL -o "$WORK/userApps.src.tgz" "$KENT_URL"
    tar -xzf "$WORK/userApps.src.tgz" -C "$WORK" \
        --wildcards '*/kent/src/lib/*' '*/kent/src/inc/*' '*/kent/src/hg/inc/versionInfo.h'
fi
KENT="$WORK/userApps/kent/src"
echo "kent source: $(grep -o '"[0-9]*"' "$KENT/hg/inc/versionInfo.h" 2>/dev/null | tr -d '"' | sed 's/^/version /')"

# kent predates C23 (the new GCC default), hence gnu99
FLAGS=(-std=gnu99 -O2 -ffunction-sections -fdata-sections
       -D_FILE_OFFSET_BITS=64 -D_LARGEFILE_SOURCE -D_GNU_SOURCE -DMACHTYPE_x86_64
       -I"$KENT/inc" -I"$WORK/env/include")

mkdir -p "$WORK/obj"
for c in "$KENT"/lib/*.c; do
    # files needing optional extras (png, uuid, bam...) are simply skipped
    "$CC" "${FLAGS[@]}" -c "$c" -o "$WORK/obj/$(basename "${c%.c}").o" 2>/dev/null || true
done
rm -f "$WORK/libjk.a"
"$AR" rcs "$WORK/libjk.a" "$WORK"/obj/*.o

# inferAdjProb.c includes "errabort.h"; current kent spells it errAbort.h
mkdir -p "$WORK/compat"
echo '#include "errAbort.h"' > "$WORK/compat/errabort.h"

# zlib linked statically and the toolchain's build-dir rpath removed, so the
# binary depends only on libc/libm/libpthread from the system.
"$CC" -W -O3 "${FLAGS[@]}" -I"$HERE" -I"$WORK/compat" \
    "$HERE/inferAdjProb.c" "$HERE/htsstub.c" "$WORK/libjk.a" "$WORK/env/lib/libz.a" \
    -Wl,--gc-sections -lm -lpthread -o "$HERE/inferAdjProb.new"
"$WORK/env/bin/patchelf" --remove-rpath "$HERE/inferAdjProb.new"

need="$(objdump -T "$HERE/inferAdjProb.new" | grep -o 'GLIBC_[0-9.]*' | sort -uV | tail -1)"
echo "built $HERE/inferAdjProb.new (requires up to $need)"
mv "$HERE/inferAdjProb.new" "$HERE/inferAdjProb"
echo "installed $HERE/inferAdjProb"
