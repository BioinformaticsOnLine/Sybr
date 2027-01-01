# Satsuma2 — SYBR patch

`tools/product/bin/SatsumaSynteny2` and `tools/product/bin/HomologyByXCorrSlave`
are rebuilt from Satsuma2 source with `sybr-socket-fixes.patch`. All other
binaries in `tools/product/bin` are the unmodified prebuilt Satsuma2 release.

Source: https://github.com/bioinfologics/satsuma2, commit
`37c5f386819614cd3ce96016b423ddc4df1d86ec` (master).

## Why

The master (`SatsumaSynteny2`) and its worker (`HomologyByXCorrSlave`)
exchange fixed-size records over a TCP socket. The original code assumes
that each `read()`/`write()` moves the whole buffer. When a read returns fewer
bytes, every later record is read out of alignment. The garbage records
either crash the master (segmentation fault after
`ERROR: NEW Match received from slave 1 ... looks wrong!`) or kill the worker
so that the master loops forever (`MAIN: nothing changed, skipping cycle`).
With the prebuilt binaries this happened on every run we tried: fungal
genomes and simulated human segments, at 1 to 16 threads, natively and in
the container.

Second problem: the worker is started after the master opens its listening
socket and inherits it, so after a crash the orphaned worker keeps the port
(3491) open and keeps using CPU.

## What the patch changes

- `WorkQueue.h`: `sock_read_full` / `sock_write_full`, which loop until the
  whole buffer is transferred (`MSG_WAITALL`, `MSG_NOSIGNAL`, EINTR retry).
- `WorkQueue.cc`, `HomologyByXCorrSlave.cc`: every socket read/write uses
  them. A short result record is dropped with a message instead of being
  stored as garbage.
- `WorkQueue.cc`: the listening socket is close-on-exec, so workers do not
  inherit it.

The pipeline also starts Satsuma in its own process group and kills that
group when the rule ends (`modules/satsuma_alignment.smk`).

## Rebuild (glibc 2.17 compatible, as shipped)

```bash
mamba create -p ./buildenv -c conda-forge --override-channels \
      "gxx_linux-64=12" "sysroot_linux-64=2.17" cmake make
git clone https://github.com/bioinfologics/satsuma2 && cd satsuma2
git checkout 37c5f386819614cd3ce96016b423ddc4df1d86ec
patch -p1 < .../sybr-socket-fixes.patch
mkdir build && cd build
../../buildenv/bin/cmake .. -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=../../buildenv/bin/x86_64-conda-linux-gnu-gcc \
  -DCMAKE_CXX_COMPILER=../../buildenv/bin/x86_64-conda-linux-gnu-g++ \
  -DCMAKE_CXX_FLAGS="-include memory" \
  -DCMAKE_EXE_LINKER_FLAGS="-static-libstdc++ -static-libgcc"
make SatsumaSynteny2 HomologyByXCorrSlave
```

The resulting binaries need GLIBC ≤ 2.14 and no libstdc++.
