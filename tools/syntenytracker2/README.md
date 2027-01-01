# SyntenyTracker v2 — SYBR patch

Copy of the conda package `jitendralab::syntenytracker2` 2.0.1
(`opt/syntenytracker2/`, https://github.com/pranjalpruthi/getSYNTENY), with one
change, `sybr-orientation-fix.patch`. The pipeline runs this copy
(`modules/synteny_processing.smk`, rule `synteny_assign`), not the
`syntenytracker2` command from the conda environment.

## Why

The input (`st_input`, written by `script_base/st_format_NJ.pl`) gives every
alignment a strand, as the suffix of its marker name (`12+`, `13-`).
SyntenyTracker ignored it and set each block's Sign only from the trend of
the target coordinates (`getOrien`: "Up" → `+`, "Down" → `-`). For blocks
with one or two markers, or no clear trend, `getOrien` returns "Nor"/"None"
and the Sign column of `blocks_info` was left empty — 21–48 % of the blocks
in our fungal and rotifer runs. `script_base/script.sh` then set all of those
to `+`, so inverted blocks were reported as co-linear.

## What the patch changes

`modules/7_final_output.pl`: when the trend gives no orientation, the Sign is
the strand of the block's markers, each marker weighted by its aligned
length (tie: the first marker's strand). Blocks with a trend keep the
original sign; nothing else in the output changes.

Checked on *Rotaria socialis* vs *Adineta vaga* (100 kb): the 404 blocks
with a trend sign are unchanged; the marker strands agree with that sign in
396 of them (98 %), so both follow the same convention. The 236 blocks that
had no sign now get one: 129 `+` and 107 `-` (all 236 used to become `+`).

`script.sh` no longer fills in signs; it warns if a block still has none.
