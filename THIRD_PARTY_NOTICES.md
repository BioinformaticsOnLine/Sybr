# Third-party software

SYBR's own code is MIT-licensed (see `LICENSE`). The repository and the
`sybr.sif` container also include third-party software, which remains under
its own terms. Please cite these tools as well when you publish results.

## Bundled in `tools/`

| Tool | Used for | License status of the bundled copy |
|---|---|---|
| EBA 3.0 (Evolution Breakpoint Analyzer) | breakpoint classification (`eba_analysis`) | `EBA.pl` header states "distributed under the license of Perl itself" and "Creative Commons Licence" — **to be confirmed with the authors** |
| DESCHRAMBLER | ancestral genome reconstruction (`Ancestor_seq_reconstruction`) | no license file in the bundled copy — **to be confirmed with the authors**. SYBR modifies `code/makeBlocks/{getSegments,partitionGenomes,species,base}.c` (NULL-pointer fixes for species with zero synteny blocks). |
| Satsuma2 (`tools/product/bin`) | whole-genome synteny alignment (`run_satsuma_alignment`) | prebuilt binaries; `SatsumaSynteny2` and `HomologyByXCorrSlave` rebuilt from source with SYBR's socket fixes (`tools/satsuma2_patches/`). No license file in upstream or the bundled copy — **to be confirmed** |
| SyntenyTracker v2 (`tools/syntenytracker2`) | synteny blocks (`synteny_assign`) | copy of conda package `jitendralab::syntenytracker2` 2.0.1 (license field: "Non-Commercial"; original SyntenyTracker by Donthu, Lewin & Larkin 2009). SYBR modifies `modules/7_final_output.pl` so every block gets an orientation (`sybr-orientation-fix.patch`) — **redistribution terms to be confirmed with the authors** |

## Installed in the container (conda, `environment.lock.txt`)

Snakemake, LastZ, UCSC kent utilities (axtChain, chainNet, chainPreNet,
netSyntenic, chainSplit, faToTwoBit, faSize), seqkit, samtools, R with
tidyverse/Bioconductor packages (clusterProfiler, enrichplot,
ComplexHeatmap, pathview), syntenyPlotteR, syntenytracker2, BioPerl and
other packages listed in `environment.lock.txt`, each under its own
license. Note that the UCSC kent utilities are free for academic and
non-profit use; commercial use requires a license from UCSC.
