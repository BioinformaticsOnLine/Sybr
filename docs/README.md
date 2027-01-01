# SyBR — Synteny, Breakpoint and Reconstruction pipeline

SyBR compares whole genomes and finds where their chromosomes were
rearranged during evolution. Starting from genome FASTA files (or
pre-computed alignments) it:

1. aligns each genome to a reference (Satsuma2, LastZ);
2. builds synteny blocks at several resolutions (SyntenyTracker);
3. finds **evolutionary breakpoint regions (EBRs)** and assigns each to the
   lineage where it arose (EBA);
4. tests the genes in and around the breakpoints for functional enrichment;
5. checks overlap with horizontally transferred genes (HGTs);
6. reconstructs an ancestral genome (chainNet + DESCHRAMBLER).

Everything runs with one command, `sybr run`, on a workstation or a SLURM
cluster. No root access, Docker or Singularity is needed.

![SyBR workflow](docs/SyBR_metro_map.png)

*How the genomes flow through the synteny route (top) and the ancestral route
(bottom), which meet at the HGT overlap. Numbered stations are modules, white
files are inputs and green files are outputs. Dashed files are optional: supply
the alignments yourself, or let SyBR compute them. Stages are switched on or off
under `run_stages` in `run_sybr_config.yaml`.*

---

## Contents

- [1. Install](#1-install)
- [2. Run the example](#2-run-the-example)
- [3. Run the validation](#3-run-the-validation)
- [4. Run your own data](#4-run-your-own-data)
- [5. Results](#5-results)
- [6. On a SLURM cluster](#6-on-a-slurm-cluster)
- [7. Input files: checks and corrections](#7-input-files-checks-and-corrections)
- [8. Commands](#8-commands)
- [9. Troubleshooting](#9-troubleshooting)
- [10. License and citation](#10-license-and-citation)

---

## 1. Install

**You need:** Linux x86_64 (CentOS 7 or newer), conda, mamba or micromamba
(for example [Miniforge](https://github.com/conda-forge/miniforge)),
about 5 GB of disk for the software, and 16 GB+ of memory. Internet is
needed only while installing.

```bash
git clone https://github.com/<your-account>/SyBR.git
cd SyBR
./install.sh
```

`install.sh` creates the software environment in `./env` (downloads about
1.5 GB; every package is pinned to a tested version), adds the `sybr`
command to `~/.local/bin` and tests every tool. If `sybr` is not found
afterwards, open a new terminal or add `~/.local/bin` to your `PATH`.

Check it:

```bash
sybr version
sybr test
```

On a cluster, install on the login node into a folder the compute nodes can
see (your home directory is usually fine).
Options: `--prefix DIR` (environment elsewhere; then `export SYBR_ENV=DIR`),
`--bin-dir DIR`, `--force` (recreate the environment), `--skip-test`.

---

## 2. Run the example

A small real data set (three genomes with pre-computed alignments) that runs
every stage of the pipeline. Use it to see what SyBR produces.

```bash
sybr init --example sybr_demo          # 1. create a project with the example settings
cd sybr_demo
wget -O Fast_track_input.tar.gz https://ndownloader.figshare.com/files/71020161
tar -xzf Fast_track_input.tar.gz        # 2. unpacks the example into inputs/ (720 MB download)
sybr run -n -w 30000,60000,90000 -p 3000   # 3. dry run: checks the inputs, shows the plan
sybr run -j 8 -w 30000,60000,90000 -p 3000 # 4. the real run, 8 cores
```

Data: <https://doi.org/10.6084/m9.figshare.32315682>. The results are in
`sybr_demo/outputs/` (see [Results](#5-results)).

---

## 3. Run the validation

The validation shows that SyBR finds breakpoints in the right place and
assigns them to the right lineage. It uses data **built into this
repository** (`validation/validation_data.tar.xz`, 13 MB): five genomes
simulated from pieces of human (hg38) chromosomes 19–22, with 12 known
rearrangements (23 breakpoints) on a known tree. Nothing is downloaded.

```bash
sybr init --validation sybr_validation      # 1. create the project, with the data already in inputs/
cd sybr_validation
sybr run -j 8 -w 25000,50000,75000 -p 3000  # 2. run (about 1–2 min)
sybr exec --project . python3 validation/evaluate_validation.py --project .   # 3. compare with the truth
```

As with the example, the project folder (`sybr_validation`) is created in
the folder you are in, and you can run step 1 from anywhere.

Expected result, written to `truth/validation_report.txt`:

| | |
|---|---|
| true breakpoints found | 23/23 |
| assigned to the correct lineage | 23/23 |
| false breakpoints | 0 |
| ancestor | 4 chromosomes, 19/19 joins correct |

`validation/README.md` describes the data set and the evaluation;
`validation/validation_explained.pdf` and `validation_walkthrough.pdf`
explain the result with figures. To recompute the alignments instead of
using the shipped ones, add `--align` in step 1
(`sybr init --validation --align sybr_validation`, about 1.5 h).

---

## 4. Run your own data

### Step 1 — create a project

```bash
sybr init my_project
cd my_project
```

This makes:

```
my_project/
├── run_sybr_config.yaml    settings (step 3)
├── submit_sybr.sh          SLURM job script (section 6)
├── inputs/                 your data (step 2); inputs/README.txt lists every file
└── outputs/                results
```

### Step 2 — put your files in `inputs/`

The minimum is the genomes, the tree and the lineage file. SyBR computes
the alignments itself.

| File | What it contains | Example |
|---|---|---|
| `fasta/<Genus_species>.fa` | one FASTA per species; the file name is the species name | `fasta/Genus_sps1.fa` |
| `Ancestor_seq_reconstruction/species_info.txt` | one line per species: short name, role (`0` reference, `1` ingroup, `2` outgroup), assembly (`1` chromosomes, `0` scaffolds); reference first | `sps1 0 1`<br>`sps2 1 1`<br>`sps3 2 1` |
| `Ancestor_seq_reconstruction/tree.txt` | Newick tree with branch lengths, short names, `@` on the ancestor to reconstruct | `((sps1:0.02,sps2:0.02)@:0.02,sps3:0.02);` |
| `eba_analysis/classification.eba` | lineages for EBA: a `lineage=` line, then `<reference>=<other species>` | `lineage=`<br>`Genus_sps1=Genus_sps2,Genus_sps3` |

Optional files:

| File | Needed for | Format (tab-separated) |
|---|---|---|
| `enrichment_analysis/protein_annotation.tsv` | enrichment analysis | sequence ID, start, end, chromosome **number**, protein ID |
| `HGTs/hgt.txt` | HGT overlap | chromosome, start, end, gene |
| `synteny_processing/Satsuma_alignments/<Genus_species>.txt` | skipping the Satsuma alignment | Satsuma output, one file per non-reference species |
| `Ancestor_seq_reconstruction/LastZ_alignments/<short name>.axt` | skipping the LastZ alignment | LastZ `.axt`, one file per non-reference species |

**FASTA rules:** nuclear chromosomes only (remove mitochondrial and
chloroplast sequences), and each genome all chromosomes or all scaffolds.
SyBR checks this and tells you exactly what to remove (section 7).

### Step 3 — edit `run_sybr_config.yaml`

Three settings matter for most projects:

```yaml
reference_name: "Genus_sps1"     # FASTA name of the reference: inputs/fasta/Genus_sps1.fa
reference_species: "sps1"        # its short name in species_info.txt and tree.txt

run_stages:                      # true = run, false = skip
  run_satsuma_alignment: true    # false if you supply Satsuma_alignments/
  run_lastz_alignment: true      # false if you supply LastZ_alignments/
  synteny_processing: true
  eba_analysis: true
  enrichment_analysis: false     # true only with protein_annotation.tsv
  chainNet_generation: true
  Ancestor_seq_reconstruction: true
  hgt_overlap_analysis: false    # true only with HGTs/hgt.txt
```

The other settings (EBA thresholds, resolutions, cores) have working
defaults and are explained by comments in the file.

### Step 4 — check, then run

```bash
sybr run -n            # dry run: checks every input file and shows the plan
sybr run -j 16         # the real run, 16 cores
```

Before anything runs, SyBR checks your files. If something can be corrected
(for example `chr1` → `1` in FASTA headers, Windows line endings, extra
columns), it lists the corrections and asks **`Apply these corrections?
[y/N]`**. If a file has a problem it can't correct, it says which file,
which line and what to do, and stops. Details in section 7.

**Window sizes.** `-w` sets the synteny resolutions in bp (default
`100000,300000,500000`), `-p` the step size (default `30000`). Use windows
well below the typical distance between rearrangements; for small or
compact genomes, smaller windows such as `-w 30000,60000,90000 -p 3000`.

Alignment of large genomes takes hours to days; on a cluster use section 6.

---

## 5. Results

Everything is written to `outputs/` in the project.

| Folder | What you'll find |
|---|---|
| `eba_analysis/EBRs/EBRs.txt` | **the evolutionary breakpoint regions**: chromosome, start, end, lineage |
| `eba_analysis/EBRs/EBRs_stats.html` | summary of the EBRs (open in a browser) |
| `eba_analysis/EBA_results/` | full EBA output, including per-breakpoint probabilities |
| `eba_analysis/EBRs/<lineage>/` | EBRs per lineage, and the enrichment results for each |
| `synteny_processing/synteny_results/<window>/` | synteny blocks per species and resolution |
| `synteny_processing/synteny_plots/` | synteny plots |
| `Ancestor_seq_reconstruction/APCFs.*/` | the reconstructed ancestral genome (`Ancestor.APCF`) |
| `hgt_overlap/` | overlap of breakpoints with HGTs |

Logs: `.sybr/snakemake/log/` (one file per run) and the `logs/` folders
inside `outputs/`.

---

## 6. On a SLURM cluster

`sybr init` writes a job script for the project, `submit_sybr.sh`, with the
paths filled in. Give the resources when creating the project (or edit the
`#SBATCH` lines later):

```bash
sybr init --partition compute --cores 40 --mem 300G --time 48:00:00 my_project
# ... add your inputs, edit run_sybr_config.yaml ...
cd my_project
sybr prepare                              # review and apply input corrections first
sbatch submit_sybr.sh
squeue -u $USER                           # job status
tail -f logs/sybr_<jobid>.out             # progress
```

A batch job can't ask questions, so run `sybr prepare` on the login node
first. If inputs still need correcting, the job stops with a message
instead of guessing. Extra flags such as `-w 30000,60000,90000 -p 3000` go
in `SYBR_ARGS` inside `submit_sybr.sh`. Add `-y` there to accept
corrections without review.

`sybr_slurm.sh` is a generic alternative: `sbatch sybr_slurm.sh $HOME/my_project`.

---

## 7. Input files: checks and corrections

Every `sybr run` first checks the files in `inputs/`. `sybr prepare` runs the
same check on its own. Nothing is changed until you agree:

- **Can be corrected:** the corrections are listed (`WOULD FIX`) and you are
  asked `Apply these corrections? [y/N]`. Answer `y` and the run continues
  with the corrected files; answer `n` and the run stops.
- **Can't be corrected:** the problems are listed (`ERROR`, with file, line
  and what to do) and the run stops. Fix them and run again.
- **Batch jobs** (no terminal to ask): the run stops if corrections are
  needed. Run `sybr prepare` first, or add `-y` to accept them without
  review.

```bash
sybr prepare --check     # report only
sybr prepare             # show the corrections, apply them after you confirm
sybr prepare --yes       # apply without asking
```

**What gets corrected.**
- **FASTA file names** end in `.fa`: `X.fna`, `X.fasta`, `X.fas` and `X.FA`
  are renamed to `X.fa`.
- **FASTA headers** are made numeric. Old and new headers are listed in
  `inputs/prepare_inputs/header_maps/<species>.tsv`.
- **The same renaming** is applied to every file that names chromosomes:
  Satsuma alignments, AXT, sequence lengths, protein annotation and HGTs.
- **Tables** keep only the required columns. Header, comment and blank rows
  are removed, and separators and line endings are normalised.

**Before a file is changed,** its current version is moved to
`inputs/prepare_inputs/original/`. Later versions get a `.<date-time>`
suffix, so none is lost.

### Rules for the input files

- **One plain FASTA per species, named `<species>.fa`.** Compressed files
  (`.fa.gz`, `.fna.gz`, `.bgz`) are an error: decompress them yourself
  (`gunzip fasta/X.fna.gz`); SyBR never decompresses them. `.fna` and `.fasta`
  files are renamed to `.fa` (after you confirm). Two files for one species
  (`X.fa` and `X.fna`, or `X.fa` and `X.fa.gz`) are an error: keep one.

- **Nuclear chromosomes only.** Mitochondrial and plastid sequences (`chrM`,
  `MT`, `Pt`, `chrC`, "mitochondrion" / "chloroplast" in the header …) must
  be removed from every FASTA. SyBR reports them with the line number and a
  ready-made command, and never removes them itself:

  ```bash
  seqkit grep -v -n -r -p '^(chrM)( |$)' Genus_ref.fa > tmp.fa && mv tmp.fa Genus_ref.fa
  ```

  (`seqkit` comes with SyBR: `sybr exec seqkit ...`.)

- **All chromosomes or all scaffolds.** A genome must not mix chromosomes
  with unplaced, unlocalized, `_random`, `_alt`, patch or `chrUn_` sequences.
  Remove them from a chromosome-level assembly, or use a scaffold-only
  assembly and set column 3 of `species_info.txt` to `0`.

- **Chromosome numbers come from the header, not from file order.** Accepted
  header styles:

  | Header | Read as |
  |---|---|
  | `>7`, `>chr7`, `>Chr07` | chromosome 7 |
  | `>NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14` (NCBI) | chromosome 1 |
  | `>OU015579.1 Xus yus genome assembly, chromosome: 7` | chromosome 7 |
  | `>1 dna:chromosome chromosome:GRCh38:1:…` (Ensembl) | chromosome 1 |
  | `>LG03 linkage group 3` | chromosome 3 |
  | `>chrI` … `>chrXVI` (yeast: when every name is a Roman numeral) | chromosomes 1 … 16 |
  | `>HiC_scaffold_3`, `>Super-Scaffold_3` holding ≥ 1 % of the assembly | chromosome 3 |
  | `>chrX`, `>chrY`, `>chrZ`, `>chrW` | numbered after the highest chromosome |

  **Names without a number are shown before anything is renamed.** Letters
  (`X`, `Y`, `R`), letters with digits (`2L`, `1A`), chromosome-scale scaffold
  names and any numbering by file order are listed as a `WARN` with their new
  number, and the question says how many there are; with `--yes` the warning
  is still printed and kept in `inputs/prepare_inputs/report.txt`. Such names
  are numbered within each genome, so `X` can become 23 in one species and 20
  in another; when that happens the names are listed together.

  For NCBI downloads the number is read from "chromosome N" in the header
  text; accession digits are never used. Two headers with the same number
  are an error (duplicate or haplotype copies).

- **`protein_annotation.tsv` column 4 is the chromosome's real number**
  (`1` for chromosome 1), not its position in the FASTA file.

---

## 8. Commands

| Command | What it does |
|---|---|
| `sybr init <dir>` | new project (`--example` for the example settings, `--validation` for the built-in validation data; `--partition/--cores/--mem/--time` for the job script) |
| `sybr run [-n] [-j N] [-w ...] [-p ...] [-y]` | check inputs and run the pipeline (`-n` dry run, `-y` accept input corrections) |
| `sybr prepare [--check] [--yes]` | check and correct the input files only |
| `sybr jobscript` | (re)write `submit_sybr.sh` for an existing project |
| `sybr lengths` | write `all_sequence_lengths.txt` yourself (normally automatic) |
| `sybr exec <command>` | run a bundled tool, e.g. `sybr exec seqkit stats inputs/fasta/*.fa` |
| `sybr shell` | shell with the SyBR environment |
| `sybr test`, `sybr version`, `sybr help` | self-test, versions, help |

`sybr run --help` lists every pipeline flag. Commands work in the current
project folder, or pass `--project <dir>`.

---

## 9. Troubleshooting

- **`sybr: command not found`**: open a new terminal, or add `~/.local/bin`
  to your `PATH`.
- **The run stops before starting**: read the `ERROR` lines. They name the
  file, the line and the fix. `sybr prepare --check` shows the same report
  without running anything.
- **"no run_sybr_config.yaml in <dir>"**: `cd` into the project or pass
  `--project <dir>`.
- **"has no reference rows for window size(s) …"**: your
  `all_sequence_lengths.txt` was made for other window sizes. Delete it and
  SyBR makes a matching one.
- **"eba.p is … but this run's window sizes are …"**: set `eba.p` in the
  config to one of your window sizes, or to `auto`.
- **Ancestor reconstruction ends with an empty `Ancestor.APCF`** and
  "stack smashing detected" in the log: DESCHRAMBLER has fixed-size path
  buffers. Use a project path shorter than about 120 characters.
- **Where are the logs?** In `<project>/.sybr/snakemake/log/` and in the
  `logs/` folders under `outputs/`.

---

## 10. License and citation

SyBR's own code is MIT-licensed (`LICENSE`). Bundled third-party tools
(EBA, DESCHRAMBLER, Satsuma2, SyntenyTracker) and the conda packages keep
their own licenses; see `THIRD_PARTY_NOTICES.md`. Please cite them too
when you publish results.

Repository layout:

```
install.sh              installer
sybr                    the sybr command
pipeline/               Snakemake pipeline, scripts and bundled tools
templates/              default project settings
validation/             built-in validation data, scripts and reports
docs/                   workflow diagram (SyBR_metro_map.png)
environment.yml         software versions (exact builds: environment.lock.txt)
sybr_slurm.sh           generic SLURM script
```
