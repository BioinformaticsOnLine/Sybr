# SYBR validation project: simulated rearrangements with known breakpoints

This test checks whether SYBR finds evolutionary breakpoints in the right
place, assigns them to the right lineage and reconstructs the right ancestor.
It uses genomes where every breakpoint and the ancestor are known exactly.

The data set is built in and fixed: `validation_data.tar.xz` (13 MB) holds
genomes simulated from human (hg38) chromosomes 19–22, the truth set and the
alignments. Nothing is downloaded or simulated, and every project gets the
same result.

## Use

```bash
sybr init --validation sybr_validation     # created in the current folder
cd sybr_validation
sybr run -j 16 -w 25000,50000,75000 -p 3000      # about 1 min; or: sbatch submit_sybr.sh
sybr exec --project . python3 validation/evaluate_validation.py --project .
```

The windows (25–75 kb) must be well below the 200 kb breakpoint spacing.
Enrichment and HGT analyses are switched off because they need data the
simulation does not produce.

| option | effect |
|---|---|
| `--align` (`sybr init --validation --align sybr_validation`) | computes the Satsuma and LastZ alignments instead of using the shipped ones (about 1.5 h). The genomes stay the same, but alignment is not exactly repeatable, so EBR edges can differ slightly. |

Use a project path of at most about 122 characters (see "Long project paths").

## The data set

Seed 7, 12 rearrangements, 23 breakpoints, inserts of 5,000–7,000 bp.

| file in the project | content |
|---|---|
| `inputs/fasta/Sim_*.fa` | the 5 simulated genomes, checked against `MANIFEST.md5` when the project is made |
| `inputs/…/tree.txt`, `species_info.txt`, `classification.eba` | tree, species and lineages |
| `inputs/…/Satsuma_alignments/`, `LastZ_alignments/` | the pre-computed alignments of these genomes |
| `truth/truth_breakpoints.tsv` | every breakpoint: reference chromosome, position, the species carrying it, the lineage EBA should report, the event behind it, the hg38 coordinates, `region_start`, `region_end` |
| `truth/truth_events.tsv` | the 12 simulated rearrangements |
| `truth/layouts.txt` | every genome, including ancestors, as hg38 segments |
| `truth/ancestor_anc1.tsv` | the true `@` ancestor as reference intervals |
| `truth/simulation.json` | seed and all parameters |

## How the genomes were made

Four pieces of human chromosomes, 3 Mb each, form the ancestral genome:

| ancestral chromosome | hg38 region |
|---|---|
| 1 | chr19:30,000,000–33,000,000 |
| 2 | chr20:35,000,000–38,000,000 |
| 3 | chr21:20,000,000–23,000,000 |
| 4 | chr22:25,000,000–28,000,000 |

None of these regions has an assembly gap of 1 kb or more. The genome evolves
down this tree. `@` marks the ancestor that DESCHRAMBLER reconstructs (anc1,
which keeps the human layout):

```
(outg:0.06,((refa:0.01,spb:0.01):0.01,(spc:0.015,spd:0.015):0.01)@:0.005);
```

| branch | rearrangements |
|---|---|
| outg | inversion, reciprocal translocation |
| anc2 (refa + spb) | inversion |
| refa (the reference) | inversion, fusion of two chromosomes |
| spb | inversion, transposition (a segment moved and inverted) |
| anc3 (spc + spd) | reciprocal translocation |
| spc | inversion, fission |
| spd | two inversions |

The simulation also adds:

- **Substitutions** on every branch (branch length = substitutions per site),
  inherited by every descendant. The reference differs from the outgroup at
  about 8% of sites.
- **Small indels** (1–20 bp, 1 per 2 kb) in every species except the
  reference.
- **Cut points** at least 200 kb from each other and from chromosome ends.
- **Random inserts**: 5,000–7,000 bp of uniform random ACGT in `Sim_refa` at
  every true breakpoint, 137,219 bp in total. A true breakpoint is then a region
  with a start and end, like an EBR. The insert is in the reference only,
  including at breakpoints that arose in another species, so this is a test
  design, not a model of how such sequence arises. The other four genomes do
  not change.

The lineages in `classification.eba` follow from the tree, since EBA labels a
breakpoint by the set of species that carry it:

- `sim_refa`: carried by all other species, so it arose on the reference branch;
- `node1`: carried by spc, spd and outg, so it arose in the ancestor of refa and spb;
- `node2`: carried by spc and spd;
- the species name, e.g. `sim_spb`: carried by that species alone.

## Evaluation

`evaluate_validation.py` writes `truth/validation_report.txt`,
`truth/validation_breakpoints.tsv` and `truth/validation_regions.tsv`.

- **Breakpoints**: an EBR matches when it overlaps a true region. It reports
  how many regions were found, the lineage, false EBRs, how much of each region
  the EBR covers and how far the EBR edges are from the region edges.
- **Ancestor**: each join between APCF blocks is correct when both blocks lie on
  the same true chromosome in the right order and orientation.

## Result (`eba.ebr_extension: 0`, 16 cores)

| | |
|---|---|
| true regions found | 23/23 |
| lineage correct | 23/23 |
| false EBRs | 0 |
| region fully inside its EBR | 19/23; the other 4 start 33–41 bp late, and at least 99% of each region is covered |
| EBR width | median 10.3 kb (max 70.7 kb) |
| EBR start to region start | median 1.7 kb, max 62.7 kb (next largest 25.6 kb and 10.2 kb) |
| EBR end to region end | median 2.1 kb, max 6.0 kb |
| synteny blocks (outg/spb/spc/spd, 25, 50 and 75 kb) | 12/11/13/14, equal to the truth |
| ancestor (APCFs.20K) | 4 APCFs for the 4 true chromosomes, 19/19 joins correct |

EBRs enclose the region but are usually wider, so an EBR's edges are not exact
boundaries. No Satsuma alignment lies fully inside an insert, but alignments
that start in the flanks run 34–45 bp into it, about the size of the 33–41 bp
shortfall above.

`eba.ebr_extension` (in `run_sybr_config.yaml`) widens every EBR by that many bp
on both sides. `validation_explained.pdf` (short) and `validation_walkthrough.pdf` (step by
step, with figures) explain all of this.

## Long project paths

DESCHRAMBLER has fixed-size path buffers. On this data set `partitionGenomes`
aborts ("stack smashing detected") when the project path is longer than about
122 characters. The run then stops with an empty `Ancestor.APCF`, and the
message suggests a tree or resolution problem. Use a shorter project path if
you see that with no blocks in `APCFs.*/SFs/Building.Blocks`.
