#!/usr/bin/env python3
"""
evaluate_validation.py - compare a finished SYBR run of the validation
project with the simulated truth (made by sybr_validation_builder).

Breakpoints: each true breakpoint (truth/truth_breakpoints.tsv) is matched
to the nearest EBR of outputs/eba_analysis/EBRs/EBRs.txt on the same
chromosome, one EBR per breakpoint.
  exact     - the true position lies inside the EBR interval
  near      - within --tolerance bp of the EBR
  lineage   - the EBR's lineage is the one the tree implies
EBRs not matched to any true breakpoint are false positives.
A project made with --junction-insert has a true region for each breakpoint
(region_start, region_end): an EBR matches when it overlaps the region, and the
report also gives how much of each region the EBR covers and how far its edges
are from the region's edges.

Ancestor: every adjacency of DESCHRAMBLER's Ancestor.APCF is checked
against the true '@' ancestor (truth/ancestor_anc1.tsv): correct when both
blocks lie on the same true ancestral chromosome in the right order and
orientation.

Writes truth/validation_breakpoints.tsv, truth/validation_report.txt.

  python3 evaluate_validation.py --project validation_project [--tolerance 50000]
"""

import argparse
import glob
import os
import re
import statistics
import sys


def read_truth(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("id\t"):
                continue
            f = line.rstrip("\n").split("\t")
            pos = int(f[2])
            # without an insert the "region" is the junction between pos and pos+1
            rows.append({"id": f[0], "chr": f[1], "pos": pos,
                         "carriers": f[3], "lineage": f[4], "events": f[5],
                         "junction": f[6], "region": len(f) > 8,
                         "rs": int(f[7]) if len(f) > 8 else pos,
                         "re": int(f[8]) if len(f) > 8 else pos + 1})
    return rows


def read_ebrs(path):
    ebrs = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 4 or not f[1].isdigit():
                continue
            ebrs.append({"chr": f[0].removeprefix("chr"), "start": int(f[1]),
                         "end": int(f[2]), "lineage": f[3].lower()})
    return ebrs


def distance(bp, ebr):
    """0 when the true junction or region overlaps the EBR."""
    if ebr["start"] <= bp["re"] and bp["rs"] <= ebr["end"]:
        return 0
    return min(abs(bp["rs"] - ebr["end"]), abs(ebr["start"] - bp["re"]))


def match(truth, ebrs, tol):
    pairs = sorted((distance(b, e), i, j) for i, b in enumerate(truth)
                   for j, e in enumerate(ebrs) if b["chr"] == e["chr"])
    used_b, used_e, out = set(), set(), {}
    for d, i, j in pairs:
        if d > tol or i in used_b or j in used_e:
            continue
        used_b.add(i); used_e.add(j); out[i] = (j, d)
    return out


# ── ancestor ─────────────────────────────────────────────────────────────────

def read_true_ancestor(path):
    ivs, cum = [], {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("anc_chr"):
                continue
            a, k, rc, s, e, st, _ = line.rstrip("\n").split("\t")
            s, e = int(s), int(e)
            off = cum.get(a, 0)
            ivs.append({"anc": a, "order": int(k), "chr": rc, "start": s, "end": e,
                        "strand": 1 if st == "+" else -1, "anc_off": off})
            cum[a] = off + e - s + 1
    return ivs


def to_ancestral(ivs, chrom, pos):
    for iv in ivs:
        if iv["chr"] == chrom and iv["start"] <= pos <= iv["end"]:
            x = pos - iv["start"] if iv["strand"] > 0 else iv["end"] - pos
            return iv["anc"], iv["anc_off"] + x, iv["strand"]
    return None


def evaluate_ancestor(proj, ref, ivs):
    dirs = sorted(glob.glob(os.path.join(proj, "outputs", "Ancestor_seq_reconstruction",
                                         "APCFs.*", "Ancestor.APCF")))
    if not dirs:
        return None
    apcf_file = dirs[-1]
    adir = os.path.dirname(apcf_file)
    blocks, cur = {}, None
    with open(os.path.join(adir, "SFs", "Conserved.Segments")) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = line[1:]
            m = re.match(rf"{re.escape(ref)}\.chr(\w+):(\d+)-(\d+) ([+-])", line)
            if m and cur is not None:
                blocks[cur] = (m.group(1), int(m.group(2)), int(m.group(3)),
                               1 if m.group(4) == "+" else -1)
    apcfs, cur = [], None
    with open(apcf_file) as fh:
        for line in fh:
            if line.startswith("# APCF"):
                cur = []; apcfs.append(cur)
            elif cur is not None and not line.startswith(">"):
                cur += [int(t) for t in line.split() if re.fullmatch(r"-?\d+", t)]
    good = bad = 0
    bad_list, per_anc = [], {}
    covered = 0
    for n, apcf in enumerate(apcfs, 1):
        placed = []
        for sb in apcf:
            b = blocks.get(str(abs(sb)))
            if b is None:
                placed.append(None); continue
            c, s, e, st = b
            covered += e - s + 1
            hit = to_ancestral(ivs, c, (s + e) // 2)
            if hit is None:
                placed.append(None); continue
            anc, apos, ivst = hit
            placed.append((anc, apos, (1 if sb > 0 else -1) * st * ivst, abs(sb)))
            per_anc.setdefault(anc, set()).add(n)
        for x, y in zip(placed, placed[1:]):
            if x is None or y is None:
                continue
            ok = x[0] == y[0] and ((x[2] > 0 and y[2] > 0 and x[1] < y[1]) or
                                   (x[2] < 0 and y[2] < 0 and x[1] > y[1]))
            if ok:
                good += 1
            else:
                bad += 1
                bad_list.append(f"APCF {n}: block {x[3]} (anc chr {x[0]}) -> "
                                f"block {y[3]} (anc chr {y[0]})")
    return {"file": apcf_file, "n_apcf": len(apcfs),
            "n_blocks": sum(len(a) for a in apcfs), "covered": covered,
            "good": good, "bad": bad, "bad_list": bad_list,
            "per_anc": {k: sorted(v) for k, v in sorted(per_anc.items())}}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", required=True)
    ap.add_argument("--tolerance", type=int, default=50000,
                    help="max distance (bp) between a true breakpoint and its EBR")
    ap.add_argument("--reference", default="refa")
    args = ap.parse_args()
    proj = os.path.abspath(args.project)
    truth = read_truth(os.path.join(proj, "truth", "truth_breakpoints.tsv"))
    ebr_file = os.path.join(proj, "outputs", "eba_analysis", "EBRs", "EBRs.txt")
    if not os.path.isfile(ebr_file):
        sys.exit(f"no {ebr_file} - run the pipeline first (sybr run)")
    ebrs = read_ebrs(ebr_file)
    m = match(truth, ebrs, args.tolerance)

    rows, dists, widths = [], [], []
    n_exact = n_found = n_lin = 0
    for i, b in enumerate(truth):
        if i in m:
            j, d = m[i]
            e = ebrs[j]
            n_found += 1
            n_exact += d == 0
            n_lin += e["lineage"] == b["lineage"]
            mid = (e["start"] + e["end"]) / 2
            centre = (b["rs"] + b["re"]) / 2 if b["region"] else b["pos"]
            dists.append(abs(mid - centre))
            widths.append(e["end"] - e["start"] + 1)
            rows.append([b["id"], b["chr"], b["pos"], b["lineage"],
                         f"{e['start']}-{e['end']}", e["end"] - e["start"] + 1, d,
                         int(abs(mid - centre)), e["lineage"],
                         "exact" if d == 0 else "near",
                         "yes" if e["lineage"] == b["lineage"] else "NO"])
        else:
            rows.append([b["id"], b["chr"], b["pos"], b["lineage"], "-", "-", "-", "-",
                         "-", "MISSED", "-"])
    fps = [e for j, e in enumerate(ebrs) if j not in {v[0] for v in m.values()}]

    with open(os.path.join(proj, "truth", "validation_breakpoints.tsv"), "w") as fh:
        fh.write("id\tchr\ttrue_pos\texpected_lineage\tEBR\tEBR_width\t"
                 "distance_to_EBR\tdistance_to_EBR_mid\tEBR_lineage\tstatus\tlineage_ok\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
        for e in fps:
            fh.write(f"-\t{e['chr']}\t-\t-\t{e['start']}-{e['end']}\t"
                     f"{e['end'] - e['start'] + 1}\t-\t-\t{e['lineage']}\tFALSE_POSITIVE\t-\n")

    # true regions (--junction-insert): coverage and edge offsets per breakpoint
    has_region = any(b["region"] for b in truth)
    regs = {}
    if has_region:
        for i, b in enumerate(truth):
            if i in m:
                e = ebrs[m[i][0]]
                ov = max(0, min(e["end"], b["re"]) - max(e["start"], b["rs"]) + 1)
                regs[b["id"]] = {"cov": ov / (b["re"] - b["rs"] + 1),
                                 "ds": e["start"] - b["rs"], "de": e["end"] - b["re"]}
        with open(os.path.join(proj, "truth", "validation_regions.tsv"), "w") as fh:
            fh.write("id\tchr\tregion_start\tregion_end\tregion_len\tEBR\tregion_covered\t"
                     "EBR_start_minus_region_start\tEBR_end_minus_region_end\n")
            for i, b in enumerate(truth):
                r = regs.get(b["id"])
                ebr_txt = f"{ebrs[m[i][0]]['start']}-{ebrs[m[i][0]]['end']}" if r else "-"
                fh.write(f"{b['id']}\t{b['chr']}\t{b['rs']}\t{b['re']}\t{b['re'] - b['rs'] + 1}\t{ebr_txt}\t"
                         + (f"{r['cov']:.3f}\t{r['ds']}\t{r['de']}\n" if r else "-\t-\t-\n"))

    n = len(truth)
    lines = [
        "SYBR validation - simulated rearrangements of human chr19-22",
        "=" * 64,
        f"true breakpoints          : {n}",
        f"EBRs reported by SYBR     : {len(ebrs)}",
        f"detected (<= {args.tolerance} bp)   : {n_found}/{n}  (recall {n_found / n:.0%})",
        (f"  region overlaps EBR     : {n_exact}/{n}" if has_region
         else f"  exact (inside the EBR)  : {n_exact}/{n}"),
        f"  lineage correct         : {n_lin}/{n_found}" if n_found else "",
        f"false positive EBRs       : {len(fps)}  "
        f"(precision {n_found / len(ebrs):.0%})" if ebrs else "false positive EBRs: 0",
    ]
    if dists:
        lines += [f"EBR width, median         : {statistics.median(widths):,.0f} bp "
                  f"(max {max(widths):,})",
                  f"|EBR midpoint - truth|    : median {statistics.median(dists):,.0f} bp, "
                  f"max {max(dists):,.0f} bp"]
    if regs:
        covs = [r["cov"] for r in regs.values()]
        ds, de = [abs(r["ds"]) for r in regs.values()], [abs(r["de"]) for r in regs.values()]
        lines += [f"true region inside the EBR: {sum(c >= 1 for c in covs)}/{n}  "
                  f"(region covered: median {statistics.median(covs):.0%}, min {min(covs):.0%})",
                  f"|EBR edge - region edge|  : start median {statistics.median(ds):,.0f} bp "
                  f"(max {max(ds):,}), end median {statistics.median(de):,.0f} bp (max {max(de):,})"]
    lines += ["", f"{'id':5} {'chr':>3} {'true_pos':>10}  {'EBR':>21} {'width':>7} "
              f"{'status':7} {'expected':10} {'reported':10}"]
    for r in rows:
        lines.append(f"{r[0]:5} {r[1]:>3} {r[2]:>10}  {r[4]:>21} {r[5]:>7} {r[9]:7} "
                     f"{r[3]:10} {r[8]:10}")
    if fps:
        lines += ["", "false positives:"]
        lines += [f"  chr{e['chr']}:{e['start']}-{e['end']}  {e['lineage']}" for e in fps]

    anc = evaluate_ancestor(proj, args.reference,
                            read_true_ancestor(os.path.join(proj, "truth", "ancestor_anc1.tsv")))
    if anc:
        tot = anc["good"] + anc["bad"]
        lines += ["", "Ancestor ('@' = anc1, 4 true chromosomes)", "-" * 64,
                  f"file                      : {os.path.relpath(anc['file'], proj)}",
                  f"APCFs / blocks            : {anc['n_apcf']} / {anc['n_blocks']}",
                  f"reference bp in blocks    : {anc['covered']:,}",
                  f"correct adjacencies       : {anc['good']}/{tot}" +
                  (f"  ({anc['good'] / tot:.0%})" if tot else ""),
                  "true chromosome -> APCFs  : " +
                  ", ".join(f"{k}: {v}" for k, v in anc["per_anc"].items())]
        lines += [f"  wrong join: {x}" for x in anc["bad_list"]]
    else:
        lines += ["", "Ancestor: no Ancestor.APCF found (Ancestor_seq_reconstruction off?)"]

    report = "\n".join(l for l in lines if l is not None) + "\n"
    with open(os.path.join(proj, "truth", "validation_report.txt"), "w") as fh:
        fh.write(report)
    print(report)


if __name__ == "__main__":
    main()
