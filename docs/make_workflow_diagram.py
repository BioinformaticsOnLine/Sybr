#!/usr/bin/env python3
"""Draws docs/sybr_workflow.png and .svg - the SyBR workflow as a metro map.

Routes follow the pipeline's Snakemake rule graph (`snakemake --rulegraph`).
Run: python3 docs/make_workflow_diagram.py   (needs matplotlib)
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Circle, Polygon, FancyBboxPatch

W, H = 2500, 1560
fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")
plt.rcParams["font.family"] = "DejaVu Sans"

# colours
TRUNK = "#1D5C63"
W1, W2, W3 = "#F4A259", "#EE6C4D", "#F2C14E"     # one track per window size
EBA = "#D62828"
PLOT = "#E9A23B"
MSHSB = "#B565D9"
ENR = "#1B9AAA"
ANC = "#3A5BA0"
LASTZ = "#8FB8ED"
HGT = "#2D6A4F"
FEED = "#333333"
IN_DARK, IN_LIGHT = "#2E6DB4", "#5DADEC"
OUT_DARK, OUT_LIGHT = "#22A45D", "#7BD35B"
FILE_IN, FILE_OUT = "#8ED6F0", "#7BD35B"

LW = 7


# ── drawing helpers ──────────────────────────────────────────────────────────
def route(pts, color, lw=LW, dashed=False, r=34, z=2, casing=True):
    """Polyline with rounded corners, drawn over a white casing so that
    crossing lines stay readable."""
    verts, codes = [pts[0]], [Path.MOVETO]
    for i in range(1, len(pts) - 1):
        (x0, y0), (x1, y1), (x2, y2) = pts[i - 1], pts[i], pts[i + 1]
        d1 = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** .5
        d2 = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** .5
        rr = min(r, d1 / 2, d2 / 2)
        a = (x1 - (x1 - x0) * rr / d1, y1 - (y1 - y0) * rr / d1)
        b = (x1 + (x2 - x1) * rr / d2, y1 + (y2 - y1) * rr / d2)
        verts += [a, (x1, y1), b]
        codes += [Path.LINETO, Path.CURVE3, Path.CURVE3]
    verts.append(pts[-1])
    codes.append(Path.LINETO)
    p = Path(verts, codes)
    if casing:
        ax.add_patch(PathPatch(p, fill=False, lw=lw + 7, ec="white", capstyle="butt", zorder=z))
    ax.add_patch(PathPatch(p, fill=False, lw=lw, ec=color, capstyle="round" if not dashed else "butt",
                           ls=(0, (1.2, 1.2)) if dashed else "-", zorder=z + 0.1))


def arrow(x, y, d="r", color="#222222", z=6):
    dx, dy = {"r": (1, 0), "l": (-1, 0), "d": (0, 1), "u": (0, -1)}[d]
    s = 11
    pts = [(x + dx * s, y + dy * s), (x - dx * s - dy * s * .8, y - dy * s - dx * s * .8),
           (x - dx * s + dy * s * .8, y - dy * s + dx * s * .8)]
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec="white", lw=1.2, zorder=z))


def start(x, y):
    ax.add_patch(Circle((x, y), 17, fc="black", ec="white", lw=2, zorder=8))


def cond_start(x, y):
    ax.add_patch(Circle((x, y), 16, fc="white", ec=IN_LIGHT, lw=6, zorder=8))


def tool(x, y, r=15):
    ax.add_patch(Circle((x, y), r, fc="white", ec="black", lw=3, zorder=8))


def capsule(x, y0, y1, wdt=30):
    ax.add_patch(FancyBboxPatch((x - wdt / 2, y0), wdt, y1 - y0,
                                boxstyle=f"round,pad=0,rounding_size={wdt / 2}",
                                fc="white", ec="black", lw=3, zorder=8))


def hcapsule(x0, x1, y, hgt=30):
    ax.add_patch(FancyBboxPatch((x0, y - hgt / 2), x1 - x0, hgt,
                                boxstyle=f"round,pad=0,rounding_size={hgt / 2}",
                                fc="white", ec="black", lw=3, zorder=8))


def bar(x, y, vertical=True, z=8):
    if vertical:
        ax.plot([x, x], [y - 22, y + 22], color="black", lw=8, solid_capstyle="butt", zorder=z)
    else:
        ax.plot([x - 22, x + 22], [y, y], color="black", lw=8, solid_capstyle="butt", zorder=z)


def folder(x, y, out=False, s=1.0):
    dark, light = (OUT_DARK, OUT_LIGHT) if out else (IN_DARK, IN_LIGHT)
    w, h = 78 * s, 58 * s
    x0, y0 = x - w / 2, y - h / 2
    ax.add_patch(Polygon([(x0, y0 + 6 * s), (x0 + 4 * s, y0 - 6 * s), (x0 + 30 * s, y0 - 6 * s),
                          (x0 + 36 * s, y0 + 2 * s), (x0 + w, y0 + 2 * s), (x0 + w, y0 + h),
                          (x0, y0 + h)], closed=True, fc=dark, ec="none", zorder=9))
    ax.add_patch(FancyBboxPatch((x0, y0 + 12 * s), w, h - 12 * s,
                                boxstyle=f"round,pad=0,rounding_size={6 * s}",
                                fc=light, ec="none", zorder=9.1))


def doc(x, y, out=False, s=1.0):
    c = FILE_OUT if out else FILE_IN
    w, h, f = 52 * s, 66 * s, 15 * s
    x0, y0 = x - w / 2, y - h / 2
    ax.add_patch(Polygon([(x0, y0), (x0 + w - f, y0), (x0 + w, y0 + f), (x0 + w, y0 + h), (x0, y0 + h)],
                         closed=True, fc=c, ec="none", zorder=9))
    ax.add_patch(Polygon([(x0 + w - f, y0), (x0 + w, y0 + f), (x0 + w - f, y0 + f)],
                         closed=True, fc="white", alpha=.55, ec="none", zorder=9.1))
    for k, ww in enumerate((.55, .55, .35)):
        yy = y0 + h * (.45 + k * .16)
        ax.plot([x0 + w * .2, x0 + w * (.2 + ww)], [yy, yy], color="white", lw=3.2,
                solid_capstyle="round", zorder=9.2)


def text(x, y, s, size=15, w="bold", ha="center", va="center", color="black", style="normal", z=10):
    ax.text(x, y, s, fontsize=size, fontweight=w, ha=ha, va=va, color=color,
            fontstyle=style, zorder=z, linespacing=1.15)


def note(x, y, s, ha="center", va="center", color="#555555", size=11.5):
    text(x, y, s, size=size, w="normal", ha=ha, va=va, color=color, style="italic")


def stage(x, y, s, color, ha="left"):
    ax.text(x, y, s, fontsize=13, fontweight="bold", color="white", ha=ha, va="center", zorder=11,
            family="DejaVu Sans Mono",
            bbox=dict(boxstyle="round,pad=0.35", fc=color, ec="none"))


# ── layout ───────────────────────────────────────────────────────────────────
Y_ENR, Y_MAIN, Y_PLOT, Y_MS, Y_LEN, Y_ANC = 200, 400, 660, 790, 1005, 1100
TR = 26                          # spacing of the three window tracks
X_CHECK, X_T = 270, 400          # input check; trunk splits at X_T

# ── trunk: FASTA -> input check ──────────────────────────────────────────────
folder(85, 700)
text(85, 760, "fasta/", 17)
start(170, 700)
route([(170, 700), (X_CHECK, 700)], TRUNK)
tool(X_CHECK, 700, 18)
text(X_CHECK, 620, "Input check &\ncorrection", 14)
note(X_CHECK, 660, "sybr prepare / sybr run")
note(X_CHECK, 760, "asks before changing\nanything; stops on errors", size=10.5)

# ── synteny lane ─────────────────────────────────────────────────────────────
route([(X_CHECK, 700), (X_T, 700)], TRUNK, casing=False)
route([(X_T, 700), (X_T, Y_MAIN), (520, Y_MAIN)], TRUNK, casing=False)
arrow(X_T, 560, "u", TRUNK)
folder(520, 155)
text(520, 95, "Satsuma_alignments/", 15)
cond_start(520, 250)
route([(520, 250), (520, Y_MAIN)], LASTZ, dashed=True)
note(540, 300, "supplied, or", ha="left")
tool(520, Y_MAIN)
text(520, Y_MAIN + 45, "Satsuma2", 14)
note(530, Y_MAIN + 72, "run_satsuma_alignment")
route([(520, Y_MAIN), (690, Y_MAIN)], W1)
arrow(610, Y_MAIN, "r", W1)
tool(690, Y_MAIN)
text(690, Y_MAIN + 45, "Filter &\nsort", 14)
X_ST, X_FMT = 900, 1160
for k, c in zip((-1, 0, 1), (W1, W2, W3)):
    y = Y_MAIN + k * TR
    route([(690, Y_MAIN), (740, y), (X_FMT - 50, y), (X_FMT, Y_MAIN)], c, lw=6, r=20)
for k, lab in zip((-1, 0, 1), ("window 1", "window 2", "window 3")):
    note(800, Y_MAIN + k * TR - 13, lab, size=9.5, color="#333333")
capsule(X_ST, Y_MAIN - TR - 18, Y_MAIN + TR + 18)
text(X_ST, Y_MAIN - 128, "SyntenyTracker2", 15)
note(X_ST, Y_MAIN - 101, "one run per window size (-w)")
route([(960, Y_MAIN + TR), (960, Y_MAIN + 100)], W3, lw=6)
bar(960, Y_MAIN + 100, vertical=False)
folder(960, Y_MAIN + 150, out=True)
text(960, Y_MAIN + 210, "synteny_results/", 14)
stage(560, Y_MAIN - 190, "synteny_processing", W2)

doc(X_FMT, 135)
text(X_FMT, 82, "Scaffolds.txt", 14)
note(X_FMT, 188, "optional")
cond_start(X_FMT, 240)
route([(X_FMT, 240), (X_FMT, Y_MAIN)], LASTZ, dashed=True)
tool(X_FMT, Y_MAIN, 17)
text(X_FMT - 22, Y_MAIN - 52, "EBA input formatting", 13, ha="right")

# ── EBA lane ─────────────────────────────────────────────────────────────────
X_EBA, X_FILT, X_EBR, X_TEAL, X_UP, X_PD, X_STAT, X_SPLIT = 1350, 1480, 1580, 1660, 1720, 1765, 1860, 2040
X_HGT0, X_HGT1, X_PURP, X_RED, X_HGTIN = 2120, 2290, 2170, 2255, 2212
doc(X_EBA, 135)
text(X_EBA, 82, "classification.eba", 14)
start(X_EBA, 240)
route([(X_EBA, 240), (X_EBA, Y_MAIN)], FEED, lw=5)
arrow(X_EBA, 300, "d", FEED)
route([(X_FMT, Y_MAIN), (X_RED, Y_MAIN), (X_RED, Y_ANC - 15)], EBA)
arrow(1260, Y_MAIN, "r", EBA)
arrow(2130, Y_MAIN, "r", EBA)
arrow(X_RED, 900, "d", EBA)
tool(X_EBA, Y_MAIN, 17)
text(X_EBA + 5, Y_MAIN + 45, "EBA", 15)
stage(X_EBA + 25, Y_MAIN - 130, "eba_analysis", EBA)
tool(X_FILT, Y_MAIN)
text(X_FILT, Y_MAIN + 52, "keep breakpoints\nwith p ≥ 0.85", 12.5)
note(X_FILT, Y_MAIN + 90, "eba.min_probability")
route([(X_EBR, Y_MAIN), (X_EBR, Y_MAIN + 130)], EBA, lw=6)
bar(X_EBR, Y_MAIN + 130, vertical=False)
doc(X_EBR, Y_MAIN + 180, out=True)
text(X_EBR, Y_MAIN + 238, "EBRs.txt", 15)
tool(X_STAT, Y_MAIN)
route([(X_STAT, Y_MAIN), (X_STAT, Y_MAIN + 80)], EBA, lw=6)
bar(X_STAT, Y_MAIN + 80, vertical=False)
doc(X_STAT - 28, Y_MAIN + 130, out=True, s=.85)
doc(X_STAT + 28, Y_MAIN + 130, out=True, s=.85)
text(X_STAT, Y_MAIN + 190, "EBRs_stats\n.txt / .html", 13)
tool(X_SPLIT, Y_MAIN)
text(X_SPLIT, Y_MAIN - 45, "split by\nlineage", 13)
route([(X_SPLIT, Y_MAIN), (X_SPLIT, Y_MAIN + 80)], EBA, lw=6)
bar(X_SPLIT, Y_MAIN + 80, vertical=False)
folder(X_SPLIT, Y_MAIN + 130, out=True)
text(X_SPLIT, Y_MAIN + 192, "EBRs/<lineage>_\nlineage/", 13)

# msHSBs: built from the EBA input files
route([(X_FMT + 50, Y_MAIN), (X_FMT + 50, Y_MS), (X_PURP, Y_MS), (X_PURP, Y_ANC - 15)], MSHSB)
arrow(X_FMT + 50, 600, "d", MSHSB)
arrow(X_PURP, 960, "d", MSHSB)
X_MS1, X_MS2, X_MSE = 1290, 1440, 1650
tool(X_MS1, Y_MS)
text(X_MS1, Y_MS - 40, "msHSBs", 13)
route([(X_MS1, Y_MS), (X_MS1, Y_MS + 65)], MSHSB, lw=6)
bar(X_MS1, Y_MS + 65, vertical=False)
doc(X_MS1, Y_MS + 108, out=True)
text(X_MS1, Y_MS + 160, "msHSBs.txt", 14)
tool(X_MS2, Y_MS)
text(X_MS2, Y_MS - 40, "extract\nsequences", 12.5)
route([(X_MS2, Y_MS), (X_MS2, Y_MS + 65)], MSHSB, lw=6)
bar(X_MS2, Y_MS + 65, vertical=False)
doc(X_MS2, Y_MS + 108, out=True)
text(X_MS2, Y_MS + 163, "msHSBs_\nsequences.fasta", 13)

# synteny plots: synteny results + EBRs.txt + sequence lengths
X_PL = 1990
route([(1040, Y_MAIN + TR), (1090, Y_MAIN + TR), (1090, Y_PLOT + 13), (X_PL, Y_PLOT + 13)], PLOT)
arrow(1090, 560, "d", PLOT)
route([(X_PD, Y_MAIN), (X_PD, Y_PLOT - 13), (X_PL, Y_PLOT - 13)], EBA, lw=6)
arrow(X_PD, 540, "d", EBA)
# sequence lengths: made from fasta/ on every run
route([(X_T, Y_LEN - 40), (X_T, Y_LEN), (X_PL, Y_LEN), (X_PL, Y_PLOT)], TRUNK, casing=False)
arrow(900, Y_LEN, "r", TRUNK)
arrow(X_PL, 735, "u", TRUNK)
tool(X_PL, 900, 15)
text(X_PL + 25, 890, "sequence\nlengths", 12.5, ha="left")
note(X_PL + 25, 942, "from fasta/,\nevery run", ha="left", size=10)
route([(X_PL, 900), (1950, 900)], TRUNK, lw=6)
bar(1950, 900)
doc(1910, 900, out=True, s=.9)
text(1875, 900, "all_sequence_\nlengths.txt", 12.5, ha="right")
capsule(X_PL, Y_PLOT - 32, Y_PLOT + 32)
text(X_PL - 25, Y_PLOT + 60, "synteny plots", 13, ha="right")
route([(X_PL, Y_PLOT), (2075, Y_PLOT)], PLOT)
bar(2075, Y_PLOT)
folder(2135, Y_PLOT, out=True)
text(2135, Y_PLOT + 55, "synteny_plots/", 13)

# ── enrichment lane ──────────────────────────────────────────────────────────
doc(1540, 100)
text(1540, 50, "protein_annotation.tsv", 14)
start(1540, Y_ENR)
route([(1540, Y_ENR), (2120, Y_ENR)], ENR)
route([(X_UP, Y_MAIN), (X_UP, Y_ENR)], EBA, lw=5)
arrow(X_UP, 300, "u", EBA)
tool(X_UP, Y_ENR, 17)
text(X_UP + 30, Y_ENR - 38, "gene overlap: all EBRs\nand each lineage", 12.5, ha="left")
bar(2120, Y_ENR)
folder(2195, Y_ENR, out=True)
text(2195, Y_ENR + 55, "EBRs/EBRs_Enrichment_results/\n+ per-lineage gene lists", 12)
route([(1600, Y_ENR), (X_TEAL, Y_ENR), (X_TEAL, Y_MS)], ENR, r=28)
arrow(X_TEAL, 690, "d", ENR)
tool(X_TEAL, Y_MS, 17)
text(X_TEAL + 30, Y_MS - 38, "gene overlap", 12.5, ha="left")
route([(X_TEAL, Y_MS), (X_TEAL, Y_MS + 65)], ENR, lw=6)
bar(X_TEAL, Y_MS + 65, vertical=False)
folder(X_TEAL, Y_MS + 108, out=True)
text(X_TEAL, Y_MS + 163, "msHSBs/ gene lists\n(foreground/background)", 12)
stage(1310, Y_ENR, "enrichment_analysis", ENR)

# ── ancestor lane ────────────────────────────────────────────────────────────
route([(X_T, 700), (X_T, Y_ANC), (520, Y_ANC)], TRUNK, casing=False)
arrow(X_T, 850, "d", TRUNK)
X_LZ, X_UCSC, X_DATA, X_DES, X_APCF = 520, 760, 900, 1150, 1310
folder(X_LZ, Y_ANC + 225)
text(X_LZ, Y_ANC + 282, "LastZ_alignments/", 15)
cond_start(X_LZ, Y_ANC + 120)
route([(X_LZ, Y_ANC + 120), (X_LZ, Y_ANC)], LASTZ, dashed=True)
note(X_LZ + 25, Y_ANC + 75, "supplied, or", ha="left")
tool(X_LZ, Y_ANC)
text(X_LZ - 25, Y_ANC + 40, "LastZ", 14, ha="right")
note(X_LZ - 25, Y_ANC + 66, "run_lastz_alignment", ha="right")
route([(X_LZ, Y_ANC), (X_HGT0, Y_ANC)], ANC)
arrow(640, Y_ANC, "r", ANC)
arrow(1750, Y_ANC, "r", ANC)
for x, name in ((X_UCSC, "species_info.txt"), (X_DES, "tree.txt")):
    doc(x, Y_ANC - 160)
    text(x, Y_ANC - 215, name, 14)
    start(x, Y_ANC - 48)
    route([(x, Y_ANC - 48), (x, Y_ANC)], FEED, lw=5)
note(X_DES - 40, Y_ANC - 160, "Newick, '@' marks\nthe ancestor", ha="right", size=10)
tool(X_UCSC, Y_ANC, 17)
text(X_UCSC, Y_ANC + 45, "UCSC chain/net tools", 13)
note(X_UCSC, Y_ANC + 70, "chainNet_generation")
route([(X_DATA, Y_ANC), (X_DATA, Y_ANC + 100)], ANC, lw=6)
bar(X_DATA, Y_ANC + 100, vertical=False)
folder(X_DATA + 10, Y_ANC + 150, out=True)
text(X_DATA + 10, Y_ANC + 210, "data/\n(chain/net files)", 13)
tool(X_DES, Y_ANC, 17)
text(X_DES, Y_ANC + 45, "DESCHRAMBLER", 14)
route([(X_APCF, Y_ANC), (X_APCF, Y_ANC + 100)], ANC, lw=6)
bar(X_APCF, Y_ANC + 100, vertical=False)
folder(X_APCF, Y_ANC + 150, out=True)
text(X_APCF, Y_ANC + 210, "APCFs.<res>/\nancestral genome", 13)
stage(1400, Y_ANC + 60, "Ancestor_seq_reconstruction", ANC)

# ── HGT lane ─────────────────────────────────────────────────────────────────
hcapsule(X_HGT0, X_HGT1, Y_ANC)
text(X_HGTIN - 20, Y_ANC + 45, "HGT overlap", 14, ha="right")
note(X_HGTIN - 20, Y_ANC + 82, "with EBRs, msHSBs,\nancestral blocks; tree view\nfrom tree.txt", ha="right", size=10.5)
doc(X_HGTIN, Y_ANC + 225)
text(X_HGTIN, Y_ANC + 282, "hgt.txt", 14)
start(X_HGTIN, Y_ANC + 130)
route([(X_HGTIN, Y_ANC + 130), (X_HGTIN, Y_ANC + 15)], HGT, lw=6)
route([(X_HGT1, Y_ANC), (2350, Y_ANC)], HGT)
bar(2350, Y_ANC)
folder(2420, Y_ANC, out=True)
text(2420, Y_ANC + 55, "hgt_overlap/", 14)
note(2420, Y_ANC + 80, "+ hgt_tree.html", size=11)
stage(X_HGTIN + 35, Y_ANC + 130, "hgt_overlap_analysis", HGT, ha="left")

# ── legend ───────────────────────────────────────────────────────────────────
LY = 1490
start(80, LY)
text(110, LY, "Input file", 13, ha="left", w="normal")
cond_start(270, LY)
text(300, LY, "Optional input", 13, ha="left", w="normal")
tool(520, LY)
text(550, LY, "Processing step", 13, ha="left", w="normal")
bar(760, LY, vertical=True)
text(785, LY, "Output", 13, ha="left", w="normal")
folder(940, LY, s=.6)
doc(990, LY, s=.6)
text(1025, LY, "Input files / folders", 13, ha="left", w="normal")
folder(1290, LY, out=True, s=.6)
doc(1340, LY, out=True, s=.6)
text(1375, LY, "Output files / folders", 13, ha="left", w="normal")
route([(1640, LY), (1720, LY)], LASTZ, dashed=True)
text(1735, LY, "optional route", 13, ha="left", w="normal")
stage(1940, LY, "stage", "#666666")
text(2015, LY, "= run_stages switch in\n   run_sybr_config.yaml", 12, ha="left", w="normal")
text(40, 30, "SyBR workflow", 24, ha="left")
note(40, 62, "all paths relative to the project's inputs/ and outputs/ folders", ha="left", size=12)

here = os.path.dirname(os.path.abspath(__file__))
for ext in ("png", "svg"):
    fig.savefig(os.path.join(here, f"sybr_workflow.{ext}"), dpi=100, facecolor="white")
print("written:", os.path.join(here, "sybr_workflow.png"))
