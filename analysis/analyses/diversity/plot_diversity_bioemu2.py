#!/usr/bin/env python3
"""D1a / D1b - conformational diversity of protein-DNA ensembles, by source.

Per-pilot within-ensemble pairwise Calpha-RMSD. Which arms are drawn is chosen
with --arms, so one generator produces both figures in the poster sequence:

    --arms af3,bioemu           -> D1a_diversity_af3_vs_bioemu1.png   (two-arm)
    --arms af3,bioemu,bioemu2   -> D1b_diversity_bioemu2.png          (three-arm, default)

This supersedes plot_diversity.py, which drew the same two-arm figure but hardcodes
BASE = /project2/rohs_102/... and so only runs on Endeavour.

Reads
    analysis/data/ensemble_diversity_pairwise.csv            af3 + bioemu (canonical)
    analyses/diversity/data/bioemu2_diversity_pairwise.csv   bioemu2 (this theme)
    plus the two matching summary tables, for medians and n.

Writes
    analyses/diversity/figures/<name>.png
    analyses/diversity/data/diversity_<k>_arm_summary.csv

Two things the figure states explicitly rather than hiding
---------------------------------------------------------
1. n differs by an order of magnitude between arms (AF3 10 models, BioEmu ~90-100
   frames, BioEmu2 100 frames). A violin's width is a density, so unequal n does
   not bias the median, but the tails of a 10-sample ensemble are not comparable
   to those of a 100-sample one. n is printed under every arm.
2. Pilots whose BioEmu2 ensemble has not finished are drawn with the arm absent
   and marked, instead of being dropped from the axis - so a missing arm reads as
   missing rather than as zero diversity.

The y-axis clip (--ymax, default 13 A) is deliberately held at the same value for
both figures so the two-arm and three-arm versions can be read side by side; the
BioEmu-1 arm does run past it (LEF1 reaches 20.5 A).

Run in any env with pandas + matplotlib (e.g. deeppbs); cap BLAS threads on a
login node.
"""
import argparse
import os
import textwrap
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DATA_CANON = os.path.join(BASE, "analysis", "data")
DATA_THEME = os.path.join(HERE, "data")
FIGS = os.path.join(HERE, "figures")

sys.path.insert(0, BASE)
from palette import TEAL as C_BIO, AF3 as C_AF3                   # noqa: E402

# BioEmu2 needs a third cool hue distinct from teal (BioEmu) and lavender (AF3).
# Kept local rather than edited into palette.py unilaterally; promote it there if
# the three-arm comparison becomes a standing figure.
C_BE2 = "#C98BB8"   # soft rose - BioEmu2 (complex sampling)

# fnat pass-rate order, same as plot_diversity.py
ORDER = ["ets1", "tbp", "egr1", "engrailed", "foxa", "lef1",
         "csl", "err", "nfat", "runx", "hsf"]
LABELS = {"ets1": "ETS1", "tbp": "TBP", "egr1": "EGR1", "engrailed": "engrailed",
          "foxa": "FOXA", "lef1": "LEF1", "csl": "CSL", "err": "ERR",
          "nfat": "NFAT", "runx": "RUNX", "hsf": "HSF"}

ALL_ARMS = {"af3":     (C_AF3, "AlphaFold3"),
            "bioemu":  (C_BIO, "BioEmu 1 (docked chain)"),
            "bioemu2": (C_BE2, "BioEmu2 (complex)")}

# default output name per arm set; anything else must pass --out
DEFAULT_OUT = {("af3", "bioemu"):            "D1a_diversity_af3_vs_bioemu1.png",
               ("af3", "bioemu", "bioemu2"): "D1b_diversity_bioemu2.png"}

TITLES = {("af3", "bioemu"):            "Conformational diversity of protein-DNA ensembles: "
                                        "AlphaFold3 vs BioEmu 1",
          ("af3", "bioemu", "bioemu2"): "Conformational diversity of protein-DNA ensembles: "
                                        "AlphaFold3 vs BioEmu 1 vs BioEmu2"}


def load(want_bioemu2):
    pw = pd.read_csv(os.path.join(DATA_CANON, "ensemble_diversity_pairwise.csv"))
    summ = pd.read_csv(os.path.join(DATA_CANON, "ensemble_diversity.csv"))
    if not want_bioemu2:
        return pw, summ
    p2 = os.path.join(DATA_THEME, "bioemu2_diversity_pairwise.csv")
    s2 = os.path.join(DATA_THEME, "bioemu2_diversity.csv")
    if os.path.exists(p2) and os.path.getsize(p2) > 0:
        pw = pd.concat([pw, pd.read_csv(p2)], ignore_index=True)
    if os.path.exists(s2) and os.path.getsize(s2) > 0:
        summ = pd.concat([summ, pd.read_csv(s2)], ignore_index=True)
    return pw, summ


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--arms", default="af3,bioemu,bioemu2",
                    help="comma-separated subset of af3,bioemu,bioemu2 (default: all three)")
    ap.add_argument("--out", default=None, help="output PNG filename (default: per arm set)")
    ap.add_argument("--ymax", type=float, default=13.0,
                    help="violin clip / y-limit in Angstrom; held equal across figures (default 13)")
    ap.add_argument("--font-scale", type=float, default=1.0, dest="font_scale",
                    help="multiply every font size (default 1.0; use ~1.35 for poster printing)")
    a = ap.parse_args()

    sel = tuple(s.strip() for s in a.arms.split(",") if s.strip())
    bad = [s for s in sel if s not in ALL_ARMS]
    if bad:
        ap.error(f"unknown arm(s) {bad}; choose from {sorted(ALL_ARMS)}")
    if len(sel) < 2:
        ap.error("need at least two arms to compare")
    ARMS = [(s, ALL_ARMS[s][0], ALL_ARMS[s][1]) for s in sel]
    key = tuple(sorted(sel, key=["af3", "bioemu", "bioemu2"].index))
    outname = a.out or DEFAULT_OUT.get(key)
    if outname is None:
        ap.error(f"no default filename for arm set {key}; pass --out")

    pw, summ = load("bioemu2" in sel)
    med = {(r.pilot, r.source): r.median_pairwise for r in summ.itertuples()}
    nmap = {(r.pilot, r.source): int(r.n) for r in summ.itertuples()}

    fig, ax = plt.subplots(figsize=(11.5, 6.8))
    xpos = np.arange(len(ORDER))
    # keep the three-arm geometry exactly as published; space evenly otherwise
    if len(ARMS) == 3:
        offs = {"af3": -0.26, "bioemu": 0.0, "bioemu2": +0.26}
        vwidth = 0.24
    else:
        span = 0.26 * (len(ARMS) - 1)
        offs = {s: -span / 2 + i * 0.26 for i, (s, _c, _l) in enumerate(ARMS)}
        vwidth = 0.26
    half = 0.085
    YMAX = a.ymax

    # every font size in one place, scaled together so relative hierarchy holds
    k = a.font_scale
    FS = {"title": 11.5 * k, "ylab": 10.0 * k, "xtick": 9.0 * k, "ytick": 9.0 * k,
          "median": 6.2 * k, "n": 5.4 * k, "nlabel": 5.6 * k, "missing": 5.6 * k,
          "legend": 8.5 * k, "note": 7.0 * k}

    missing = []
    for i, pilot in enumerate(ORDER):
        labels = []
        for src, col, _lab in ARMS:
            vals = pw[(pw.pilot == pilot) & (pw.source == src)]["pairwise_ca_rmsd"].values
            x = xpos[i] + offs[src]
            if len(vals) == 0:
                if src == "bioemu2":
                    missing.append(pilot)
                    ax.text(x, 0.22, "no\nensemble", ha="center", va="bottom",
                            fontsize=FS["missing"], color="#8A8A8A", style="italic")
                continue
            parts = ax.violinplot([np.clip(vals, None, YMAX)], positions=[x],
                                  widths=vwidth, showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(col)
                b.set_edgecolor("black")
                b.set_linewidth(0.5)
                b.set_alpha(0.5)
            m = med.get((pilot, src), float(np.median(vals)))
            ax.plot([x - half, x + half], [m, m], color="black", lw=1.3, zorder=5)
            labels.append([x, m, f"{m:.2f}", col])
            n = nmap.get((pilot, src))
            if n:
                ax.text(x, -0.62, f"{n}", ha="center", va="top",
                        fontsize=FS["n"], color=col)

        # Neighbouring arms can share a median (ETS1: 1.62 vs 1.67), which at poster
        # font sizes overlaps into an unreadable smear. Nudge the higher label up
        # until the pair clears; purely cosmetic, the tick marks keep the true value.
        gap = 0.085 * YMAX * a.font_scale
        labels.sort(key=lambda t: t[1])
        for j in range(1, len(labels)):
            if labels[j][1] - labels[j - 1][1] < gap:
                labels[j][1] = labels[j - 1][1] + gap
        for lx, ly, txt, lcol in labels:
            ax.text(lx, ly + 0.12, txt, ha="center", va="bottom",
                    fontsize=FS["median"], color=lcol, zorder=6, fontweight="bold")

    ax.set_xticks(xpos)
    ax.set_xticklabels([LABELS[p] for p in ORDER], fontsize=FS["xtick"])
    ax.tick_params(axis="y", labelsize=FS["ytick"])
    ax.set_ylabel(r"within-ensemble pairwise C$\alpha$-RMSD ($\AA$)", fontsize=FS["ylab"])
    ax.set_ylim(-1.5, YMAX)
    ax.set_xlim(-0.6, len(ORDER) - 0.4)
    ax.axhline(0, color="#CCCCCC", lw=0.6, zorder=0)
    ax.text(-0.55, -0.62, "n =", ha="right", va="top", fontsize=FS["nlabel"], color="#555555")
    ax.set_title(TITLES.get(key, "Conformational diversity of protein-DNA ensembles"),
                 fontsize=FS["title"], pad=12)
    ax.grid(axis="y", color="#E8E8E8", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    handles = [mpatches.Patch(facecolor=c, edgecolor="black", lw=0.5,
                              alpha=0.5, label=lab) for _s, c, lab in ARMS]
    ax.legend(handles=handles, loc="upper right", fontsize=FS["legend"], frameon=False)

    note = ("Pilots ordered by fnat pass-rate (repo convention). Median marked; "
            r"violins clipped at %.0f $\AA$." % YMAX)
    if "bioemu2" in sel:
        note += (" BioEmu2 frames restricted to one protein chain (the deposited "
                 "assembly can hold two copies).")
    if missing:
        note += "  BioEmu2 pending: " + ", ".join(LABELS[p] for p in missing) + "."
    # at larger font scales a single-line note overruns the canvas width
    wrapped = textwrap.fill(note, max(60, int(150 / a.font_scale)))
    fig.text(0.012, 0.012, wrapped, fontsize=FS["note"], color="#444444", va="bottom")

    fig.tight_layout(rect=[0, 0.035 + 0.022 * (a.font_scale - 1.0) * 2, 1, 1])
    os.makedirs(FIGS, exist_ok=True)
    out = os.path.join(FIGS, outname)
    fig.savefig(out, dpi=200)
    print("wrote", out)

    cols = ["pilot"] + [f"{s}_median" for s, _c, _l in ARMS] + \
           [f"{s}_n" for s, _c, _l in ARMS]
    rows = []
    for p in ORDER:
        row = {"pilot": p}
        for s, _c, _l in ARMS:
            row[f"{s}_median"] = med.get((p, s), "")
            row[f"{s}_n"] = nmap.get((p, s), "")
        rows.append(row)
    tbl = pd.DataFrame(rows)[cols]
    tname = {2: "diversity_two_arm_summary.csv",
             3: "diversity_three_arm_summary.csv"}.get(len(ARMS),
             f"diversity_{len(ARMS)}_arm_summary.csv")
    tpath = os.path.join(DATA_THEME, tname)
    tbl.to_csv(tpath, index=False)
    print("wrote", tpath)
    print(tbl.to_string(index=False))


if __name__ == "__main__":
    main()
