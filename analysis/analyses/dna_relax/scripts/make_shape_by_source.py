#!/usr/bin/env python3
"""Per-base-pair DNA shape for egr1 and csl across all five structure sources.

Sources, all run through the SAME pyCurves build and the same two axis
conventions, so the curves are directly comparable:

    crystal   the deposited duplex (1 structure -> line, never a band)
    frozen    BioEmu 1 pipeline, DNA restrained during minimization
    relaxed   BioEmu 1 pipeline, DNA co-relaxed
    af3       AlphaFold3, 10 samples (cif -> DNA-only PDB via gemmi)
    bioemu2   BioEmu2 complex sampling, 100 frames

This is the figure that could NOT be built before: the repo had no AF3
per-position pyCurves output at all, and groove width had never been computed on
the BioEmu2 frames. 589 structures were run to produce it (job cb8a60c0), 1178
JSON outputs, zero failures.

Register: pyCurves positions line up across sources -- common range is 3-11 for
csl and 3-9 for egr1. Two sources carry one extra position (csl frozen reaches
12, egr1 relaxed starts at 2); those are drawn, not trimmed, since they are real.

Reads   analysis/analyses/dna_relax/data/pycurves_perposition_3source.csv
Writes  analysis/analyses/dna_relax/figures/S2_shape_by_source.png
"""
import argparse
import os
import sys
import textwrap

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
sys.path.insert(0, BASE)
from palette import GREY, TEAL, GREEN, AF3                 # noqa: E402

C_BE2 = "#C98BB8"            # BioEmu2, as used in D1b / BE1*
DATA = os.path.join(BASE, "analysis", "analyses", "dna_relax", "data")
FIGS = os.path.join(BASE, "analysis", "analyses", "dna_relax", "figures")

SOURCES = [("crystal", GREY,  "crystal (1 structure)"),
           ("frozen",  TEAL,  "pipeline · frozen DNA"),
           ("relaxed", GREEN, "pipeline · relaxed DNA"),
           ("af3",     AF3,   "AlphaFold3 (10 samples)"),
           ("bioemu2", C_BE2, "BioEmu2 (100 frames)")]
FEATURES = [("minor_width", "minor groove\nwidth (Å)"),
            ("inclin",      "inclination (°)"),
            ("tip",         "tip (°)"),
            ("xdisp",       "x-displacement\n(Å)"),
            ("ydisp",       "y-displacement\n(Å)")]
TFLABEL = {"egr1": "EGR1 (1AAY)", "csl": "CSL/RBPJ (3BRG)"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tfs", default="egr1,csl")
    ap.add_argument("--features", default="minor_width,inclin,tip,xdisp,ydisp")
    ap.add_argument("--font-scale", type=float, default=1.15, dest="font_scale")
    a = ap.parse_args()
    k = a.font_scale
    FS = {"title": 13.0 * k, "col": 11.0 * k, "ax": 9.0 * k,
          "tick": 8.0 * k, "legend": 8.8 * k, "note": 6.8 * k}

    d = pd.read_csv(os.path.join(DATA, "pycurves_perposition_3source.csv"))
    tfs = [t.strip() for t in a.tfs.split(",")]
    feats = [f for f in FEATURES if f[0] in a.features.split(",")]

    fig, axes = plt.subplots(len(feats), len(tfs),
                             figsize=(5.6 * len(tfs), 1.95 * len(feats)),
                             sharex="col", squeeze=False)
    for r, (feat, flab) in enumerate(feats):
        for cix, tf in enumerate(tfs):
            ax = axes[r][cix]
            for src, col, _lab in SOURCES:
                g = d[(d.tf == tf) & (d.cond == src) & (d.feature == feat)].sort_values("position")
                if g.empty:
                    continue
                if src != "crystal":
                    ax.fill_between(g.position, g.q25, g.q75, color=col,
                                    alpha=0.20, lw=0, zorder=2)
                ax.plot(g.position, g["median"], color=col,
                        lw=2.0 if src == "crystal" else 1.6,
                        ls="--" if src == "crystal" else "-",
                        alpha=0.95, zorder=4, solid_capstyle="round")
            ax.grid(axis="y", color="#EFEFEF", lw=0.6, zorder=0)
            ax.set_axisbelow(True)
            ax.tick_params(labelsize=FS["tick"])
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            if cix == 0:
                ax.set_ylabel(flab, fontsize=FS["ax"])
            if r == 0:
                ax.set_title(TFLABEL.get(tf, tf), loc="left", fontsize=FS["col"], pad=8)
            if r == len(feats) - 1:
                ax.set_xlabel("base-pair position", fontsize=FS["ax"])

    handles = [Line2D([], [], color=c, lw=2.0,
                      ls="--" if s == "crystal" else "-", label=l)
               for s, c, l in SOURCES]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.008, 0.962),
               fontsize=FS["legend"], frameon=False, ncol=3, columnspacing=1.8)
    fig.suptitle("DNA shape along the duplex: five structure sources, one pyCurves build",
                 fontsize=FS["title"], x=0.008, ha="left", y=0.995)

    note = (
        "Per-base-pair Curves+ parameters; line is the median across states, band is q25-q75. The crystal is a "
        "single structure and so has no band. All five sources were run through the same pyCurves build and the "
        "same two axis conventions (589 structures, 1178 JSON outputs, 0 failures), so the curves are directly "
        "comparable -- this is the first time AF3 and BioEmu2 have per-position shape in this repo. AF3 rests on "
        "10 samples against 84-100 for the ensembles, so its band is the least resolved. Positions align across "
        "sources (common range 3-11 for csl, 3-9 for egr1); csl/frozen reaches position 12 and egr1/relaxed "
        "starts at 2, and those real extra positions are drawn rather than trimmed."
    )
    fig.text(0.008, 0.008, textwrap.fill(note, max(90, int(200 / k))),
             fontsize=FS["note"], color="#444444", va="bottom")

    fig.tight_layout(rect=[0, 0.095, 1, 0.885])
    os.makedirs(FIGS, exist_ok=True)
    out = os.path.join(FIGS, "S2_shape_by_source.png")
    fig.savefig(out, dpi=200)
    print("wrote", out)
    print(d.groupby(["tf", "cond"]).n_states.max().to_string())


if __name__ == "__main__":
    main()
