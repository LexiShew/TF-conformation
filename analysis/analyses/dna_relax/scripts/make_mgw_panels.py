#!/usr/bin/env python3
"""Two-panel minor-groove figure for the poster, replacing mgw_fl_all12_panels.png.

The 12-panel original had no committed generator and cannot be rebuilt as it
stands: its AF3 dashed line came from AF3 pyCurves output that is not in this
clone (0 af3 files under pycurves_viz/), and it still carried dux4, a RETIRED
pilot. This script rebuilds the idea from data that IS committed --
pycurves_perposition.csv -- for two pilots chosen to BRACKET the effect rather
than to flatter it:

    engrailed  relaxed/frozen IQR ratio 2.85x  -- the strongest of the six
    lef1       relaxed/frozen IQR ratio 1.57x  -- the weakest of the six

The full six-pilot range is printed in the caption so the pair cannot be read as
the whole story.

Coverage floor (--min-states, default 20)
-----------------------------------------
pyCurves does not resolve the groove at every position in every state: 20 of the
142 ensemble positions in this table rest on fewer than 10 states and several on
a single one. A q25-q75 band over 2 states is not a distribution, and those
positions were visibly distorting the picture -- FOXA's apparent 1.13x ratio came
from positions 2, 12 and 13, which carry n = 2-4. Positions are therefore kept
only when BOTH arms reach --min-states; with the floor applied FOXA is 1.65x and
the weakest pilot is actually LEF1. The ratios are stable from the floor at 20
upward, so the threshold is not doing the work.

What changed from the original, and why
---------------------------------------
The original plotted "MGW-FL", a single fluctuation scalar per position, as a
line. Here the per-position minor-groove WIDTH is drawn as a median with its
q25-q75 band, which shows the level and the fluctuation at once and makes the
claim checkable: the relaxed band is visibly wider than the frozen one.
The crystal is one structure, so it is a line with no band -- never a band of
width zero, which would read as a precise measurement.

Reads   analysis/analyses/dna_relax/data/pycurves_perposition.csv
Writes  analysis/analyses/dna_relax/figures/S1_mgw_two_panel.png
"""
import argparse
import os
import sys
import textwrap

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
sys.path.insert(0, BASE)
from palette import GREY, TEAL, GREEN, TEAL_R, GREEN_R      # noqa: E402

DATA = os.path.join(BASE, "analysis", "analyses", "dna_relax", "data")
FIGS = os.path.join(BASE, "analysis", "analyses", "dna_relax", "figures")

ARMS = [("crystal", GREY,  None,        "crystal (1 structure)"),
        ("frozen",  TEAL,  TEAL_R[0],   "frozen DNA ensemble"),
        ("relaxed", GREEN, GREEN_R[0],  "relaxed DNA ensemble")]
LABEL = {"engrailed": "engrailed (3HDD)", "foxa": "FOXA (1VTN)", "egr1": "EGR1 (1AAY)",
         "ets1": "ETS1 (1K79)", "lef1": "LEF1 (2LEF)", "tbp": "TBP (1TGH)"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilots", default="engrailed,lef1")
    ap.add_argument("--min-states", type=int, default=20, dest="min_states")
    ap.add_argument("--font-scale", type=float, default=1.25, dest="font_scale")
    a = ap.parse_args()
    k = a.font_scale
    FS = {"title": 13.5 * k, "panel": 11.0 * k, "ax": 10.5 * k,
          "tick": 9.5 * k, "legend": 9.5 * k, "note": 7.2 * k, "ann": 9.0 * k}

    m = pd.read_csv(os.path.join(DATA, "pycurves_perposition.csv"))
    m = m[m.feature == "minor_width"].copy()
    m["iqr"] = m.q75 - m.q25

    # coverage floor: drop positions that either arm does not cover with enough
    # states, so no band is drawn over a handful of points
    ens = m[m.cond != "crystal"]
    ok = ens[ens.n_states >= a.min_states]
    cnt = ok.groupby(["tf", "position"]).cond.nunique()
    keep = set(cnt[cnt == 2].index)                      # both arms survive
    dropped = len(ens) - len(ok[[(t, p) in keep for t, p in zip(ok.tf, ok.position)]])
    m = m[[(t, p) in keep for t, p in zip(m.tf, m.position)]]

    # relaxed/frozen IQR ratio for every pilot -- the number the figure claims
    piv = (m[m.cond != "crystal"]
           .pivot_table(index="tf", columns="cond", values="iqr", aggfunc="median"))
    piv["ratio"] = piv.relaxed / piv.frozen
    assert (piv.ratio > 1).all(), "claim 'relaxed > frozen everywhere' no longer holds"

    pilots = [p.strip() for p in a.pilots.split(",")]
    fig, axes = plt.subplots(1, len(pilots), figsize=(6.6 * len(pilots), 5.6))
    axes = np.atleast_1d(axes)

    for ax, tf in zip(axes, pilots):
        g = m[m.tf == tf]
        for cond, col, band, _lab in ARMS:
            gg = g[g.cond == cond].sort_values("position")
            if gg.empty:
                continue
            if band is not None:
                ax.fill_between(gg.position, gg.q25, gg.q75, color=band,
                                alpha=0.55, lw=0, zorder=2)
            ax.plot(gg.position, gg["median"], color=col, lw=2.2,
                    ls="--" if cond == "crystal" else "-",
                    alpha=0.95, zorder=4, solid_capstyle="round")
        r = piv.loc[tf, "ratio"]
        ax.set_title(f"{LABEL.get(tf, tf)}\nrelaxed band {r:.1f}× wider than frozen",
                     loc="left", fontsize=FS["panel"], pad=9)
        ax.set_xlabel("base-pair position", fontsize=FS["ax"])
        ax.tick_params(labelsize=FS["tick"])
        ax.grid(axis="y", color="#ECECEC", lw=0.7, zorder=0)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("minor groove width (Å)", fontsize=FS["ax"])

    handles = [Line2D([], [], color=GREY, lw=2.2, ls="--", label="crystal (1 structure)"),
               Patch(facecolor=TEAL_R[0], alpha=0.55, label="frozen ensemble (median, q25–q75)"),
               Patch(facecolor=GREEN_R[0], alpha=0.55, label="relaxed ensemble (median, q25–q75)")]
    # legend on its own band under the title so the two cannot collide
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.008, 0.932),
               fontsize=FS["legend"], frameon=False, ncol=3)

    fig.suptitle("Relaxing the DNA widens the local groove fluctuation in every pilot",
                 fontsize=FS["title"], x=0.008, ha="left", y=0.988)

    rng = ", ".join(f"{t} {piv.loc[t,'ratio']:.1f}×" for t in piv.sort_values("ratio").index)
    nst = m[m.cond != "crystal"].n_states
    note = (
        "Per-position minor groove width from pyCurves (pycurves_perposition.csv); band is q25–q75 across "
        f"ensemble states (n = {int(nst.min())}–{int(nst.max())} per position), line is the median. The crystal "
        "is a single structure, so it has no band. These two pilots BRACKET the effect — they are the "
        "strongest and weakest of the six with pyCurves per-position output; all six ratios, relaxed/frozen "
        f"median IQR: {rng}. Positions are kept only where BOTH arms reach {a.min_states} states "
        f"({dropped} of {len(ens)} ensemble positions dropped): pyCurves leaves some positions resting on a "
        "handful of states, and a quartile band over 2 points is not a distribution. NOT shown, and why: AF3 (its per-position pyCurves output is absent from this "
        "clone, so the original 12-panel figure's AF3 line cannot be rebuilt here) and BioEmu2 (groove width "
        "has not been computed on those frames — the committed BioEmu2 table holds C1′–C1′ distance, a "
        "different quantity, and mixing the two definitions on one axis would be wrong). dux4, present in the "
        "original, is a retired pilot and is excluded."
    )
    fig.text(0.008, 0.012, textwrap.fill(note, max(80, int(185 / k))),
             fontsize=FS["note"], color="#444444", va="bottom")

    fig.tight_layout(rect=[0, 0.275, 1, 0.885])
    os.makedirs(FIGS, exist_ok=True)
    out = os.path.join(FIGS, "S1_mgw_two_panel.png")
    fig.savefig(out, dpi=200)
    print("wrote", out)
    print(piv.round(3).to_string())


if __name__ == "__main__":
    main()
