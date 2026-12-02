#!/usr/bin/env python3
"""M7 - per-pilot own-family accuracy and error, at the level of the training seed.

The 2026-08-26 M7 was committed as a PNG with NO generator anywhere in the repo,
so it could neither be reproduced nor corrected. This is that generator, and it
fixes two roster errors the original carried:

  * IRF was a row. IRF is a RETIRED pilot (fig_common.RETIRED).
  * TBP was a row. TBP's PWM/accuracy results are quarantined by the
    1TGH -> NDT80 motif mislabel (fig_common.QUARANTINED_ACCURACY), and M7 is an
    accuracy figure, so the row has to go. (TBP's STRUCTURAL metrics stay fine
    elsewhere -- the quarantine is label-scoped, not pilot-scoped.)

LEF1 is absent for a different and legitimate reason: it has no same-family
benchmark entries at all, so it has no own-family score to plot.

Why this is not a violin plot
-----------------------------
The unit of replication here is the training seed, and there are only 5-6 of them
per pilot per arm. A violin draws a kernel density, which over 5 points invents a
smooth distribution that the data cannot support and reads as far more evidence
than exists. Every seed is therefore drawn as its own point, with the mean and a
95% t-CI over seeds beside it. Nine dots you can count beat a shape you cannot.

Read with review finding F6
---------------------------
torch.manual_seed is never called in any of the 264 training runs, so the
"seeds" are unseeded repeats. The spread between them is an honest run-to-run
variance estimate, but baseline and augmented runs are NOT paired by seed and
must not be differenced seed-by-seed.

Reads   analysis/data/perseed_perentry.csv   (selffam column used as-is -- it is
        NOT reproducible from fig_common.family_of; csl, nfat and hsf disagree)
Writes  analysis/analyses/mechanism/figures/M7_perfamily_seedlevel_accuracy_error.png
        analysis/analyses/mechanism/data/M7_seedlevel_summary.csv
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(BASE, "analysis", "common"))
sys.path.insert(0, BASE)
from fig_common import RETIRED, QUARANTINED_ACCURACY, short_of   # noqa: E402
from palette import GREY, TEAL                                   # noqa: E402

FIGS = os.path.join(HERE, "figures")
DATA = os.path.join(HERE, "data")

ARMS = [("baseline", GREY, "baseline"), ("augmented", TEAL, "augmented")]
PANELS = [("m_pearsonr", "own-family Pearson r", "higher = better", False),
          ("m_mae",      "own-family MAE",       "lower = better",  True)]


def tci(v, conf=0.95):
    """mean and 95% t-CI half-width over seeds; nan half-width if n < 2"""
    v = np.asarray(v, float)
    if len(v) < 2:
        return (float(v.mean()) if len(v) else np.nan), np.nan
    h = stats.t.ppf(0.5 + conf / 2, len(v) - 1) * stats.sem(v)
    return float(v.mean()), float(h)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dna", default="frozen", choices=["frozen", "relax"])
    ap.add_argument("--font-scale", type=float, default=1.0, dest="font_scale")
    a = ap.parse_args()
    k = a.font_scale
    FS = {"title": 13.0 * k, "panel": 11.0 * k, "ax": 10.5 * k, "tick": 10.0 * k,
          "legend": 9.5 * k, "note": 7.4 * k, "n": 8.0 * k}

    d = pd.read_csv(os.path.join(BASE, "analysis", "data", "perseed_perentry.csv"))
    d = d[(d.dna == a.dna) & (d.selffam)]

    dropped = sorted(set(d.tf.unique()) & (RETIRED | QUARANTINED_ACCURACY))
    d = d[~d.tf.isin(RETIRED | QUARANTINED_ACCURACY)]

    # ONE score per (tf, arm, seed) BEFORE any statistic -- this is the step that
    # keeps benchmark entries from being treated as independent replicates.
    per_seed = (d.groupby(["tf", "arm", "seed"])[[p[0] for p in PANELS]]
                  .mean().reset_index())

    # order pilots by augmented Pearson, descending (left = best)
    order = (per_seed[per_seed.arm == "augmented"]
             .groupby("tf").m_pearsonr.mean().sort_values(ascending=False).index.tolist())

    rows = []
    for tf in order:
        for metric, _lab, _dirn, _lower in PANELS:
            for arm, _c, _l in ARMS:
                v = per_seed[(per_seed.tf == tf) & (per_seed.arm == arm)][metric].values
                m, h = tci(v)
                rows.append({"tf": tf, "metric": metric, "arm": arm,
                             "n_seeds": len(v), "mean": m, "ci95_half": h})
    summ = pd.DataFrame(rows)

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 6.4))
    x = np.arange(len(order))
    offs = {"baseline": -0.19, "augmented": +0.19}
    rng = np.random.default_rng(0)          # jitter only; never touches a statistic

    for ax, (metric, lab, dirn, _lower) in zip(axes, PANELS):
        for arm, col, _l in ARMS:
            for i, tf in enumerate(order):
                v = per_seed[(per_seed.tf == tf) & (per_seed.arm == arm)][metric].values
                xi = x[i] + offs[arm]
                # every seed, visible
                ax.scatter(xi + rng.uniform(-0.055, 0.055, len(v)), v, s=22,
                           color=col, alpha=0.40, edgecolor="none", zorder=3)
                m, h = tci(v)
                if np.isfinite(h):
                    ax.plot([xi, xi], [m - h, m + h], color=col, lw=2.0,
                            alpha=0.85, solid_capstyle="round", zorder=4)
                ax.plot([xi - 0.10, xi + 0.10], [m, m], color=col, lw=2.4,
                        alpha=0.95, zorder=5)
        ax.set_xticks(x)
        ax.set_xticklabels([t.upper() if t != "engrailed" else "engr" for t in order],
                           rotation=30, ha="right", fontsize=FS["tick"])
        ax.tick_params(axis="y", labelsize=FS["tick"])
        ax.set_ylabel(f"{lab}\n({dirn})", fontsize=FS["ax"])
        ax.grid(axis="y", color="#ECECEC", lw=0.7, zorder=0)
        ax.set_axisbelow(True)
        ax.set_xlim(-0.6, len(order) - 0.4)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    axes[0].set_title("a · Accuracy (Pearson)", loc="left", fontsize=FS["panel"], pad=8)
    axes[1].set_title("b · Error (MAE)", loc="left", fontsize=FS["panel"], pad=8)

    nseed = per_seed.groupby("tf").seed.nunique()

    # figure-level legend so it cannot sit on top of either panel's points
    handles = [mpatches.Patch(facecolor=c, alpha=0.65, edgecolor="none", label=l)
               for _s, c, l in ARMS]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.995, 0.995),
               fontsize=FS["legend"], frameon=False, ncol=2)

    fig.suptitle("Augmentation moves own-family accuracy by less than the spread "
                 "between training runs", fontsize=FS["title"], y=0.985, x=0.012, ha="left")

    note = (
        "Each pilot's own-family benchmark entries are averaged into ONE score per training seed (%s-DNA arm) "
        "BEFORE any statistic, so no error bar treats benchmark entries as independent. Small dots are the "
        "individual seeds (n = %d-%d per pilot per arm), the thick bar is the mean and the thin bar the 95%% "
        "t-CI over seeds. Deliberately NOT a violin: a kernel density over 5-6 points invents a distribution "
        "the data cannot support. Review finding F6 -- torch.manual_seed is never called in any of the 264 "
        "training runs, so seeds are unseeded repeats: the spread is an honest run-to-run variance estimate, "
        "but the arms are NOT paired by seed and must not be differenced seed-by-seed. "
        "Excluded: %s. LEF1 has no same-family benchmark entries at all."
        % (a.dna, nseed.min(), nseed.max(),
           ", ".join("%s (%s)" % (t.upper(), "retired" if t in RETIRED else "accuracy-quarantined")
                     for t in dropped) or "none")
    )
    import textwrap
    fig.text(0.012, 0.012, textwrap.fill(note, max(70, int(168 / k))),
             fontsize=FS["note"], color="#444444", va="bottom")

    fig.tight_layout(rect=[0, 0.145, 1, 0.945])
    os.makedirs(FIGS, exist_ok=True)
    os.makedirs(DATA, exist_ok=True)
    out = os.path.join(FIGS, "M7_perfamily_seedlevel_accuracy_error.png")
    fig.savefig(out, dpi=200)
    print("wrote", out)
    tp = os.path.join(DATA, "M7_seedlevel_summary.csv")
    summ.to_csv(tp, index=False)
    print("wrote", tp)
    print("pilots:", len(order), "| dropped:", dropped or "none")
    print(summ[summ.metric == "m_pearsonr"].to_string(index=False))


if __name__ == "__main__":
    main()
