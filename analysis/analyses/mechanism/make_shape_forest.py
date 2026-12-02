#!/usr/bin/env python3
"""B4 - every candidate shape descriptor against the own-family augmentation effect.

Why this exists. B3 answers the "does DNA shape predict the effect" question with
scatter plots of one or two axes, which (a) invites reading a rho off 9 points as
a predictor and (b) hides how many axes were tried. This shows ALL of them at
once, which is both the honest view and a more compact one.

What it shows, and the order matters:

  1. No single descriptor is a reliable predictor. 15 axes tested, exactly one
     reaches p < 0.05 (iface_mgwfl_relax, rho = -0.73) against 0.8 expected by
     chance at that count, and NOTHING survives BH-FDR across the 15 (min
     q = 0.37). Read alone, that axis is what multiplicity produces.

  2. The structure is in the SIGN, by descriptor class. Every DNA descriptor
     built from ensemble FLUCTUATION is negative (5 of 5, median rho = -0.35);
     every descriptor built from the STATIC crystal is >= -0.01 (6 of 6, median
     rho = +0.21). More conformational fluctuation goes with less augmentation
     benefit; static crystal geometry carries no sign at all.

CAVEAT, stated on the figure. The Mann-Whitney contrast between the dynamic and
static rho values (p = 0.0078) treats 15 correlation coefficients as independent
observations. They are not -- they are computed from overlapping descriptors on
the SAME 9 pilots. That number is descriptive of the split, not a test of it.

Roster: clean (fig_common.RETIRED | QUARANTINED_ACCURACY removed) because the
effect axis is an accuracy quantity. n = 9 pilots.

Reads   analysis/analyses/mechanism/data/selffam_vs_shape.csv
Writes  analysis/analyses/mechanism/figures/B4_shape_descriptor_forest.png
        analysis/analyses/mechanism/data/shape_descriptor_forest.csv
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
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(BASE, "analysis", "common"))
sys.path.insert(0, BASE)
from fig_common import RETIRED, QUARANTINED_ACCURACY   # noqa: E402
from stats import bh_fdr                                # noqa: E402
from palette import GREY, TEAL, AF3, ALARM              # noqa: E402

DATA = os.path.join(HERE, "data")
FIGS = os.path.join(HERE, "figures")

# (column, printed label, class)
AXES = [
    ("iface_mgwfl_relax", "interface MGW fluctuation · relaxed", "dynamic DNA"),
    ("iface_mgwfl_froz",  "interface MGW fluctuation · frozen",  "dynamic DNA"),
    ("mgwfl_relax",       "duplex MGW fluctuation · relaxed",    "dynamic DNA"),
    ("mgwfl_froz",        "duplex MGW fluctuation · frozen",     "dynamic DNA"),
    ("froz_bend_iqr",     "ensemble bend IQR · frozen",          "dynamic DNA"),
    ("cry_bend_uu",       "crystal bend",                        "static DNA"),
    ("bend_dev",          "crystal bend deviation from B",       "static DNA"),
    ("cry_minor_w",       "crystal minor-groove width",          "static DNA"),
    ("groove_dev",        "crystal groove deviation from B",     "static DNA"),
    ("cry_shortening",    "crystal duplex shortening",           "static DNA"),
    ("induced_fit_index", "induced-fit index",                   "static DNA"),
    ("rmsf_mean",         "ensemble RMSF",                       "protein"),
    ("spread",            "free-state ensemble spread",          "protein"),
    ("d_min",             "reachability d_min",                  "protein"),
    ("conf_selection_index", "conformational-selection index",   "protein"),
]
CLS_COLOR = {"dynamic DNA": TEAL, "static DNA": GREY, "protein": AF3}
EFFECT = "selffam_dP_mean"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=5000)
    ap.add_argument("--orient", default="v", choices=["v", "h"],
                    help="v = descriptors on x (default), h = descriptors on y")
    ap.add_argument("--font-scale", type=float, default=1.2, dest="font_scale")
    a = ap.parse_args()
    k = a.font_scale
    FS = {"title": 12.5 * k, "ax": 9.5 * k, "tick": 8.2 * k,
          "cls": 8.6 * k, "note": 6.6 * k, "ann": 7.4 * k}

    d = pd.read_csv(os.path.join(DATA, "selffam_vs_shape.csv"))
    clean = d[~d.tf.isin(RETIRED | QUARANTINED_ACCURACY)]
    rng = np.random.default_rng(0)

    rows = []
    for col, lab, cls in AXES:
        s = clean.dropna(subset=[col, EFFECT])
        x, y = s[col].to_numpy(), s[EFFECT].to_numpy()
        rho, p = stats.spearmanr(x, y)
        loo = [stats.spearmanr(np.delete(x, i), np.delete(y, i)).statistic
               for i in range(len(x))]
        bs = []
        for _ in range(a.boot):
            j = rng.integers(0, len(x), len(x))
            if len(np.unique(x[j])) < 3:
                continue
            v = stats.spearmanr(x[j], y[j]).statistic
            if np.isfinite(v):
                bs.append(v)
        rows.append(dict(axis=col, label=lab, cls=cls, n=len(s), rho=rho, p=p,
                         ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5),
                         loo_min=min(loo), loo_max=max(loo)))
    R = pd.DataFrame(rows)
    R["q"] = bh_fdr(R.p.to_numpy())
    R = R.sort_values(["cls", "rho"])
    R.round(4).to_csv(os.path.join(DATA, "shape_descriptor_forest.csv"), index=False)

    # layout: grouped by class, a blank slot between classes
    pos, lab, col, rowmeta, t = [], [], [], [], 0.0
    bands = {}
    for cls in ["dynamic DNA", "static DNA", "protein"]:
        sub = R[R.cls == cls]
        first = t
        for _, r in sub.iterrows():
            pos.append(t); lab.append(r.label); col.append(CLS_COLOR[cls])
            rowmeta.append(r); t += 1.0
        bands[cls] = (first - 0.5, t - 0.5)
        t += 0.9

    vert = a.orient == "v"
    if vert:
        fig, ax = plt.subplots(figsize=(0.62 * len(pos) + 2.6, 8.0))
    else:
        fig, ax = plt.subplots(figsize=(11.6, 0.42 * len(pos) + 3.6))

    # faint band behind each class so the grouping survives without a left margin
    for cls, (lo, hi) in bands.items():
        if vert:
            ax.axvspan(lo, hi, color=CLS_COLOR[cls], alpha=0.05, zorder=0)
        else:
            ax.axhspan(lo, hi, color=CLS_COLOR[cls], alpha=0.05, zorder=0)

    zero = ax.axhline if vert else ax.axvline
    zero(0, color=ALARM, lw=1.1, ls="--", alpha=0.85, zorder=1)

    for pp, r, c in zip(pos, rowmeta, col):
        if vert:
            ax.plot([pp, pp], [r.loo_min, r.loo_max], color=c, lw=6.0, alpha=0.22,
                    solid_capstyle="butt", zorder=2)
            ax.plot([pp, pp], [r.ci_lo, r.ci_hi], color=c, lw=1.6, alpha=0.85, zorder=3)
            for e in (r.ci_lo, r.ci_hi):
                ax.plot([pp - .18, pp + .18], [e, e], color=c, lw=1.3, zorder=3)
            ax.scatter([pp], [r.rho], s=54, color=c, zorder=5,
                       edgecolor="white", linewidth=0.9)
            ax.text(pp, 1.06, "%+.2f" % r.rho, fontsize=FS["ann"], color=c,
                    ha="center", va="bottom", fontweight="bold")
        else:
            ax.plot([r.loo_min, r.loo_max], [pp, pp], color=c, lw=5.0, alpha=0.22,
                    solid_capstyle="butt", zorder=2)
            ax.plot([r.ci_lo, r.ci_hi], [pp, pp], color=c, lw=1.6, alpha=0.85, zorder=3)
            for e in (r.ci_lo, r.ci_hi):
                ax.plot([e, e], [pp - .18, pp + .18], color=c, lw=1.3, zorder=3)
            ax.scatter([r.rho], [pp], s=52, color=c, zorder=5,
                       edgecolor="white", linewidth=0.9)
            ax.text(1.04, pp, "ρ %+.2f   p %.3f   q %.2f" % (r.rho, r.p, r.q),
                    fontsize=FS["ann"], color="0.35", va="center", ha="left")

    efflab = ("Spearman ρ  vs own-family effect" if a.orient == "v"
              else "Spearman ρ  against the own-family augmentation effect  (n = 9 pilots)")
    if vert:
        ax.set_xticks(pos); ax.set_xticklabels(lab, fontsize=FS["tick"],
                                               rotation=38, ha="right")
        ax.set_ylabel(efflab, fontsize=FS["ax"])
        ax.set_ylim(-1.12, 1.52)
        ax.set_xlim(-0.8, max(pos) + 0.8)
        ax.grid(axis="y", color="#EFEFEF", lw=0.7, zorder=0)
        for cls, (lo, hi) in bands.items():
            ax.text((lo + hi) / 2, 1.30, cls.upper(), fontsize=FS["cls"],
                    color=CLS_COLOR[cls], fontweight="bold", ha="center", va="bottom")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    else:
        ax.set_yticks(pos); ax.set_yticklabels(lab, fontsize=FS["tick"])
        ax.invert_yaxis()
        ax.set_xlim(-1.05, 1.05)
        ax.set_xlabel(efflab, fontsize=FS["ax"])
        for cls, (lo, hi) in bands.items():
            ax.text(-1.0, lo - 0.25, cls.upper(), fontsize=FS["cls"],
                    color=CLS_COLOR[cls], fontweight="bold", va="center")
        ax.grid(axis="x", color="#EFEFEF", lw=0.7, zorder=0)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis="y", length=0)
    ax.set_axisbelow(True)

    nsig = int((R.p < 0.05).sum())
    fig.suptitle("No single DNA-shape descriptor predicts the augmentation effect —\n"
                 "but every fluctuation-based one is negative, and every static one is not",
                 x=0.008, ha="left", fontsize=FS["title"], y=0.995)

    dyn = R[R.cls == "dynamic DNA"].rho
    sta = R[R.cls == "static DNA"].rho
    mw = stats.mannwhitneyu(dyn, sta).pvalue
    note = (
        "Dot = Spearman ρ; thin bar = bootstrap 95%% CI (%d resamples); thick pale bar = range of ρ when each "
        "pilot is dropped in turn.\n"
        "Clean roster: tbp (accuracy-quarantined) and the retired pilots removed, leaving n = 9. "
        "%d of %d axes reach p < 0.05 against %.1f expected by chance at that count, and NOTHING survives "
        "BH-FDR across the 15 (min q = %.2f) — read alone, the top axis is what multiplicity produces.\n"
        "The structure is in the sign: all %d dynamic-DNA descriptors are negative (median ρ = %+.2f), all %d "
        "static-crystal descriptors are ≥ −0.01 (median ρ = %+.2f). More conformational fluctuation goes with "
        "less augmentation benefit.\n"
        "CAVEAT: the dynamic-vs-static contrast (Mann-Whitney p = %.4f) treats 15 ρ values as independent "
        "observations. They are not — overlapping descriptors on the same 9 pilots. It describes the split; "
        "it does not test it. Bold number above each descriptor is ρ; per-axis p and q are printed in data/shape_descriptor_forest.csv."
        % (a.boot, nsig, len(R), 0.05 * len(R), R.q.min(),
           len(dyn), dyn.median(), len(sta), sta.median(), mw)
    )
    _w = 118 if vert else 148
    wrapped = "\n".join(textwrap.fill(ln, _w) for ln in note.split("\n"))
    fig.text(0.008, 0.008, wrapped, fontsize=FS["note"], color="#444444", va="bottom")
    fig.tight_layout(rect=[0, 0.235 if vert else 0.155, 0.995, 0.925])
    os.makedirs(FIGS, exist_ok=True)
    out = os.path.join(FIGS, "B4_shape_descriptor_forest.png")
    fig.savefig(out, dpi=200)
    print("wrote", out)
    print(R[["label", "cls", "rho", "p", "q"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
