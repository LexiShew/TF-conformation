#!/usr/bin/env python3
"""BioEmu1- vs BioEmu2-sourced augmentation, 5 paired seeds per source.

Both sources ran through IDENTICAL Stages 4-7 via the CONF_SRC dimension
(lib/common.sh), so the only difference is where the augmenting conformations
came from:

  bioemu1  Stage 1-2 BioEmu + HPacker + redock, then Stage 3 minimization
  bioemu2  BioEmu2 complex sampling, gated raw (raw frames clear the fnat gate
           at 91-100% for these pilots, so Stage 3 is skipped)

Two questions, both answered with analysis/common/stats.py paired_delta, which is
the project's one correct implementation (t-distribution p-values, BH step-up,
per-call bootstrap seeding - see its docstring for the bugs it replaces):

  Q1  Within each source, does augmentation help?
      Paired over SEEDS: baseline_sN and augmented_sN share random_seed=N, hence
      parameter init and shuffle order, so they are a matched pair. n = 5.

  Q2  Does BioEmu2-sourced augmentation differ from BioEmu1-sourced?
      The per-seed deltas are themselves paired ACROSS sources by seed index
      (seed N means the same init in both), so this is a difference-of-
      differences over the same 5 seeds. n = 5.

Why the seed and not the benchmark entry is the unit
----------------------------------------------------
Entries are per-CHAIN, so several chains of one crystal are several entries but
one structure; treating entries as independent is pseudoreplication (stats.py
effective_n, docs/retired_pilots.md). Averaging over entries to a per-seed mean
first makes the replicate a training run, which is what actually varies between
the arms. n_entries and n_structures are still reported for context.

n = 5 is small. p-values are reported with BH-FDR across the 9 pilots and should
be read as ranking evidence, not as a decision rule.

The unsuffixed default-seed checkpoints (seed 42) are EXCLUDED here so both
sources contribute matched seed indices s1..s5; they are reported separately as
dP_*_default for continuity with the earlier single-seed table.

Outputs (theme-local, per analysis/docs/LAYOUT.md):
  data/bioemu2_vs_bioemu1_seedpaired.csv
  data/bioemu2_vs_bioemu1_perseed.csv
  figures/B1_source_augmentation_effect.png
"""
import json
import os
import sys

import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HERE, "..", "..", "common"))
from fig_common import EVAL_DIR  # noqa: E402
from stats import paired_delta, bh_fdr, effective_n, describe_paired  # noqa: E402

DATA = os.path.join(_HERE, "data")
FIGS = os.path.join(_HERE, "figures")
PILOTS = ["ets1", "egr1", "engrailed", "foxa", "lef1", "csl", "err", "nfat", "runx"]
METRIC = "pearsonr"
SEEDS = [1, 2, 3, 4, 5]
BE1_COLOR, BE2_COLOR = "#2E7FA8", "#D98BA5"


def ckpt(res, arm, pilot, cond, seed=None):
    sfx = f"_s{seed}" if seed is not None else ""
    return res.get(f"{arm}_{pilot}_fold0{cond}{sfx}")


def arm_mean(res, arm, pilot, cond, seed, entries):
    """Mean METRIC over `entries` for one checkpoint, or None if absent."""
    c = ckpt(res, arm, pilot, cond, seed)
    if c is None:
        return None
    vals = [c[e][METRIC] for e in entries if METRIC in c.get(e, {})]
    return float(np.mean(vals)) if vals else None


def main():
    rows, per_seed = [], []
    for tf in PILOTS:
        p1 = os.path.join(EVAL_DIR, f"id_benchmark_{tf}.json")
        p2 = os.path.join(EVAL_DIR, f"id_benchmark_{tf}_be2.json")
        if not (os.path.exists(p1) and os.path.exists(p2)):
            print(f"  {tf:11s} SKIP (missing an eval JSON)")
            continue
        r1 = json.load(open(p1))["results"]
        r2 = json.load(open(p2))["results"]

        # entry set common to every checkpoint used, so all arms/seeds/sources
        # are scored on identical entries
        sets = []
        for res, cond in ((r1, ""), (r2, "_be2")):
            for arm in ("baseline", "augmented"):
                for s in SEEDS:
                    c = ckpt(res, arm, tf, cond, s)
                    if c is not None:
                        sets.append(set(c))
        if not sets:
            print(f"  {tf:11s} SKIP (no seeded checkpoints)")
            continue
        entries = sorted(set.intersection(*sets))
        n_entries, n_struct = effective_n(entries)

        # per-seed arm means
        series = {}
        for tag, res, cond in (("be1", r1, ""), ("be2", r2, "_be2")):
            base = [arm_mean(res, "baseline", tf, cond, s, entries) for s in SEEDS]
            aug = [arm_mean(res, "augmented", tf, cond, s, entries) for s in SEEDS]
            series[tag] = (base, aug)
            for s, b, a in zip(SEEDS, base, aug):
                if b is not None and a is not None:
                    per_seed.append(dict(pilot=tf, source=tag, seed=s,
                                         baseline=b, augmented=a, dP=a - b))

        # Q1: augmentation effect within each source, paired over seeds
        q1 = {t: paired_delta(series[t][0], series[t][1]) for t in ("be1", "be2")}
        # Q2: difference of the per-seed deltas, paired across sources BY SEED
        # INDEX. Keyed by seed rather than zipped positionally: BioEmu1 is
        # missing a seed for some pilots (lef1, nfat have 4), and a positional
        # zip would either misalign seeds or, on a length mismatch, silently
        # drop the whole pilot. Intersecting seed keys compares the seeds both
        # sources actually have, and n_seeds records how many that was.
        dd = {}
        for tag in ("be1", "be2"):
            base, aug = series[tag]
            dd[tag] = {s: a - b for s, b, a in zip(SEEDS, base, aug)
                       if b is not None and a is not None}
        shared = sorted(set(dd["be1"]) & set(dd["be2"]))
        d1 = [dd["be1"][s] for s in shared]
        d2 = [dd["be2"][s] for s in shared]
        q2 = paired_delta(d1, d2)

        # the earlier single-seed (default, seed 42) numbers, for continuity
        defaults = {}
        for tag, res, cond in (("be1", r1, ""), ("be2", r2, "_be2")):
            b = arm_mean(res, "baseline", tf, cond, None, entries)
            a = arm_mean(res, "augmented", tf, cond, None, entries)
            defaults[tag] = (a - b) if (a is not None and b is not None) else np.nan

        rows.append(dict(
            pilot=tf, n_entries=n_entries, n_structures=n_struct,
            be1_dP=q1["be1"]["mean_delta"], be1_ci_lo=q1["be1"]["ci_lo"],
            be1_ci_hi=q1["be1"]["ci_hi"], be1_p=q1["be1"]["p_value"],
            be2_dP=q1["be2"]["mean_delta"], be2_ci_lo=q1["be2"]["ci_lo"],
            be2_ci_hi=q1["be2"]["ci_hi"], be2_p=q1["be2"]["p_value"],
            diff_dP=q2["mean_delta"], diff_ci_lo=q2["ci_lo"],
            diff_ci_hi=q2["ci_hi"], diff_p=q2["p_value"], diff_dz=q2["cohens_dz"],
            n_seeds=q2["n_pairs"],
            dP_be1_default=defaults["be1"], dP_be2_default=defaults["be2"],
        ))
        print(f"  {tf:11s} entries={n_entries} ({n_struct} struct)")
        print("      " + describe_paired(q1["be1"], n_struct=None, label="be1 aug effect"))
        print("      " + describe_paired(q1["be2"], n_struct=None, label="be2 aug effect"))
        print("      " + describe_paired(q2, n_struct=None, label="be2 - be1       "))

    if not rows:
        print("nothing to compare")
        return
    df = pd.DataFrame(rows)
    # BH-FDR across pilots on the source-difference test
    # BH-FDR: the source-difference test across pilots, and the within-source
    # augmentation tests across all 18 (9 pilots x 2 sources) together, since
    # they are one family of questions asked of the same benchmark.
    df["diff_q"] = bh_fdr(df["diff_p"].tolist())
    within = bh_fdr(df["be1_p"].tolist() + df["be2_p"].tolist())
    n = len(df)
    df["be1_q"] = within[:n]
    df["be2_q"] = within[n:]
    os.makedirs(DATA, exist_ok=True)
    df.to_csv(os.path.join(DATA, "bioemu2_vs_bioemu1_seedpaired.csv"), index=False)
    pd.DataFrame(per_seed).to_csv(
        os.path.join(DATA, "bioemu2_vs_bioemu1_perseed.csv"), index=False)
    plot(df)
    print()
    cols = ["pilot", "n_seeds", "be1_dP", "be1_q", "be2_dP", "be2_q",
            "diff_dP", "diff_ci_lo", "diff_ci_hi", "diff_p", "diff_q"]
    print(df[cols].round(4).to_string(index=False))


def plot(df):
    """B1 - augmentation effect by conformation source, 5 seeds each, with CIs."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    d = df.sort_values("diff_dP", ascending=False).reset_index(drop=True)
    x = np.arange(len(d))
    fig, ax = plt.subplots(figsize=(1.25 * len(d) + 3.0, 5.2))
    ax.axhline(0, color="0.35", lw=1.0, zorder=2)

    for off, tag, col, lab in ((-0.15, "be1", BE1_COLOR, "BioEmu 1 (docked + minimized)"),
                               (0.15, "be2", BE2_COLOR, "BioEmu2 (complex, unminimized)")):
        y = d[f"{tag}_dP"].values
        lo = d[f"{tag}_ci_lo"].values
        hi = d[f"{tag}_ci_hi"].values
        ax.errorbar(x + off, y, yerr=[y - lo, hi - y], fmt="o", ms=8, color=col,
                    ecolor=col, elinewidth=1.5, capsize=3.5, mec="white", mew=1.1,
                    zorder=4, label=lab)

    for i, r in d.iterrows():
        if r["diff_q"] < 0.1:
            top = max(r["be1_ci_hi"], r["be2_ci_hi"])
            ax.annotate(f"q={r['diff_q']:.2f}", (i, top + 0.006), ha="center",
                        va="bottom", fontsize=8.5, color="#7B4B6B", zorder=5)

    ax.set_xticks(x)
    ax.set_xticklabels([p.upper() if p != "engrailed" else "engrailed" for p in d["pilot"]],
                       fontsize=10)
    ax.set_ylabel(r"augmentation effect  $\Delta$Pearson  (augmented $-$ baseline)",
                  fontsize=11)
    ax.set_title("Augmentation effect by conformation source — 5 paired seeds each, "
                 "130-entry ID benchmark", fontsize=12, pad=11)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=BE1_COLOR, ms=8,
                              label="BioEmu 1 (docked + minimized)"),
                       Line2D([], [], marker="o", ls="", color=BE2_COLOR, ms=8,
                              label="BioEmu2 (complex, unminimized)")],
              frameon=False, fontsize=9.5, loc="lower left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color="0.9", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    fig.text(0.01, 0.034,
             "Points are the mean over 5 paired seeds; bars are 95% bootstrap CIs of that mean. "
             "Replicate = training run, not benchmark entry.",
             fontsize=7.8, color="0.3")
    fig.text(0.01, 0.010,
             "Both sources run through identical Stages 4-7 (lib/common.sh CONF_SRC). q = BH-FDR across the 9 "
             "pilots on the paired be2-minus-be1 test; shown only where q < 0.1.",
             fontsize=7.8, color="0.3")
    fig.tight_layout(rect=[0, 0.075, 1, 1])
    os.makedirs(FIGS, exist_ok=True)
    out = os.path.join(FIGS, "B1_source_augmentation_effect.png")
    fig.savefig(out, dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    main()
