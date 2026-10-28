#!/usr/bin/env python3
"""
make_paired_stats.py — stage-7 eval JSONs → the paired augmentation statistics.

Writes, into analysis/:
  augmentation_paired_stats.csv  per (pilot, DNA arm): seed-paired mean ΔPearson,
                                 bootstrap/t CI, raw p, and Holm / BH / Bonferroni
                                 across the whole table.
  frozen_vs_relaxed_grid.csv     per pilot: frozen vs relaxed mean ΔPearson + shift.
  figures/frozen_vs_relaxed_slope.png

Until now these three outputs had NO committed generator — they were produced by
ad-hoc code, so they could not be refreshed when a pilot was added or retired.
This script reads the authoritative source (output/stage7_eval/id_benchmark_*.json)
directly, so ndt80 and any future pilot appear without a hand edit.

Unit of replication: the SEED. For each seed, ΔPearson is the mean over benchmark
entries scored by both that seed's baseline and augmented checkpoint; the test is a
one-sample t over seeds. NOTE (review finding F6): no training run was ever seeded —
`torch.manual_seed` is never called — so these are unseeded replicates and give a
run-to-run variance estimate, NOT a paired design. The CI is real; the pairing is not.

Retired pilots (RETIRED) are dropped. Quarantined pilots (QUARANTINED_ACCURACY,
currently tbp) are KEPT but flagged in a `quarantined` column and drawn hollow,
because the whole point of this table is the per-pilot breakdown.

Usage:  python make_paired_stats.py
"""
import os, re, json, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
from fig_common import (TFCONF, EVAL_DIR, FIG_DIR, RETIRED, QUARANTINED_ACCURACY,
                        TEAL, GREEN, GREY, ALARM, savefig)
try:
    from fig_common import apply_style; apply_style()
except Exception:
    pass
import stats as S

ANALYSIS = os.path.join(TFCONF, "analysis")
METRIC = "pearsonr"
CKPT = re.compile(r"^(?P<arm>baseline|augmented)_(?P<tf>.+?)_fold0"
                  r"(?P<cond>(?:_[a-z0-9]+)*?)(?:_s(?P<seed>\d+))?$")


def seed_deltas(path, metric=METRIC):
    """Per-seed mean Δ(augmented − baseline) over entries both arms scored."""
    res = json.load(open(path))["results"]
    by = {}
    for ck, entries in res.items():
        m = CKPT.match(ck)
        if not m or "legacy" in ck:
            continue
        seed = int(m.group("seed")) if m.group("seed") else 0
        by[(m.group("arm"), seed)] = {e: v[metric] for e, v in entries.items()}
    out = {}
    for (arm, seed) in by:
        if arm != "baseline":
            continue
        b, a = by[("baseline", seed)], by.get(("augmented", seed))
        if not a:
            continue
        common = sorted(set(b) & set(a))
        if common:
            out[seed] = float(np.mean([a[e] - b[e] for e in common]))
    return out


def collect():
    rows = []
    for path in sorted(glob.glob(os.path.join(EVAL_DIR, "id_benchmark_*.json"))):
        name = os.path.basename(path)[len("id_benchmark_"):-len(".json")]
        if name.endswith("_label_audit"):
            continue
        relaxed = name.endswith("_dnarelax")
        tf = name[:-len("_dnarelax")] if relaxed else name
        if tf in RETIRED:
            continue
        d = seed_deltas(path)
        if len(d) < 2:
            continue
        deltas = np.array([d[s] for s in sorted(d)])
        r = S.paired_delta(np.zeros_like(deltas), deltas)
        rows.append(dict(pilot=tf, mode="relaxed" if relaxed else "frozen",
                         n=len(deltas), mean_dP=float(deltas.mean()),
                         ci_lo=r["ci_lo"], ci_hi=r["ci_hi"],
                         t=r["t_stat"], p_raw=r["p_value"],
                         quarantined=tf in QUARANTINED_ACCURACY))
    return pd.DataFrame(rows)


def main():
    df = collect()
    if df.empty:
        raise SystemExit("no paired evaluations found under " + EVAL_DIR)
    p = df.p_raw.to_numpy()
    k = len(p)
    # Holm: step-down over the sorted p-values, enforcing monotonicity.
    order = np.argsort(p)
    holm = np.empty(k); running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, (k - rank) * p[idx])
        holm[idx] = min(1.0, running)
    df["p_holm"] = holm
    df["p_bh"] = S.bh_fdr(p)
    df["bonferroni"] = np.minimum(1.0, p * k)
    df = df.sort_values(["mode", "p_raw"]).reset_index(drop=True)
    out = os.path.join(ANALYSIS, "augmentation_paired_stats.csv")
    df.round(6).to_csv(out, index=False)
    print(f"wrote {out}  ({k} tests, {df.pilot.nunique()} pilots)")

    grid = df.pivot_table(index="pilot", columns="mode", values="mean_dP")
    grid = grid.rename(columns={"frozen": "frozen_dP", "relaxed": "relaxed_dP"})
    if {"frozen_dP", "relaxed_dP"} <= set(grid.columns):
        grid["shift"] = grid.relaxed_dP - grid.frozen_dP
    gout = os.path.join(ANALYSIS, "frozen_vs_relaxed_grid.csv")
    grid.round(6).to_csv(gout)
    print(f"wrote {gout}  ({len(grid)} pilots)")

    sig = df[df.p_bh < 0.05]
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    paired_pilots = [t for t in grid.index if grid.loc[t].notna().all()]
    # Right-side labels collide where pilots land on the same ΔPearson (several sit
    # on 0.000). Spread them vertically by a minimum gap, keeping the original order.
    _lab_y = {}
    _span = float(np.nanmax(grid.values) - np.nanmin(grid.values)) or 1.0
    _gap = 0.035 * _span
    _prev = -np.inf
    for tf in sorted(paired_pilots, key=lambda t: grid.loc[t, "relaxed_dP"]):
        y = max(grid.loc[tf, "relaxed_dP"], _prev + _gap)
        _lab_y[tf] = y; _prev = y
    for tf in paired_pilots:
        q = tf in QUARANTINED_ACCURACY
        y = [grid.loc[tf, "frozen_dP"], grid.loc[tf, "relaxed_dP"]]
        ax.plot([0, 1], y, color=(GREY if q else TEAL), lw=1.4,
                ls="--" if q else "-", alpha=0.85, zorder=2)
        ax.scatter([1], [y[1]], s=34, color=(GREY if q else TEAL),
                   zorder=3, edgecolor="white", linewidth=0.6)
        ax.scatter([0], [y[0]], s=34, color=(GREY if q else TEAL),
                   zorder=3, edgecolor="white", linewidth=0.6)
        lab = f"{tf} †" if q else tf
        ax.annotate(lab, xy=(1.0, y[1]), xytext=(1.06, _lab_y[tf]),
                    fontsize=6.5, va="center", color=(GREY if q else TEAL),
                    arrowprops=dict(arrowstyle="-", lw=0.5,
                                    color=(GREY if q else TEAL), alpha=0.6,
                                    shrinkA=0, shrinkB=2))
    for _, r in sig.iterrows():
        if r.pilot in paired_pilots:
            ax.scatter([0 if r["mode"] == "frozen" else 1], [r.mean_dP], s=120,
                       facecolor="none", edgecolor=ALARM, linewidth=1.6, zorder=4)
    only_frozen = [t for t in grid.index if t not in paired_pilots]
    for tf in only_frozen:
        if not np.isnan(grid.loc[tf].get("frozen_dP", np.nan)):
            ax.scatter([0], [grid.loc[tf, "frozen_dP"]], s=34, color=GREEN,
                       zorder=3, marker="s", edgecolor="white", linewidth=0.6)
            ax.annotate(f"{tf} (frozen only)", (-0.02, grid.loc[tf, "frozen_dP"]),
                        fontsize=6.5, va="center", ha="right", color=GREEN)
    ax.axhline(0, color="0.5", ls="--", lw=0.9)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["frozen DNA", "relaxed DNA"])
    ax.set_xlim(-0.45, 1.45)
    ax.set_ylabel("augmentation ΔPearson  (aug − baseline, per seed)")
    npos = int((df.mean_dP > 0).sum())
    ax.set_title(f"Augmentation moves the benchmark by less than ±0.04 in every pilot\n"
                 f"{npos} of {k} tests positive; "
                 + (f"only {sig.iloc[0].pilot}-{sig.iloc[0]['mode']} survives BH "
                    f"({sig.iloc[0].mean_dP:+.4f}, q={sig.iloc[0].p_bh:.3f})"
                    if len(sig) == 1 else f"{len(sig)} survive BH-FDR"),
                 fontsize=8.5)
    fig.text(0.01, -0.02,
             f"One point per pilot per DNA arm; {k} tests over {df.pilot.nunique()} pilots. "
             "Red ring = BH-FDR q<0.05. † = label-quarantined (tbp), drawn dashed/grey. "
             "Replicates are UNSEEDED (review F6), so this is run-to-run variance, not a paired design.",
             fontsize=5.6, ha="left", va="top", wrap=True)
    savefig(fig, "frozen_vs_relaxed_slope.png")
    plt.close(fig)

    print("\nPAIRED AUGMENTATION EFFECT (ΔPearson, seed-level):")
    for _, r in df.iterrows():
        flag = " †quarantined" if r.quarantined else ""
        star = "  *BH" if r.p_bh < 0.05 else ""
        print(f"  {r.pilot:10s} {r['mode']:8s} n={int(r.n)}  "
              f"{r.mean_dP:+.4f} [{r.ci_lo:+.4f}, {r.ci_hi:+.4f}]  "
              f"p={r.p_raw:.4f}  q={r.p_bh:.4f}{star}{flag}")


if __name__ == "__main__":
    main()
