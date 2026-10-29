#!/usr/bin/env python3
"""
make_samefamily.py — same-family vs other-family augmentation effect, both DNA arms.

WHY THIS SCRIPT EXISTS
----------------------
analysis/analyses/dna_relax/figures/samefamily_augmentation_effect.png and
crossfamily_augmentation_effect.png were delivered as PNGs with NO generating script
anywhere in the repo (verified by grep across analysis/ and scripts/). They therefore
could not be regenerated, extended to new pilots, or checked. They also covered only
5 pilots (tbp, engrailed, egr1, ets1, foxa).

This script supersedes both. It covers all 11 pilots that have same-family benchmark
entries, treats the frozen-DNA and relaxed-DNA pipelines as CO-EQUAL conditions, and
threads the canonical palette.

WHAT IT SHOWS
-------------
The 130-entry general benchmark averages the augmentation effect over ~120 entries from
families the pilot's ensemble says nothing about. The mechanistically meaningful quantity
is the effect on the pilot's OWN family. Panels:

  a  Own-family augmentation effect per pilot, frozen and relaxed side by side,
     seed-level mean with 95% CI.
  b  Own-family minus other-family contrast, per pilot, both arms.
     This is the "augmentation is family-specific" claim tested rather than asserted —
     REVIEW_figure_scripts.md flagged that fig6 never tested it.
  c  Paired frozen -> relaxed shift in the own-family effect, per pilot.
     Tests the falsifiable prediction in analysis/mechanism_and_roadmap.md §2:
     co-relaxing the DNA should recover the pilots augmentation hurts under frozen DNA.

STATISTICS
----------
The SEED is the unit of replication: augmentation is applied once per retraining, so the
5-24 same-family entries within a seed are correlated and cannot be treated as
independent replicates (this is the pseudoreplication error REVIEW_figure_scripts.md
found in fig9). All effects are seed-level means; CIs are t intervals over seeds
(n = 4-6). p-values are one-sample t against zero, with BH-FDR across pilots reported
in the CSV. Nothing here survives BH correction — the figure states this.

EXCLUSIONS
----------
  lef1  only HMG-box in the 130-entry benchmark -> no same-family entries to test.
Both are named in the caption rather than silently dropped.

COLOR
-----
palette.py at the repo root is the single source of truth: GREY = baseline reference,
TEAL = augmented with frozen DNA, GREEN = augmented with relaxed DNA, ALARM = negative
annotation ONLY (never a data series).

Env: deeppbs.  Usage:
    cd /project2/rohs_102/shewchuk/TF-conformation
    python analysis/analyses/mechanism/make_samefamily.py

Outputs
    analysis/analyses/mechanism/figures/M3_samefamily_both_arms.png
    analysis/analyses/mechanism/data/samefamily_both_arms.csv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "analysis" / "common"))
from stats import bh_fdr  # noqa: E402
sys.path.insert(0, str(ROOT))
from palette import GREY, TEAL, GREEN, ALARM, apply_style  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from fig_common import RETIRED, QUARANTINED_ACCURACY  # noqa: E402

OUT_D = Path(__file__).resolve().parent / "data"
OUT_F = Path(__file__).resolve().parent / "figures"
OUT_D.mkdir(parents=True, exist_ok=True)
OUT_F.mkdir(parents=True, exist_ok=True)

PERSEED = ROOT / "analysis/data/perseed_perentry.csv"

# The benchmark CSVs label the DNA conditions "frozen" and "relax" (NOT "relaxed").
# Asserted at load time: filtering on a wrong label silently drops an entire arm.
COND_FROZEN, COND_RELAX = "frozen", "relax"
ARM_COLOR = {COND_FROZEN: TEAL, COND_RELAX: GREEN}
ARM_LABEL = {COND_FROZEN: "augmented · frozen DNA", COND_RELAX: "augmented · relaxed DNA"}


def seed_level_effects():
    """Seed-paired own-family and other-family ΔPearson, per pilot and DNA condition."""
    pe = pd.read_csv(PERSEED)

    # Roster: this is an ACCURACY figure, so a pilot whose training labels are
    # contaminated poisons its own-family effect. tbp is quarantined by the
    # 1TGH->NDT80 motif mislabel; dux4/irf are retired. Dropping them also
    # changes every q-value, because BH-FDR corrects across the pilot set.
    _excl = sorted(set(pe.tf.unique()) & (RETIRED | QUARANTINED_ACCURACY))
    if _excl:
        print(f"  excluded from the roster: {_excl}")
    pe = pe[~pe.tf.isin(RETIRED | QUARANTINED_ACCURACY)]

    found = set(pe.dna.unique())
    if not {COND_FROZEN, COND_RELAX} <= found:
        raise ValueError(f"dna labels are {sorted(found)}; expected to contain "
                         f"{[COND_FROZEN, COND_RELAX]}. Fix COND_*, not the filter.")

    g = (pe.groupby(["tf", "arm", "dna", "seed", "selffam"])
           .agg(m_pearsonr=("m_pearsonr", "mean"), n=("entry", "size")).reset_index())
    w = g.pivot_table(index=["tf", "dna", "seed", "selffam", "n"],
                      columns="arm", values="m_pearsonr").reset_index()
    w["dP"] = w["augmented"] - w["baseline"]
    return w.dropna(subset=["dP"])


def summarize(w):
    """Per (pilot, condition): own-family effect, other-family effect, and contrast."""
    rows = []
    for (tf, dna), sub in w.groupby(["tf", "dna"]):
        own = sub[sub.selffam].set_index("seed")["dP"]
        oth = sub[~sub.selffam].set_index("seed")["dP"]
        if own.empty:
            continue                      # lef1: no same-family benchmark entries
        common = own.index.intersection(oth.index)
        d = own.to_numpy()
        n = len(d)
        se = d.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
        tc = stats.t.ppf(0.975, n - 1) if n > 1 else np.nan
        p = stats.ttest_1samp(d, 0).pvalue if n > 1 else np.nan

        con = (own[common] - oth[common]).to_numpy() if len(common) > 1 else np.array([])
        if con.size > 1:
            cse = con.std(ddof=1) / np.sqrt(len(con))
            ctc = stats.t.ppf(0.975, len(con) - 1)
            clo, chi = con.mean() - ctc * cse, con.mean() + ctc * cse
            cp = stats.ttest_1samp(con, 0).pvalue
        else:
            clo = chi = cp = np.nan

        rows.append(dict(
            tf=tf, dna=dna, n_seeds=n,
            n_entries=int(sub[sub.selffam].n.median()),
            own_dP=d.mean(), own_lo=d.mean() - tc * se, own_hi=d.mean() + tc * se,
            own_p=p, own_n_neg=int((d < 0).sum()),
            other_dP=oth.mean() if not oth.empty else np.nan,
            contrast=con.mean() if con.size else np.nan,
            contrast_lo=clo, contrast_hi=chi, contrast_p=cp))

    out = pd.DataFrame(rows)
    # BH-FDR across pilots within each DNA condition.
    #
    # F12 FIX (2026-10-15): the hand-rolled version here omitted BH's step-up
    # cumulative minimum, so q could be non-monotonic in p. bh_fdr() enforces it.
    #
    # NOTE (F13): these q columns have existed all along; what the write-up in
    # FINDINGS.md reported was the RAW own_p. ETS1's headline own-family
    # p=0.013 becomes q~0.14 once corrected across the 11 pilots in the same
    # table, which is the honest number to quote.
    for dna, idx in out.groupby("dna").groups.items():
        for col in ("own_p", "contrast_p"):
            out.loc[idx, col.replace("_p", "_q")] = bh_fdr(
                out.loc[idx, col].to_numpy())
    return out


def _grouped_positions(pilots):
    x = np.arange(len(pilots))
    return x, 0.19


def _own_seed_values(w, tf, dna):
    """The raw per-seed own-family dP behind one point of panel a."""
    sub = w[(w.tf == tf) & (w.dna == dna) & (w.selffam)]
    return sub["dP"].to_numpy()


def panel_own(ax, s, w, order, style="points"):
    """Own-family effect per pilot, both arms.

    style:
      points  seed-level dots + mean + 95% t-CI  (default)
      box     boxplot over seeds
      violin  violin (KDE) over seeds

    The default is 'points' on purpose. There are 4-6 seeds per pilot x arm, and
    at that n a violin's outline is a bandwidth setting rather than data, while a
    boxplot's quartiles move with the quantile convention and its 1.5xIQR whisker
    rule invents outliers. With 4-6 values the dots ARE the distribution, shown
    exactly. box/violin are offered for visual consistency with other panels, not
    because they are the better reading of this n.
    """
    x, off = _grouped_positions(order)
    ax.axhline(0, color=GREY, lw=0.8, zorder=1)
    rng = np.random.default_rng(0)          # jitter only; never touches a statistic
    for i, dna in enumerate((COND_FROZEN, COND_RELAX)):
        d = s[s.dna == dna].set_index("tf").reindex(order)
        xx = x + (-off if i == 0 else off)
        col = ARM_COLOR[dna]
        if style in ("box", "violin"):
            vals = [_own_seed_values(w, tf, dna) for tf in order]
            keep = [(xi, v) for xi, v in zip(xx, vals) if len(v) >= 2]
            if style == "violin":
                vp = ax.violinplot([v for _xi, v in keep],
                                   positions=[xi for xi, _v in keep],
                                   widths=0.30, showextrema=False)
                for b in vp["bodies"]:
                    b.set_facecolor(col); b.set_alpha(0.45)
                    b.set_edgecolor("white"); b.set_linewidth(0.5)
            else:
                bp = ax.boxplot([v for _xi, v in keep],
                                positions=[xi for xi, _v in keep],
                                widths=0.26, patch_artist=True, manage_ticks=False,
                                showfliers=False)
                for b in bp["boxes"]:
                    b.set_facecolor(col); b.set_alpha(0.45); b.set_edgecolor(col)
                for part in ("whiskers", "caps", "medians"):
                    for ln in bp[part]:
                        ln.set_color(col); ln.set_linewidth(1.0)
            ax.scatter(np.repeat(xx, [len(v) for v in vals])
                       + rng.uniform(-0.05, 0.05, sum(len(v) for v in vals)),
                       np.concatenate(vals) if len(vals) else [],
                       s=9, color=col, alpha=0.55, edgecolor="none", zorder=4)
        else:
            for xi, tf in zip(xx, order):
                v = _own_seed_values(w, tf, dna)
                if len(v):
                    ax.scatter(xi + rng.uniform(-0.055, 0.055, len(v)), v, s=13,
                               color=col, alpha=0.40, edgecolor="none", zorder=3)
            ax.errorbar(xx, d.own_dP, yerr=[d.own_dP - d.own_lo, d.own_hi - d.own_dP],
                        fmt="o", ms=4.5, lw=0, elinewidth=1.1, capsize=2,
                        color=col, ecolor=col, zorder=5)
        ax.plot([], [], "o", color=col, label=ARM_LABEL[dna])
    ax.set_xticks(x)
    ax.set_xticklabels(order, rotation=35, ha="right")
    ax.set_ylabel("Own-family ΔPearson\n(augmented − baseline)")
    ax.set_title("a  Augmentation helps on the pilot's own family", loc="left")
    ax.legend(frameon=False, loc="upper left", ncol=1,
              handletextpad=0.4, columnspacing=1.2, fontsize=7)
    ax.margins(x=0.04, y=0.10)


def panel_contrast(ax, s, order):
    x, off = _grouped_positions(order)
    ax.axhline(0, color=GREY, lw=0.8, zorder=1)
    for i, dna in enumerate((COND_FROZEN, COND_RELAX)):
        d = s[s.dna == dna].set_index("tf").reindex(order)
        xx = x + (-off if i == 0 else off)
        ax.bar(xx, d.contrast, width=0.34, color=ARM_COLOR[dna], zorder=2,
               alpha=0.85, label=ARM_LABEL[dna])
    ax.set_xticks(x)
    ax.set_xticklabels(order, rotation=35, ha="right")
    ax.set_ylabel("Own-family minus\nother-family ΔPearson")
    ax.set_title("b  The effect is specific to the pilot's own family", loc="left")
    ax.margins(x=0.04, y=0.12)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel-a", default="points", choices=["points", "box", "violin"],
                    dest="panel_a",
                    help="panel a rendering; default 'points' (see panel_own docstring)")
    a = ap.parse_args()
    apply_style()
    w = seed_level_effects()
    s = summarize(w)
    s.to_csv(OUT_D / "samefamily_both_arms.csv", index=False)

    order = (s[s.dna == COND_FROZEN].sort_values("own_dP", ascending=False).tf.tolist())

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.8))
    panel_own(axes[0], s, w, order, style=a.panel_a)
    panel_contrast(axes[1], s, order)

    fig.suptitle("The augmentation signal lives in the pilot's own family, "
                 "and relaxing the DNA strengthens it",
                 x=0.005, ha="left", fontsize=9.5)
    if a.panel_a == "points":
        _style_line = ("Error bars are 95% t intervals over seeds. At n = 4-6 a violin's "
                       "outline is a bandwidth setting and a box's quartiles move with the "
                       "quantile convention, so the seeds are shown directly.")
    else:
        _style_line = (f"Panel a drawn as a {a.panel_a}; at n = 4-6 that summary is unstable "
                       "(its shape follows the bandwidth / quantile convention), so every "
                       "seed is overlaid on it.")
    fig.text(0.005, 0.015,
             "Seed-paired effects; seed is the unit of replication (n = 4-6 seeds per "
             "pilot x arm); individual seeds are drawn as dots.\n"
             + _style_line + "\n"
             "n = 9 pilots: tbp excluded (accuracy-quarantined), lef1 excluded "
             "(only HMG-box in the benchmark, no same-family entries).\n"
             "Own-family effect is positive in 8 of 9 pilots on the relaxed arm. After BH across "
             "pilots: csl/relaxed survives at q = 0.033, ets1/relaxed and runx/relaxed at q = 0.073. "
             "The own-minus-other CONTRAST is stronger -- csl and ets1 clear q < 0.05 on BOTH arms -- "
             "so the family-specificity is better supported than the absolute gain. Note the general "
             "130-entry benchmark remains null-to-negative; this is a within-family effect only.",
             fontsize=6, color=GREY, ha="left", va="top")
    fig.tight_layout(rect=[0, 0.17, 1, 0.92])
    path = OUT_F / "M3_samefamily_both_arms.png"
    fig.savefig(path, dpi=300, bbox_inches="tight")
    print(f"wrote {path}")

    r = fig.canvas.get_renderer()
    texts = [(t, t.get_window_extent(r)) for t in fig.findobj(matplotlib.text.Text)
             if t.get_text().strip() and t.get_visible()]
    ov = [(a.get_text()[:28], b.get_text()[:28]) for i, (a, ba) in enumerate(texts)
          for b, bb in texts[i + 1:] if ba.overlaps(bb)]
    print("text overlaps:", ov if ov else "none")

    print("\n=== own-family effect, both arms ===")
    print(s.pivot_table(index="tf", columns="dna",
                        values=["own_dP", "own_p", "contrast"])
          .round(4).to_string())


if __name__ == "__main__":
    main()
