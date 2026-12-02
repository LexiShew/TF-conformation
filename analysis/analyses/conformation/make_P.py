"""
make_P.py — P-series figures: family structure & augmentation accuracy.

Uses perentry_accuracy.csv (12 benchmarked pilots x 130 entries, seed-averaged)
and family_annotation.csv (fixed 130-entry benchmark, motif-level family per
entry — pilot-INDEPENDENT). Each benchmark entry maps to exactly one family at
the motif level (verified: 0 entries with >1 family), so a single entry->family
map is applied to every pilot's rows.

Figures:
  P1_family_table.png       : pilot -> family map (fig_common family_of + config PDB).
  P2_baseline_by_family.png : mean base_pearsonr by motif family (mean over pilot
      models), sorted descending.
  P3_augeffect_by_family.png: THE KEY FIGURE. Per motif family, distribution of
      per-entry ΔPearson (aug - base) pooled across pilots, median + %positive.
      Bars colored by sign (TEAL net-positive, GREY net-negative) with a 0 line.
      n per family in caption. Uses MOTIF-level family (family_annotation), not
      per-pilot family.
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
from fig_common import *
import matplotlib.pyplot as plt
import textwrap

import numpy as np

apply_style()

pe = pd.read_csv(os.path.join(DATA_DIR, "perentry_accuracy.csv"))
fa = pd.read_csv(os.path.join(DATA_DIR, "family_annotation.csv"))

# entry -> motif family (pilot-independent; one family per entry)
emap = fa.drop_duplicates("entry").set_index("entry")["family"]
assert fa.groupby("entry")["family"].nunique().max() == 1, "entry has >1 family"
pe = pe.copy()
pe["family"] = pe.entry.map(emap)
pe["dP"] = pe.aug_pearsonr - pe.base_pearsonr
assert pe.family.isna().sum() == 0, "unmapped entries"

# P2/P3 pool benchmark rows across pilot MODELS, so a model whose training labels are
# contaminated poisons every family bucket it contributes to. Drop those model arms here
# (structural figures F/I/R keep them — only accuracy is affected).
_qexcl = sorted(set(pe.pilot.unique()) & QUARANTINED_ACCURACY)
if _qexcl:
    pe = pe[~pe.pilot.isin(_qexcl)].copy()
    print(f"[P] excluded quarantined model arms from accuracy figures: {', '.join(_qexcl)}")
QNOTE = (f"  Model arms excluded as label-contaminated: {', '.join(_qexcl)}." if _qexcl else "")
PILOT_N = pe.pilot.nunique()

# ---------------------------------------------------------------------------
# P1 — pilot -> family table (pilot's OWN crystal family + PDB), pass-rate order
# ---------------------------------------------------------------------------
# order pilots by fnat pass-rate (from perstate) so P1 shares the book ordering
ps = pd.read_csv(os.path.join(DATA_DIR, "perstate_metrics.csv"))
ps = ps[ps.stage == "stage3"]
allp = sorted(ps.pilot.unique())
passrate = {tf: float((ps[ps.pilot == tf].fnat >= 0.5).mean()) for tf in allp}
order = order_by_passrate(allp, passrate)

rows = []
for tf in order:
    cfg = parse_pilot_config(tf)
    rows.append([tf.upper(), family_of(tf), cfg.get("PDB_ID", "—").upper(),
                 f"{passrate[tf]*100:.0f}%"])
col_labels = ["pilot", "DBD family", "PDB", "fnat pass"]

fig, ax = plt.subplots(figsize=(6.4, 0.34 * len(rows) + 0.8))
ax.axis("off")
tbl = ax.table(cellText=rows, colLabels=col_labels, cellLoc="left", loc="center")
tbl.auto_set_font_size(False); tbl.set_fontsize(7.5); tbl.scale(1, 1.35)
for (r, c), cell in tbl.get_cells().items() if hasattr(tbl, "get_cells") else tbl._cells.items():
    cell.set_edgecolor("0.85"); cell.set_linewidth(0.5)
    if r == 0:
        cell.set_facecolor(GREY); cell.set_text_props(color="white", fontweight="bold")
    elif r % 2 == 0:
        cell.set_facecolor("#F2F4F7")
ax.set_title("Pilot transcription factors and their DBD families", pad=10, fontsize=8)
savefig(fig, "P1_family_table.png")
plt.close(fig)

# ---------------------------------------------------------------------------
# P2 — mean base_pearsonr by motif family (mean over pilot models), sorted desc
# ---------------------------------------------------------------------------
g = pe.groupby("family")
base_mean = g.base_pearsonr.mean().sort_values(ascending=False)
base_sem  = g.base_pearsonr.sem().reindex(base_mean.index)
nent      = g.entry.nunique().reindex(base_mean.index)

fig, ax = plt.subplots(figsize=(7.6, 4.0))
y = np.arange(len(base_mean))[::-1]
ax.barh(y, base_mean.values, xerr=base_sem.values, color=GREY, height=0.7,
        edgecolor="white", linewidth=0.4,
        error_kw=dict(ecolor="0.35", lw=0.8, capsize=2))
ax.set_yticks(y); ax.set_yticklabels(base_mean.index, fontsize=6.5)
for yi, fam in zip(y, base_mean.index):
    ax.text(base_mean[fam] + base_sem[fam] + 0.01, yi, f"n={nent[fam]}",
            va="center", ha="left", fontsize=5.6, color="0.35")
ax.set_xlabel("baseline PWM accuracy  (mean Pearson r, pooled over pilots)")
ax.set_xlim(0, max(0.85, (base_mean + base_sem).max() + 0.08))
ax.set_title("Baseline DeepPBS accuracy by motif family")
fig.text(0.01, -0.04,
         f"Family assigned at the MOTIF level (family_annotation), pooled across {PILOT_N} pilot models. "
         f"n = benchmark entries per family. Error bars = SEM.{QNOTE}",
         fontsize=5.6, ha="left", va="top", wrap=True)
savefig(fig, "P2_baseline_by_family.png")
plt.close(fig)

# ---------------------------------------------------------------------------
# P3 — ΔPearson by motif family, pooled across pilots. THE KEY FIGURE.
# ---------------------------------------------------------------------------
fam_stats = []
for fam, gg in pe.groupby("family"):
    fam_stats.append((fam, gg.dP.median(), (gg.dP > 0).mean(), len(gg)))
fam_stats.sort(key=lambda t: t[1], reverse=True)   # by median ΔPearson desc
fams   = [f[0] for f in fam_stats]
meds   = [f[1] for f in fam_stats]
posfr  = [f[2] for f in fam_stats]
ns     = [f[3] for f in fam_stats]

fig, ax = plt.subplots(figsize=(13.5, 6.6))
x = np.arange(len(fams))
data = [pe[pe.family == f].dP.values for f in fams]

# vertical violins, one per motif family, coloured by the sign of the median
vp = ax.violinplot(data, positions=x, vert=True, widths=0.78, showextrema=False)
for b, med in zip(vp["bodies"], meds):
    b.set_facecolor(TEAL_R[0] if med > 0 else GREY_R[0])
    b.set_edgecolor("white")
    b.set_linewidth(0.6)
    b.set_alpha(0.62)
ax.axhline(0, color=ALARM, lw=1.1, ls="--", zorder=2, alpha=0.85)
for xi, med in zip(x, meds):
    ax.scatter(xi, med, s=46, color=(TEAL if med > 0 else GREY), zorder=5,
               edgecolor="white", linewidth=0.9)

# share-positive above each violin, n folded into the tick label
ytop = max(d.max() for d in data)
for xi, fam, pf in zip(x, fams, posfr):
    ax.text(xi, ytop + 0.012, f"{pf*100:.0f}%+", ha="center", va="bottom",
            fontsize=7.6, color=(TEAL if pf > 0.5 else "0.45"),
            fontweight="bold" if pf > 0.5 else "normal", rotation=90)
ax.set_xticks(x)
ax.set_xticklabels([f"{f}\nn={n}" for f, n in zip(fams, ns)],
                   rotation=35, ha="right", fontsize=9.0)
ax.tick_params(axis="y", labelsize=10.0)
ax.set_ylabel("Δ Pearson r\n(augmented − baseline), per benchmark entry", fontsize=10.5)
ax.set_title("No motif family shows an augmentation gain that clears its own spread",
             fontsize=13.0, loc="left", pad=10)
ax.grid(axis="y", color="#ECECEC", lw=0.7, zorder=0)
ax.set_axisbelow(True)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_xlim(-0.7, len(fams) - 0.3)
ax.set_ylim(min(d.min() for d in data) - 0.02, ytop + 0.085)

_note = (
    f"\u0394 per benchmark entry (aug \u2212 base Pearson r), pooled across {PILOT_N} pilot models by MOTIF-level "
    "family (family_annotation), NOT per-pilot family \u2014 every family bucket contains contributions from "
    "pilots unrelated to that family, so this does not say 'augmentation helped family X of our pilots'. "
    "Dashed rose line = 0; markers = family median; '%+' = share of entries with \u0394>0; n = entries per family. "
    "Those n are NOT independent: each family's entries recur once per pilot model, so violin width overstates "
    f"the evidence.{QNOTE}"
)
fig.text(0.008, 0.012, textwrap.fill(_note, 175), fontsize=7.4, color="#444444",
         ha="left", va="bottom")
fig.tight_layout(rect=[0, 0.105, 1, 1])
savefig(fig, "P3_augeffect_by_family.png")
plt.close(fig)

print("BASELINE ACCURACY BY FAMILY (mean base Pearson r):")
for fam in base_mean.index:
    print(f"  {fam:24s} {base_mean[fam]:.3f}  n={nent[fam]}")
print("\nAUG EFFECT BY FAMILY (median ΔPearson, %positive, n):")
for fam, med, pf, n in fam_stats:
    print(f"  {fam:24s} med={med:+.4f}  {pf*100:5.1f}%+  n={n}")
print("\nrendered: P1_family_table.png P2_baseline_by_family.png P3_augeffect_by_family.png")
