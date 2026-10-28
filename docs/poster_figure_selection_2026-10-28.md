# Poster figure selection — 2026-10-28

Which existing figures and results are safe and strong enough to put on a poster, which are
stale, and which are contaminated. Sources: `docs/TF_conformation_presentation_structure_v5.md`
(current talk structure, 2026-10-21), `docs/codebase_review_2026-10-15.md` (15 findings),
`docs/tbp_label_error_downstream.md`, and the figure/table mtimes in `analysis/`.

**Selection rule used:** a panel qualifies if (a) its numbers were recomputed from a named
in-repo table on 2026-10-06 or later, (b) it carries its own `n`, and (c) no review finding
touches the rows it draws.

---

## Recommended spine — "What apo ensembles do and don't know about the bound state"

Six panels. Every number below was read from the table named, not from prose.

| # | figure | path | the one sentence |
|---|---|---|---|
| 1 | N9 — three-way design | `analysis/analyses/nmr_rmsd/plots/talk/N9_three_way_design.png` | Same protein, same bound DNA, same scoring; three sources of conformation. No model, no training anywhere in the measurement. |
| 2 | **N1 — three-way fnat** ⭐ | `analysis/analyses/nmr_rmsd/plots/talk/N1_three_way_fnat.png` | Re-docked holo states clear the 0.5 gate 98% of the time (median fnat 0.859, n=257), deposited apo states 62% (0.553, n=289), BioEmu frames 18% (0.381, n=1242). |
| 3 | **N4 — position on the apo→holo axis** ⭐ | `analysis/analyses/nmr_rmsd/plots/talk/N4_pct_across.png` | Ensembles land anywhere from 2% to 94% across the axis (median 55%, n=14 pairs) — there is no systematic apo bias. |
| 4 | **N6 — residual ratio** ⭐ | `analysis/analyses/nmr_rmsd/plots/talk/N6_residual_ratio.png` | What *does* reproduce: in every informative pair the ensemble sits 1.9–10.2× further outside the deposited subspace than the bundles do. |
| 5 | N7 — our own pilots | `analysis/analyses/nmr_rmsd/plots/talk/N7_pilot_fnat.png` | BioEmu's best frame of ~90 falls below the deposited apo median on 4 of 5 pilots that have apo entries — clearly on 3; runx inverts. |
| 6 | N8 — augmentation | `analysis/analyses/nmr_rmsd/plots/talk/N8_augmentation.png` | Augmentation bought consistency (across-conformer SD 0.247→0.202, lower in 10/12 pilots, Wilcoxon p=0.034), not accuracy (+0.014 [0.002,0.026] vs +0.025 [0.014,0.036], CIs overlapping). |

Why this set: all six were rebuilt by `analysis/analyses/nmr_rmsd/make_talk_figs.py` on 2026-10-06
or later against saved tables, they already carry claim-titles and `n`, they use the repo palette
(`palette.py`), and the measurement they rest on needs no DeepPBS training — so none of the
training-side review findings (F6, F7) reach them.

### Strong optional additions

- **N12 — the protein × DNA 2×2** (`plots/talk/N12_protein_x_dna.png`, built 2026-10-21).
  Apo fnat (is the protein preformed?) against MGW fluctuation (is the DNA reshaped?) — the
  crossing nobody has plotted. **n=5 pilots, ρ=-0.60, p=0.28.** Poster-legal only as a
  "where this is going" panel with the n and p on the figure, which it already prints.
- **D1b — AF3 vs BioEmu 1 vs BioEmu2** (`analysis/analyses/diversity/figures/D1b_diversity_bioemu2.png`,
  2026-10-22, the newest figure in the repo). AF3 medians 0.10–0.93 Å within-ensemble pairwise
  Cα-RMSD vs BioEmu 1.5–6.0 Å; BioEmu2 compresses the flexible pilots hard (LEF1 5.95→1.88,
  FOXA 5.62→2.47, engrailed 2.71→1.43). Answers "why not AlphaFold3?" in one panel. Caveat to
  print: BioEmu2 frames are restricted to one protein chain, HSF2 pending.
- **AF3 vs ensemble DNA flexibility** (`analysis/analyses/dna_relax/figures/af3_vs_ensemble_mgwfl.png`).
  Median 4.60× (frozen) / 4.88× (relaxed) more minor-groove fluctuation over 12 pilots,
  paired t p=2.9e-3 / 2.2e-4 — re-confirmed exactly in v5. Say **median**, not "every pilot":
  the frozen ratio is 0.89–12.33× and below 1 for ets1 and TBP.
- **N5 — apo–holo separation** (`plots/talk/N5_gate.png`) if you need to justify the pair set:
  14 of 16 pairs separate their own states by more than the bundles' internal spread.

### The panel the poster wants and the repo does not have

The **"is the DBD preformed?"** read-out exists only as the middle violin of N1 plus a table in
v5 §S21. There is no per-pair figure of it, and it is the most novel, least model-dependent
result in the project: from `analysis/analyses/nmr_rmsd/fnat/fnat_three_way.csv`, apo fnat
splits the set into preformed (c-Myb 0.765, SarA 0.765, WRKY4 0.727, Dead ringer 0.676,
FOXD3 0.667) and induced-fit (NHP6A 0.194, VND/NK-2 0.349, THAP1 0.393, TrpR 0.406), and it
agrees with the literature where the literature is clear (TrpR and NHP6A documented induced-fit;
MeCP2, WRKY4, FOXD3 come out preformed). One ranked lollipop off that table would be a
half-hour build and the best single panel on the poster.

---

## Do not put on the poster

| item | why |
|---|---|
| `analysis/README.md` figure catalogue (F1–F4, I1–I4, R1–R3, P1–P3) | Stale: describes 6 pilots and "single-seed"; `docs/README.md` flags it. F1/F2 are still fine as a *pipeline* strip, but not as results. |
| **P3 — augmentation effect by family** | Its "TBP and bHLH worst" claim is about a bucket with no TBP in it (review F2/F15). The ETS +0.042 lead rests on n=10 single-seed entries. |
| **M1 — apo/holo mechanism** (`analysis/figures/M1_apo_holo_mechanism.png`) | Aug 27; contains the contaminated TBP row and the reachability-vs-augmentation framing that was partly withdrawn. v5 still lists it for S21 — prefer N1's apo column instead. |
| Anything with a **TBP** row as a *result* | Label quarantined: 1TGH was trained and scored against NDT80's motif. Stages 4–7 TBP artifacts are invalid pending regeneration. TBP is fine as a *structural* data point (fnat, RMSD, diversity, DNA shape), not as a PWM/accuracy one. |
| **Mechanism headline "ETS1 own-family +0.111, p=0.013"** | Does not survive BH across the 11 pilots in its own table (q=0.143, F13), and the unit is an unseeded replicate (F6). Quotable only as "the strongest lead in the set, not an established result". |
| **Bend-IQR correlation** (`M4b_bend_iqr_labeled.png`, old deck S99) | Withdrawn. No local-geometry reconstruction axis reproduces the correlation at conventional significance (`mechanism/data/bend_axis_correlations.csv`, 10 tests over 5 recon axes × 2 DNA arms: |ρ| 0.055–0.624 vs effect, **no p<0.05** — closest is `recon_orient_iqr` at ρ=-0.62, p=0.054 relaxed / ρ=-0.52, p=0.126 frozen, and that one is uncorrected for the 10 tests), so the correlating quantity is unidentified. B1–B3 document the withdrawal — a negative, not poster material. |
| **Per-seed paired Δ as a controlled comparison** | F6: `random_seed` is a dead key; `torch.manual_seed` was never called in 264/264 runs. Five unseeded replicates are a legitimate run-to-run variance estimate — not a paired design. The pilot×seed p-value (6.7e-6) is pseudoreplicated; use the pilot-level n=12. |
| **IRF rows** | Stage 4 dropped 94% of its states (F7); pilot retired (`docs/retired_pilots.md`). |
| **Within-pilot +0.246 as accuracy** | Neither accuracy nor out-of-sample. Only interesting next to the cross-pilot +0.025. |

---

## Numbers that are safe to print, with their sources

| claim | value | source table |
|---|---|---|
| three-way fnat, 13 pairs with a passing holo control, pooled over states | 0.859 / 0.553 / 0.381; 98% / 62% / 18% | `nmr_rmsd/fnat/fnat_summary_*.csv` |
| position along apo→holo axis | 2–94%, median 55%, n=14 | `pair_pca_summary_ca.csv`, `pair_projection_ca.csv` |
| ensemble ÷ bundle residual | 1.9–10.2×, 14 of 14 above 1 | `pair_pca_summary_ca.csv` |
| construct control (nhp6a, vnd) | PC1 medians differ 0.17 / 0.19 Å; KS p=0.61 / 0.15 | `pair_projection_ca.csv` |
| conformation vs seed spread | SD 0.234 vs 0.149 (ratio 1.57), 701 states, per-pilot | `conf_vs_crystal_pwm/per_state_all_conditions.csv` |
| augmentation, cross-pilot (638 rows) | consistency +0.025 [0.014, 0.036]; accuracy +0.014 [0.002, 0.026] | `crosspilot_deltas.csv` |
| AF3 vs ensemble MGW-FL, 12 pilots | median 4.60× frozen / 4.88× relaxed; p=2.9e-3 / 2.2e-4 | `dna_relax/data/af3_vs_ensemble_mgwfl.csv` |
| within-ensemble diversity, 3 arms | AF3 0.10–0.93 Å; BioEmu 1 1.50–5.95 Å; BioEmu2 1.33–4.31 Å | `diversity/data/diversity_three_arm_summary.csv` |

Framing that carried the talk and should carry the poster: **this is an exploration, not a
paper draft.** Put `n` on every panel with a statistic, and say "13 pairs whose holo control
clears the gate" wherever the three-way numbers appear.
