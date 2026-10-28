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
  **Recomputed 2026-10-28 from the committed table (11 pilots, dux4 already out):
  median per-pilot ratio 5.68× frozen (above 1 in 9 of 11, paired t p=0.0073) and 5.47× relaxed
  (11 of 11, p=0.0005); AF3's own MGW-FL spans 0.09–0.24 Å.** v5's "4.60× / 4.88×, p=2.9e-3 /
  2.2e-4" is a *ratio of medians* over a 12-pilot set that still included the retired dux4 — not
  the per-pilot median the figure draws. Say **median**, not "every pilot": the frozen ratio runs
  0.89–12.33× and is below 1 for ets1 and TBP.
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

---

# Addendum — a non-NMR poster built on the DeepPBS training/eval arm

Requested 2026-10-28: a spine that does not lead with the NMR pair experiment, using the DeepPBS
training and evaluation results for both the BioEmu 1 pipeline and the BioEmu2 structures.

## BioEmu2: there is no training or evaluation to show

Checked directly, not inferred:

| layer | state |
|---|---|
| Stage 1 sampling | **done** — 100 frames/structure; the 698-`source_chains` sweep was in flight at 2026-10-22 |
| Diversity measurement | **done** — `analyses/diversity/data/bioemu2_diversity.csv`, figure D1b |
| fnat gate on raw frames | script exists (`bioemu2/gate_bioemu2.sh`); **no valid saved output** |
| Stages 4–7 (featurize → train → eval) | **never run.** `CONF_SRC=bioemu2` is plumbed (`run_pilot.sh`, `bioemu2/stage_as_stage3.sh`) but `output/stage3_min_be2/` does not exist, 0 of 547 `stage6_train` run dirs and 0 training configs mention be2/bioemu2, and there is no `id_benchmark_*be2*.json` |

> **Do not print `output/bioemu2/ets1_comparison.csv`.** It reports `bioemu2_complex` median fnat
> **0.000** at median iRMSD **0.602 Å** — internally inconsistent, and exactly the failure
> `bioemu2/gate_bioemu2.sh` documents: BioEmu2 imports the whole deposited assembly, so without
> `extract_one_copy.py` the scorer picks the wrong DNA partner. The header of that script calls the
> number "arithmetic, not a result." The valid like-for-like comparison (raw BioEmu2 frames vs the
> post-minimization BioEmu1 pass-rates) has not been produced yet.

So BioEmu2's only poster-legal contribution today is **D1b**, and it should be labelled as a
structural/diversity comparison, not a DeepPBS result.

## BioEmu 1: what the training and evaluation actually show

| # | figure | path | the one sentence |
|---|---|---|---|
| 1 | gate pass-rate | `analysis/figures/F2_passrate_bars.png` | How many sampled frames survive the fnat gate per pilot — pipeline context only, not a result. |
| 2 | **PWM exemplar** ⭐ | `analyses/struct_pwm/figures/struct_pwm_ets1.png` | What the model actually predicts: crystal target vs baseline vs augmented logos on benchmark entry 3WTY, Δr = +0.06, next to the ensemble render. |
| 3 | **helps/hurts companion** ⭐ | `analyses/struct_pwm/figures/struct_pwm_posneg_ets1.png` | The same model gains +0.19 on one benchmark entry and loses 0.22 on another; population median Δr = −0.026. |
| 4 | distribution context | `analyses/struct_pwm/figures/struct_pwm_context.png` | The exemplars are tails, not the typical case — per-entry medians are −0.01 to −0.05 across ETS1/TBP/CSL (n=104 entries each). |
| 5 | **benchmark effect** ⭐ | `analysis/figures/frozen_vs_relaxed_slope.png` | **23 paired tests (12 pilots × frozen/relaxed, regenerated 2026-10-28):** mean ΔPearson spans −0.039 to +0.039, 9 of 23 positive, and **the only one surviving BH-FDR is foxa-relaxed at −0.0364 [−0.0426, −0.0311], q = 0.0099 — a loss.** ndt80 enters at +0.0057 (frozen only, n=5, q=0.99). |
| 6 | **consistency vs accuracy** ⭐ | `analyses/nmr_rmsd/plots/talk/N8_augmentation.png` | Augmentation bought consistency across conformations (SD 0.247→0.202, 10/12 pilots, p=0.034), not accuracy on unseen complexes (+0.014 [0.002, 0.026]). Despite the directory, this figure is the augmentation experiment, not NMR. |

Caveats to print with 5 and 6: the replicates are **unseeded** (F6 — `torch.manual_seed` never called
in 264/264 runs), so they are a run-to-run variance estimate rather than a paired design; the `tbp`
point is label-contaminated and the `irf` point rests on 5 training conformers (F7). Both figures
show those points — say so or drop them.

### The panel this arm is missing

**Does averaging the ensemble beat the single crystal structure?** Never plotted, and the tables
answer it. From `analyses/conf_vs_crystal_pwm/per_tf_summary.csv`, ensemble-mean PWM vs crystal PWM
scored against the experimental motif (`tbp` excluded as contaminated, n = 10 pilots):

| pilot | crystal `r_exp` | ensemble `r_exp` | gain |
|---|---|---|---|
| lef1 | 0.324 | 0.320 | −0.004 |
| err | 0.405 | 0.386 | −0.019 |
| engrailed | 0.916 | 0.895 | −0.020 |
| egr1 | 0.827 | 0.795 | −0.031 |
| runx | 0.733 | 0.674 | −0.059 |
| foxa | 0.850 | 0.740 | −0.110 |
| ets1 | 0.765 | 0.565 | −0.200 |
| hsf | 0.708 | 0.508 | −0.201 |
| csl | 0.924 | 0.683 | −0.241 |
| nfat | 0.624 | 0.311 | −0.313 |

**The crystal wins in 10 of 10, median −0.084.** That is a clean, honest, defensible result — the
single bound conformation is hard to beat by averaging — and it belongs next to #6: averaging the
ensemble loses accuracy, while training on it buys consistency. One grouped bar or slope panel off
that table.

Related and already computed: per-state agreement with the checkpoint's own crystal prediction
spans `r_mean` **0.27–0.83** across pilots, and conformation SD (0.234) exceeds seed SD (0.149) at
a ratio of 1.57 over 701 states — i.e. which conformation you feed DeepPBS matters more than which
model you trained.

---

# Regeneration record — 2026-10-28

Every table and figure in the DeepPBS-eval and DNA-shape arms was rebuilt from pipeline output
as it stands today (commit `2c2b369`). What changed, and what it means for the poster.

## Three defects found and fixed in the analysis layer

1. **`RETIRED` was declared but never applied.** `fig_common.RETIRED = {"dux4","irf"}` existed but
   was referenced nowhere, so `discover_pilots()` returned retired pilots and every regenerated
   table silently re-admitted them. `discover_pilots()` now filters it (`include_retired=True`
   restores the old behaviour for provenance work).
2. **No quarantine mechanism for accuracy figures.** P2/P3 pool benchmark rows across pilot
   *models*, so the label-contaminated tbp arm poisoned every family bucket it touched. Added
   `fig_common.QUARANTINED_ACCURACY = {"tbp"}`; `make_P` now drops those arms and states it in the
   caption. Structural figures (F/I/R) keep tbp — only its PWM/accuracy numbers are bad.
3. **`augmentation_paired_stats.csv`, `frozen_vs_relaxed_grid.csv` and
   `frozen_vs_relaxed_slope.png` had no committed generator.** They were ad-hoc output and could
   not be refreshed when a pilot was added. `analysis/analyses/conformation/make_paired_stats.py`
   now builds all three from the stage-7 eval JSONs; it reproduces the previous numbers exactly
   on the 11 pilots they covered, which is how it was validated.

Also: `interface_mgwfl.py` had the Endeavour path hardcoded (`/project2/rohs_102/...`) plus a bare
relative `fnat_gate` import, so it only ran on the cluster. Both fixed; it now runs from any
checkout, and ndt80 is in its pilot dict.

## What the refresh changed

| quantity | was | is |
|---|---|---|
| canonical tables | 11 pilots | **12** — ndt80 in, dux4/irf out |
| paired benchmark tests | 22 over 11 pilots | **23 over 12**; 9 positive; foxa-relaxed still the only BH survivor (−0.0364 [−0.0426, −0.0311], q = 0.0099) |
| ndt80 benchmark effect | absent | **+0.0057** (frozen only, n=5, q=0.99) |
| DNA shape coverage | 11 TFs incl. retired dux4 | **12 TFs**, hsf and ndt80 computed for the first time |
| AF3 vs ensemble MGW-FL | 4.60× / 4.88×, p=2.9e-3 / 2.2e-4 | **5.68× / 5.47×, p=0.0073 / 0.0005** (per-pilot median over 11; the old pair was a ratio-of-medians including dux4) |

**The one that changes a poster claim: P3.** With the corrected family map, 11 clean pilot models
and tbp quarantined, the August headline does not survive. ETS falls from **+0.042 to +0.0013**
(50.9% positive, n=110) — it is no longer a standout. The current positives are TBP/β-saddle
+0.0217 (63.6%, n=11), HSF +0.0155, CSL/RBPJ +0.0102, Forkhead +0.0096, and the overall picture
is a spread centred near zero. Do not put the ETS family claim on the poster in any form.

## Not refreshed, and why

- **`iface_mgwfl_vs_accuracy.csv`** — the script runs locally now, but its AF3 arm needs
  `af3/af3_dna/<tf>_<pdb>/*_legacy.json`, which is not in this clone (only 10 `.inp` files are).
  A local re-run produced an empty `iface_mgwfl_af3` column, so the committed table was restored
  unchanged. Regenerate where the AF3 pyCurves output lives. ndt80 also returns `n_iface=0` there
  and needs checking.
- **The DNA-shape summary figures** — `crystal_vs_ensemble_mgw.png`, `mgw_fl_all12_panels.png`,
  `mgwfl_spectrum_by_tf.png`, `shape_fidelity_matrix.png`, `engrailed_mgwfl_exemplar.png` have
  **no generator anywhere in the repo**. They cannot be refreshed, so they still show the August
  pilot set. The v5 manifest leans on two of them.
- **`perseed_perentry.csv`** — also has no committed generator, and its `selffam` column is not
  reproducible from `fig_common.family_of` (csl, nfat and hsf disagree). It is current for 11
  pilots; adding ndt80 means re-deriving that mapping first. The mechanism arm downstream of it
  was left alone, since its headline is already withdrawn.
- **struct_pwm logo figures** — need `logomaker` plus model inference, not available here.

---

# Addendum 2 — DNA shape in `analyses/mechanism/`

Surveyed on request. The mechanism theme holds three generations of DNA-shape work, and the
newest (the **B-series**, 2026-10-21) is the part worth showing. Numbers below were read from
`mechanism/data/`, not from FINDINGS.md.

## The two panels that stand on their own

B1 and B2 are **purely structural** — they describe how the DNA in our ensembles moves and never
touch the augmentation effect. No training is involved, so F6 (unseeded runs), F13 (multiplicity)
and the tbp label quarantine do not reach them. That makes them the most defensible DNA-shape
figures in the repo.

| figure | path | the one sentence |
|---|---|---|
| **B1** ⭐ | `mechanism/figures/B1_bend_decomposition.png` | Duplex bend fluctuation is carried by **tilt and roll, not twist**: holding two of three local degrees of freedom at their per-step mean, tilt alone reconstructs a median 6.4° of bend IQR and roll alone 7.4°, while twist alone gives **0.63° — under 1° in 8 of 10 pilots** (only TBP reaches 2.8°), about 4.7% of the full signal. |
| **B2** ⭐ | `mechanism/figures/B2_bend_localization.png` | That fluctuation is **centrally weighted**: median per-step roll IQR is 3.6° mid-duplex against 2.1° at the termini (1.7× for roll, 1.6× for tilt), across 10 pilots. |

Together they are a clean two-panel story — *where* in the duplex the motion is, and *which*
base-pair-step degree of freedom carries it — that needs no model and no benchmark.

## B3 is a resolution, not a retraction

`mechanism/figures/B3_bend_reconstruction.png` is the panel that interrogates the withdrawn August
axis, and the answer is sharper than "we stopped claiming it":

- The August axis (`bend_uu`, the **terminal axis-vector angle**) does reproduce its correlation
  with the own-family effect: **ρ = −0.72, p = 0.019, n = 10.**
- Rebuilt from local base-pair steps: complete accumulation of every step gives **ρ = +0.07
  (p = 0.855)**, but end-to-end frame orientation gives **ρ = −0.62 (p = 0.054)**.
- And `bend_uu` is a summary of the **orientation** reconstruction (ρ = +0.85, p = 0.0004), not of
  the complete accumulation (ρ = +0.27, p = 0.39).

Read with B2, that says the August axis was measuring **end-to-end framing of the duplex — which
is dominated by the termini, the quietest part of the molecule** — rather than how much the DNA
actually flexes. That is a real methodological finding and a much better slide than a withdrawal.
Caveats to print: n = 10, p-values uncorrected across the reconstruction axes, and the effect side
inherits the tbp and irf problems.

## The three-axis comparison, if you want the correlation story at all

`mechanism/figures/M4_dnaflex_vs_effect.png` is the best-captioned version (both DNA arms, and its
own footnote already says "one correlation at n = 11 is a lead, not an established result"):
interface MGW-FL ρ = −0.16 frozen / −0.37 relaxed (both n.s.), ensemble bend IQR −0.53 / **−0.76
[−0.96, −0.28]**, crystal static bend +0.04 / −0.07 (flat). Prefer it to **M9**, which shows the
frozen arm only, and do not show either without B3 beside it.

Worth one line because it is genuinely surprising: **the lab's own MGW-fluctuation metric does not
correlate with the effect** (ρ = −0.09 whole-duplex, −0.16 interface, both n.s.) while the global
bend axis does — the two "fluctuation" measures dissociate at this per-TF resolution.

A solid independent negative, from the earlier generation: **the static induced-fit index fails.**
Crystal DNA deformation does not predict the augmentation effect, and a median split on it puts
ETS1 and TBP in the *same* group — the very pair the hypothesis uses to separate the regimes
(Welch p = 0.085, in the direction opposite to the prediction).

## Do not show

`M4b_bend_iqr_labeled.png` and `M6_static_vs_dynamic.png` — both plot the bend-IQR correlation
without the B3 context, so they assert exactly what B3 qualifies. `M8_mgwfl_companion.png` is the
n.s. MGW-FL axis on its own.

## Gap

The B-series covers **10 pilots and cannot include ndt80**: `analyses/dna_relax/pycurves/` has no
`ndt80/` directory, so there is no Curves+ output to decompose. Adding it means running pyCurves on
ndt80's Stage-3 states first. lef1 is absent for a different reason (no same-family benchmark
entries), and dux4/irf are present in `pycurves/` but retired.

---

# Addendum 3 — BioEmu2, corrected: it does have Stage 4–7 results

**Addendum 2 and the BioEmu2 section above were wrong**, and the error was one of scope: the
audit was run against the WSL clone only. Endeavour (`/project2/rohs_102/shewchuk/TF-conformation`)
is ahead, and carries `analysis/analyses/bioemu2_benchmark/` (2026-10-22/23). Any future audit of
"does X exist" must check the cluster tree, not the laptop.

## 1 · BioEmu2 went through Stages 4–7, and the answer is null

`bioemu2_benchmark/data/bioemu2_vs_bioemu1_seedpaired.csv` — 9 pilots, 4–5 paired seeds each,
130-entry benchmark, both sources through identical Stages 4–7 (`CONF_SRC`):

| source | mean ΔPearson | positive |
|---|---|---|
| BioEmu 1 (docked + minimized) | −0.0130 | 3 of 9 |
| BioEmu2 (complex, unminimized) | −0.0169 | 1 of 9 |

The be2−be1 difference is positive in 4 of 9 and **nothing reaches q < 0.1** on the be1, be2 or
difference tests. Changing the conformation source does not rescue the augmentation effect.
Figure: `bioemu2_benchmark/figures/B1_source_augmentation_effect.png`.

## 2 · …even though BioEmu2's interfaces are better

Two independent measurements, both on the **one-copy** tree (mandatory — see §4):

- `output/bioemu2/ets1_comparison.csv`, regenerated: ets1 median fnat **0.804** (BioEmu2) vs
  **0.783** frozen / 0.761 relaxed, CLES 0.68 / 0.76, p = 1.2e-5 / 2.3e-10; median interface RMSD
  **0.604 Å vs 0.962 Å**.
- `output/bioemu2/gate_raw_summary.tsv`: **raw, unminimized** BioEmu2 frames clear the 0.5 gate at
  100% for ets1/egr1/err/lef1/nfat/runx, 99% csl/foxa, 91% engrailed — against BioEmu1's
  *post-minimization* 19% (LEF1) and 75% (FOXA). Two collapse: **tbp 5%, ndt80 0%**.

**That dissociation is the poster's sharpest point:** markedly better protein–DNA interfaces, and
DeepPBS accuracy does not move. It points at the shared-label objective, not the structures.

## 3 · New — DNA shape of the sampled duplexes ⭐

`analysis/analyses/dna_relax/scripts/bioemu2_dna_shape.py`, 11 pilots × 100 frames →
`data/bioemu2_dna_shape_perstate.csv`, figure `figures/BE1_bioemu2_dna_shape.png`.

The pipeline Kabsch-docks every frame onto the crystal duplex, so its DNA *is* the crystal's by
construction. BioEmu2 generates the duplex, so its geometry is a prediction — and it is a good one:

- **Bend vs the crystal: Spearman ρ = 0.99 (n = 11), median |error| 2.3°, within 3° on 8 of 11** —
  including TBP's extreme kink (108.2° vs 110.1°) and LEF1's HMG-box bend (87.3° vs 85.5°).
  Misses: csl −10.1°, engrailed +6.9°, ndt80 −5.3°.
- **Bend IQR is wider than the restrained pipeline arm in 9 of 11** (median 2.70° vs 0.84°) — it
  samples a DNA flexibility stages 1–3 have to impose with a soft tether.

This is the DNA-shape panel the poster was missing, and unlike everything in `mechanism/` it needs
no augmentation effect, so no training-side finding touches it.

## 4 · Method notes that matter

- **Only frame-independent descriptors are computed** (bend, max adjacent P-P, per-bp C1'–C1').
  BioEmu2 frames are never superposed onto the crystal, so DNA-backbone RMSD vs a reference and
  per-residue P displacement — which `batch_dna_shape_v2.py` does report for the pipeline arms —
  are meaningless here. That is the same error that produced the retracted `fnat median 0.000`.
- **The base-pair register must be detected per frame.** `extract_one_copy.py` keeps whichever
  deposited copy is intact, so 1K79 yields 52 frames on chains (F,C,D) and 48 on (E,A,B).
  Detecting once from frame 1 silently returned NaN for 48 of 100 — it cost a run here.
- **hsf has no BioEmu2 ensemble** (10 of 11 pilots sampled plus ndt80); the sweep left it pending.
