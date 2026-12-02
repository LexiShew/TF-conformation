# Poster figure candidates

Extracted from git ref `HEAD` (`9743a69`) by `docs/poster/collect_figures.py`.

Figures come from the git ref, NOT the working tree: on 2026-10-28 the working
tree was found holding the pre-regeneration (2026-08-27) renders of the F/I/R/P/M
suite while HEAD held the refreshed ones from `2c2b369`.

Status key:

| badge | meaning |
|---|---|
| USE | regenerated on current data; the stated claim stands |
| USE WITH CAVEAT | usable, but the note must travel with the figure |
| NOT REPRODUCIBLE | no committed generator; cannot be regenerated as it stands |
| SUPERSEDED | kept in `_superseded/` only so you can see what it used to say |

## 1. The need for the pipeline, and the diversity of structures (AF3 and docked BioEmu)

### `D1a_diversity_af3_vs_bioemu1.png` — **USE**

Two-arm version of D1b: AF3 vs BioEmu 1 only, same quantity, axis, ordering, colours and 13 A clip,
so the two can be read side by side (show this first, then D1b to introduce BioEmu2). The point of
the panel is the order-of-magnitude gap: AF3 per-pilot median pairwise Ca-RMSD 0.10-0.93 A against
BioEmu 1's 1.50-5.95 A. Note n is 10 for AF3 against ~88-100 for BioEmu, printed under every arm --
medians are comparable, tails are not. Rendered with: plot_diversity_bioemu2.py --arms af3,bioemu
--font-scale 1.35.

### `D1b_diversity_bioemu2.png` — **USE**

Three-arm diversity figure: BioEmu2 ensembles alongside AF3 and the BioEmu1 pipeline. Supersedes
D1_diversity.png. HSF has no BioEmu2 ensemble yet and is marked as missing rather than dropped.
Rendered with: plot_diversity_bioemu2.py --font-scale 1.35.

### `af3_vs_ensemble_mgwfl.png` — **USE WITH CAVEAT**

AF3 gives one near-rigid duplex -- the core motivation for sampling. RENDER IS STALE (2026-08-26).
Numbers were recomputed 2026-10-28 from af3_vs_ensemble_mgwfl.csv: per-pilot median ratio 5.68x
frozen (>1 in 9/11, paired t p=0.0073) and 5.47x relaxed (11/11, p=0.0005); AF3's own MGW-FL spans
0.09-0.24 A. Do NOT quote the 4.60x/4.88x in presentation_structure_v5 -- that is a ratio-of-medians
over a 12-pilot set still containing the retired dux4. Re-render before use.

### `ensembles_montage.png` — **USE WITH CAVEAT**

All-pilot AF3-vs-BioEmu montage (2026-08-10). Predates the ndt80 addition and the dux4/irf
retirement.

### `ets1_af3.png` — **USE**

ETS1 (1K79) AF3 prediction, house render style.

### `ets1_bioemu.png` — **USE**

ETS1 (1K79) docked BioEmu1 ensemble.

### `egr1_af3.png` — **USE**

EGR1 (1AAY) AF3 prediction.

### `egr1_bioemu.png` — **USE**

EGR1 (1AAY) docked BioEmu1 ensemble.

### `csl_af3.png` — **USE**

CSL/RBPJ (3BRG) AF3 prediction.

### `csl_bioemu.png` — **USE**

CSL/RBPJ (3BRG) docked BioEmu1 ensemble.

### `lef1_af3.png` — **USE**

LEF1 (2LEF) AF3 -- an 85 deg bender, good contrast case.

### `lef1_bioemu.png` — **USE**

LEF1 (2LEF) docked BioEmu1 ensemble.

### `tbp_af3.png` — **USE WITH CAVEAT**

TBP (1TGH) AF3. Structural renders of tbp are fine; only its PWM/accuracy rows are quarantined.

### `tbp_bioemu.png` — **USE WITH CAVEAT**

TBP (1TGH) docked BioEmu1 ensemble. Same note as tbp_af3.

## 2. Pipeline details, including relaxed vs frozen DNA

### `R1_ca_rmsd_stages.png` — **USE**

Ca-RMSD through the dock -> minimize stages. Regenerated 2026-10-28 (2c2b369), 12 pilots.

### `R2_per_residue_profiles.png` — **USE**

Per-residue displacement profiles across stages. Regenerated 2026-10-28.

### `R3_minimization_delta.png` — **USE**

What energy minimization actually moves. Regenerated 2026-10-28.

### `frozen_vs_relaxed_slope.png` — **USE**

THE frozen-vs-relaxed DNA panel and the benchmark headline in one: 23 paired tests over 12 pilots, 9
positive, and the only test surviving BH-FDR is foxa-relaxed at -0.0364 [-0.0426,-0.0311], q=0.0099
-- a LOSS. Title it as the negative result it is. Generator: make_paired_stats.py (new, 2026-10-28).

### `I3_stage2_to_stage3.png` — **USE WITH CAVEAT**

Stage-2 -> Stage-3 interface change. Render is 2026-07-10 and predates the current pilot roster.

### `S2_stage_progression_ets1.png` — **USE WITH CAVEAT**

ETS1 stage-by-stage structural progression (2026-07-09 render). Illustrative; roster-independent.

### `F5_align_dna_displacement.png` — **USE WITH CAVEAT**

DNA displacement under the alignment step (2026-08-10). Predates the current roster.

## 3. Fidelity of the interface (fnat)

### `F1_fnat_distributions.png` — **USE**

Per-pilot fnat distributions. Regenerated 2026-10-28, 12 pilots.

### `F2_passrate_bars.png` — **USE**

Fraction of states clearing the fnat gate, per pilot. Regenerated 2026-10-28.

### `F3_fnat_vs_iRMSD.png` — **USE**

fnat against interface RMSD. Regenerated 2026-10-28.

### `F4_interface_size.png` — **USE**

Interface contact counts. Regenerated 2026-10-28.

### `I1_iRMSD_distributions.png` — **USE**

Interface-RMSD distributions. Regenerated 2026-10-28.

### `I2_iRMSD_seg.png` — **USE**

Interface RMSD split by segment. Regenerated 2026-10-28.

### `I4_interface_geometry.png` — **USE**

Interface geometry summary. Regenerated 2026-10-28.

### `S1_bestworst_ets1.png` — **USE WITH CAVEAT**

Best/worst scoring ETS1 states (2026-07-09 render).

### `S1_bestworst_lef1.png` — **USE WITH CAVEAT**

Best/worst scoring LEF1 states (2026-07-09 render).

## 4. DeepPBS training and evaluation (BioEmu1 pipeline)

### `P1_family_table.png` — **USE**

Pilot-to-benchmark-family roster. Regenerated 2026-10-28 with the corrected motif-level map.

### `P2_baseline_by_family.png` — **USE**

Baseline DeepPBS accuracy by family. Regenerated 2026-10-28; tbp excluded via
fig_common.QUARANTINED_ACCURACY.

### `P3_augeffect_by_family.png` — **USE**

Augmentation effect by MOTIF family, rebuilt 2026-10-28 as vertical violins and retitled to what it
shows: 'No motif family shows an augmentation gain that clears its own spread'. The August ETS
headline of +0.042 collapses to +0.0013 (50.9% positive, n=110) once the motif-level family map is
fixed and tbp is quarantined; current positives are TBP/beta-saddle +0.0217, HSF +0.0155, CSL/RBPJ
+0.0102, Forkhead +0.0096 -- a spread centred near zero. TWO THINGS TO SAY OUT LOUD IF ASKED: the
family axis is the 130-entry benchmark's motif family, NOT the pilot roster (so the p53-like bucket
is 5 benchmark entries, not a p53 pilot we ran), and the n are not independent because each family's
entries recur once per pilot model -- violin width overstates the evidence. Both now stated in the
caption.

### `M7_perfamily_seedlevel_accuracy_error.png` — **USE**

Per-pilot own-family accuracy and error at the level of the TRAINING SEED, rebuilt 2026-10-28 with a
committed generator (make_M7.py) -- the August PNG had none, and carried two roster errors now
fixed: it showed IRF (a RETIRED pilot) and TBP (accuracy-quarantined by the 1TGH->NDT80 mislabel) as
rows. Now 9 pilots; LEF1 is legitimately absent, having no same-family benchmark entries.
Deliberately NOT a violin: the unit of replication is the seed and there are only 5-6, so every seed
is drawn as its own point with the mean and a 95% t-CI beside it. Retitled 'Augmentation moves own-
family accuracy by less than the spread between training runs'. Carries review finding F6 in the
caption: torch.manual_seed is never called in any of the 264 runs, so the arms are NOT paired by
seed and must not be differenced seed-wise.

### `training_overfit_diagnostic.png` — **USE WITH CAVEAT**

Training/validation overfit diagnostic (2026-08-26 render).

## 5. DNA shape as a predictor of augmentation effects, and related results

### `B1_bend_decomposition.png` — **USE**

Bend fluctuation is carried by tilt and roll, not twist: holding two of three local DOFs at their
per-step mean, tilt-only reconstructs median 6.4 deg of bend IQR, roll-only 7.4 deg, twist-only 0.63
deg (<1 deg in 8/10 pilots, ~4.7% of signal; only TBP reaches 2.8 deg). n=10, purely structural --
the training-side findings and the tbp quarantine do not reach it.

### `B2_bend_localization.png` — **USE**

The fluctuation is centrally weighted: median per-step roll IQR 3.6 deg mid-duplex vs 2.1 deg at the
termini (1.7x roll, 1.6x tilt, n=10).

### `B4_shape_descriptor_forest.png` — **USE**

RECOMMENDED LEAD for section 5, and a replacement for reading the question off scatter plots. All 15
candidate descriptors against the own-family augmentation effect in one forest: dot = Spearman rho,
thin bar = bootstrap 95% CI, thick pale bar = leave-one-out range. Clean roster, n = 9. Two things
it shows that a scatter cannot. (1) No single descriptor predicts: 1 of 15 axes reaches p < 0.05
against 0.8 expected by chance, and nothing survives BH-FDR (min q = 0.37). (2) The structure is in
the SIGN by class -- all 5 dynamic-DNA descriptors negative (median rho -0.35), all 6 static-crystal
descriptors >= -0.01 (median +0.21); more conformational fluctuation goes with less augmentation
benefit. The dynamic-vs-static contrast (Mann-Whitney p = 0.0078) is DESCRIPTIVE only -- 15 rho
values from overlapping descriptors on the same 9 pilots are not independent observations, and the
figure says so. Vertical by default (descriptors on x); --orient h gives the horizontal forest.
Generator: mechanism/make_shape_forest.py.

### `B3_bend_reconstruction.png` — **USE**

THE TEST for the 'DNA shape predicts the augmentation effect' question, and the answer is mostly no.
Rebuilt 2026-10-29 with the quarantine scoped to the effect panels. Panels 1-2 use the clean roster
(n = 9, tbp excluded and drawn hollow in red); panel 3 is axis-vs-axis and keeps the full roster.
Headline: the August bend-IQR correlation does NOT survive the roster cleanup -- rho = -0.72, p =
0.019 (n = 10) with tbp, rho = -0.63, p = 0.067 (n = 9) without, and tbp is the MAXIMUM point on
that axis. The frozen arm never cleared it (-0.56 -> -0.39, p = 0.295). What DOES hold: the
predictive axis is an end-to-end FRAME-ORIENTATION measure (rho = +0.81 with bend_uu, p = 0.0026, n
= 11), not accumulated local curvature (rho = +0.05, p = 0.87). Do NOT title the section 'DNA shape
predicts the augmentation effect' -- a rho on 9 points with one high-leverage pilot is not a
predictor. Title it around WHICH descriptor, and note that the lab's own MGW-fluctuation axes reach
p < 0.11 nowhere.

### `iface_mgwfl_vs_accuracy.png` — **USE WITH CAVEAT**

NEGATIVE result, and an honest one worth showing: the lab's own MGW-fluctuation metric does NOT
track the augmentation effect (rho=-0.09 whole-duplex, -0.16 interface, both n.s.) while the global
bend axis does. Render is 2026-08-26; interface_mgwfl.py needs re-running on Endeavour, where the
AF3 pyCurves JSON lives.

### `M9_mgwfl_vs_effect_3axis.png` — **USE WITH CAVEAT**

MGW-FL against effect, three axes (2026-08-26). Companion to the negative above.

### `M8_mgwfl_companion.png` — **USE WITH CAVEAT**

MGW-FL companion panel (2026-08-26).

### `crossfamily_bend.png` — **USE WITH CAVEAT**

Cross-family bend comparison (2026-08-26 render).

### `samefamily_augmentation_effect.png` — **USE WITH CAVEAT**

Same-family augmentation effect (2026-08-26); see P3 note on the collapsed ETS claim.

### `crossfamily_augmentation_effect.png` — **USE WITH CAVEAT**

Cross-family augmentation effect (2026-08-26); same caveat.

### `crystal_vs_ensemble_mgw.png` — **NOT REPRODUCIBLE**

No committed generator anywhere in the repo -- cannot be reproduced or updated as it stands.

### `S2_shape_by_source.png` — **USE**

Per-base-pair Curves+ shape for EGR1 (1AAY) and CSL/RBPJ (3BRG) across ALL FIVE structure sources --
crystal, pipeline frozen, pipeline relaxed, AlphaFold3 and BioEmu2 -- every one run through the same
pyCurves build and the same two axis conventions, so the curves are directly comparable. This could
not be built before: the repo had no AF3 per-position pyCurves output at all and groove width had
never been computed on BioEmu2 frames. Produced by job cb8a60c0: 589 structures, 1178 JSON outputs,
0 failures. Five features (minor groove width, inclination, tip, x- and y-displacement). Reading it:
AF3's band is far the narrowest (median per-position IQR 0.105 A in groove width against 0.33-0.63
for the ensembles) because it has 10 samples AND is intrinsically rigid -- do not read its tightness
as precision. The frozen arm tracks the crystal almost exactly in groove width (median |deviation|
0.095 A) because its DNA IS the crystal duplex, so that agreement is definitional, not a result.
Generator: dna_relax/scripts/make_shape_by_source.py.

### `S1_mgw_two_panel.png` — **USE**

REPLACES mgw_fl_all12_panels.png. Two pilots chosen to BRACKET the effect, not flatter it: engrailed
(relaxed band 2.8x wider than frozen, the strongest of six) and LEF1 (1.6x, the weakest). Claim-
titled 'Relaxing the DNA widens the local groove fluctuation in every pilot' -- all six ratios
exceed 1 and the script asserts it. Per-position minor groove width as median + q25-q75 band, so
level and fluctuation read at once; the crystal is one structure and so has no band. Positions are
kept only where BOTH arms reach 20 states (24 of 142 dropped) -- pyCurves leaves some positions on a
handful of states, and that was actively distorting the old picture: FOXA looked like the weakest
pilot at 1.13x purely because its positions 2, 12 and 13 rest on n = 2-4. With the floor FOXA is
1.65x and LEF1 is the true minimum. Generator: dna_relax/scripts/make_mgw_panels.py.

### `mgwfl_spectrum_by_tf.png` — **NOT REPRODUCIBLE**

No committed generator.

### `shape_fidelity_matrix.png` — **NOT REPRODUCIBLE**

No committed generator.

### `engrailed_mgwfl_exemplar.png` — **NOT REPRODUCIBLE**

No committed generator.

### `ets1_dna_shape.png` — **USE**

Per-step DNA shape profile for ets1, regenerated 2026-10-28 (2c2b369).

### `egr1_dna_shape.png` — **USE**

Per-step DNA shape profile for egr1, regenerated 2026-10-28 (2c2b369).

### `engrailed_dna_shape.png` — **USE**

Per-step DNA shape profile for engrailed, regenerated 2026-10-28 (2c2b369).

### `foxa_dna_shape.png` — **USE**

Per-step DNA shape profile for foxa, regenerated 2026-10-28 (2c2b369).

### `lef1_dna_shape.png` — **USE**

Per-step DNA shape profile for lef1, regenerated 2026-10-28 (2c2b369).

### `tbp_dna_shape.png` — **USE**

Per-step DNA shape profile for tbp, regenerated 2026-10-28 (2c2b369).

### `csl_dna_shape.png` — **USE**

Per-step DNA shape profile for csl, regenerated 2026-10-28 (2c2b369).

### `err_dna_shape.png` — **USE**

Per-step DNA shape profile for err, regenerated 2026-10-28 (2c2b369).

### `nfat_dna_shape.png` — **USE**

Per-step DNA shape profile for nfat, regenerated 2026-10-28 (2c2b369).

### `runx_dna_shape.png` — **USE**

Per-step DNA shape profile for runx, regenerated 2026-10-28 (2c2b369).

### `hsf_dna_shape.png` — **USE**

Per-step DNA shape profile for hsf, regenerated 2026-10-28 (2c2b369).

### `ndt80_dna_shape.png` — **USE**

Per-step DNA shape profile for ndt80, regenerated 2026-10-28 (2c2b369).

## 6. BioEmu2 initial results

### `BE1a_bend_agreement.png` — **USE**

BioEmu2's sampled duplex reproduces the crystal bend, Spearman rho=0.99, n=11, median |error| 2.27
deg, within 3 deg on 8/11 -- including TBP's 110 deg kink (108.22 vs 110.10) and LEF1's 85.50 deg
(87.30). MANDATORY CAVEAT, already in the title and caption: the pilots are deposited PDB entries
and BioEmu2 is PDB-trained, so this may be recall rather than prediction. It is NOT a held-out test.
The earlier 'rebuilds the bend it was never shown' framing was withdrawn (commit d6053d6).

### `BE1b_bend_deviation.png` — **USE**

Per-TF signed bend deviation from crystal, BioEmu2 vs pipeline. The pipeline sits on zero by
construction (it is handed the crystal duplex); BioEmu2 straddles it. Same held-out caveat as BE1a.

### `BE1c_bp_width.png` — **USE**

Per-base-pair C1'-C1' width along the duplex. Mean |deviation| from crystal 0.25 A (BioEmu2) vs 0.24
A (pipeline frozen) over 10 TFs; ndt80 excluded, different bp count.

### `BE2_fnat_vs_pipeline.png` — **USE**

THE dissociation, and the strongest BioEmu2 result: BioEmu2 median fnat exceeds the pipeline frozen
arm in 9 of 11 pilots (ets1 0.804 vs 0.783, median iRMSD 0.604 vs 0.962 A, CLES 0.68/0.76,
p=1.2e-5/2.3e-10), collapsing only on tbp (0.000 vs 0.762) and ndt80 (0.000 vs 0.306). Yet the
DeepPBS benchmark is null: BioEmu1 mean dPearson -0.0130 (positive 3/9), BioEmu2 -0.0169 (positive
1/9), nothing at q<0.1. Better interfaces, better DNA, no accuracy gain -> points at the shared-
label objective, not the structures.

## `_superseded/` — do not put these on the poster

### `D1_diversity.png`

Superseded by D1b_diversity_bioemu2.png. 2026-08-10, pre-ndt80, still contains retired pilots.

### `mgw_fl_all12_panels.png`

Superseded by S1_mgw_two_panel.png. No committed generator, a 12-panel layout still carrying the
retired dux4 pilot, and its per-position band gave equal visual weight to positions resting on a
single state.

### `M4_dnaflex_vs_effect.png`

Rests on the withdrawn bend-IQR axis. See B3 for the resolution.

### `M4b_bend_iqr_labeled.png`

Withdrawn bend-IQR axis.

### `M6_static_vs_dynamic.png`

Rests on the withdrawn bend-IQR axis. The static induced-fit index also fails on its own terms: a
median split puts ETS1 and TBP in the same group (Welch p=0.085, wrong direction).

### `M1_apo_holo_mechanism.png`

M1 reachability is withdrawn; retained only for reference.

### `BE1_bioemu2_dna_shape.png`

Original 3-panel composite, split into BE1a/BE1b/BE1c and retitled. Retained because the standing
poster audit still references it by name.

### `dux4_dna_shape.png`

dux4 is a RETIRED pilot (fig_common.RETIRED).

