#!/usr/bin/env python3
"""Collect poster-candidate figures into docs/poster/<section>/.

Figures are extracted from a git REF (default HEAD), not from the working tree.
This is deliberate: on 2026-10-28 the working tree was found holding the
pre-regeneration (2026-08-27) renders of the F/I/R/P/M suite while HEAD held the
refreshed ones from commit 2c2b369, so copying from disk would have silently
shipped stale figures. Pinning to a ref makes the provenance checkable.

Usage:
    python docs/poster/collect_figures.py [--ref HEAD] [--outdir docs/poster]
"""
from __future__ import annotations
import argparse, subprocess, sys, textwrap
from pathlib import Path

# status: "use"        -> regenerated on current data, claim stands
#         "caveat"     -> usable but the note must travel with it
#         "norebuild"  -> figure has no committed generator; cannot be reproduced
#         "superseded" -> kept only so you can see what it used to say
A = "analysis/figures"
D = "analysis/analyses/dna_relax/figures"
M = "analysis/analyses/mechanism/figures"
V = "analysis/analyses/diversity/figures"
P = "analysis/figures/pymol"

FIGS: list[tuple[str, str, str, str, str]] = [
 # ---------------- 1. the need for the pipeline, and structural diversity ----
 ("1_need_and_diversity", V, "D1a_diversity_af3_vs_bioemu1.png", "use",
  "Two-arm version of D1b: AF3 vs BioEmu 1 only, same quantity, axis, ordering, colours and 13 A clip, so the "
  "two can be read side by side (show this first, then D1b to introduce BioEmu2). The point of the panel is the "
  "order-of-magnitude gap: AF3 per-pilot median pairwise Ca-RMSD 0.10-0.93 A against BioEmu 1's 1.50-5.95 A. "
  "Note n is 10 for AF3 against ~88-100 for BioEmu, printed under every arm -- medians are comparable, tails "
  "are not. Rendered with: plot_diversity_bioemu2.py --arms af3,bioemu --font-scale 1.35."),
 ("1_need_and_diversity", V, "D1b_diversity_bioemu2.png", "use",
  "Three-arm diversity figure: BioEmu2 ensembles alongside AF3 and the BioEmu1 pipeline. Supersedes "
  "D1_diversity.png. HSF has no BioEmu2 ensemble yet and is marked as missing rather than dropped. Rendered with: plot_diversity_bioemu2.py --font-scale 1.35."),
 ("1_need_and_diversity", D, "af3_vs_ensemble_mgwfl.png", "caveat",
  "AF3 gives one near-rigid duplex -- the core motivation for sampling. RENDER IS STALE (2026-08-26). "
  "Numbers were recomputed 2026-10-28 from af3_vs_ensemble_mgwfl.csv: per-pilot median ratio 5.68x frozen "
  "(>1 in 9/11, paired t p=0.0073) and 5.47x relaxed (11/11, p=0.0005); AF3's own MGW-FL spans 0.09-0.24 A. "
  "Do NOT quote the 4.60x/4.88x in presentation_structure_v5 -- that is a ratio-of-medians over a 12-pilot "
  "set still containing the retired dux4. Re-render before use."),
 ("1_need_and_diversity", P, "ensembles_montage.png", "caveat",
  "All-pilot AF3-vs-BioEmu montage (2026-08-10). Predates the ndt80 addition and the dux4/irf retirement."),
 ("1_need_and_diversity", P, "ets1_af3.png",      "use", "ETS1 (1K79) AF3 prediction, house render style."),
 ("1_need_and_diversity", P, "ets1_bioemu.png",   "use", "ETS1 (1K79) docked BioEmu1 ensemble."),
 ("1_need_and_diversity", P, "egr1_af3.png",      "use", "EGR1 (1AAY) AF3 prediction."),
 ("1_need_and_diversity", P, "egr1_bioemu.png",   "use", "EGR1 (1AAY) docked BioEmu1 ensemble."),
 ("1_need_and_diversity", P, "csl_af3.png",       "use", "CSL/RBPJ (3BRG) AF3 prediction."),
 ("1_need_and_diversity", P, "csl_bioemu.png",    "use", "CSL/RBPJ (3BRG) docked BioEmu1 ensemble."),
 ("1_need_and_diversity", P, "lef1_af3.png",      "use", "LEF1 (2LEF) AF3 -- an 85 deg bender, good contrast case."),
 ("1_need_and_diversity", P, "lef1_bioemu.png",   "use", "LEF1 (2LEF) docked BioEmu1 ensemble."),
 ("1_need_and_diversity", P, "tbp_af3.png",       "caveat",
  "TBP (1TGH) AF3. Structural renders of tbp are fine; only its PWM/accuracy rows are quarantined."),
 ("1_need_and_diversity", P, "tbp_bioemu.png",    "caveat", "TBP (1TGH) docked BioEmu1 ensemble. Same note as tbp_af3."),
 ("1_need_and_diversity", A, "D1_diversity.png",  "superseded",
  "Superseded by D1b_diversity_bioemu2.png. 2026-08-10, pre-ndt80, still contains retired pilots."),

 # ---------------- 2. pipeline details, frozen vs relaxed DNA ---------------
 ("2_pipeline", A, "R1_ca_rmsd_stages.png", "use",
  "Ca-RMSD through the dock -> minimize stages. Regenerated 2026-10-28 (2c2b369), 12 pilots."),
 ("2_pipeline", A, "R2_per_residue_profiles.png", "use", "Per-residue displacement profiles across stages. Regenerated 2026-10-28."),
 ("2_pipeline", A, "R3_minimization_delta.png", "use", "What energy minimization actually moves. Regenerated 2026-10-28."),
 ("2_pipeline", A, "frozen_vs_relaxed_slope.png", "use",
  "THE frozen-vs-relaxed DNA panel and the benchmark headline in one: 23 paired tests over 12 pilots, "
  "9 positive, and the only test surviving BH-FDR is foxa-relaxed at -0.0364 [-0.0426,-0.0311], q=0.0099 "
  "-- a LOSS. Title it as the negative result it is. Generator: make_paired_stats.py (new, 2026-10-28)."),
 ("2_pipeline", A, "I3_stage2_to_stage3.png", "caveat",
  "Stage-2 -> Stage-3 interface change. Render is 2026-07-10 and predates the current pilot roster."),
 ("2_pipeline", P, "S2_stage_progression_ets1.png", "caveat",
  "ETS1 stage-by-stage structural progression (2026-07-09 render). Illustrative; roster-independent."),
 ("2_pipeline", A, "F5_align_dna_displacement.png", "caveat",
  "DNA displacement under the alignment step (2026-08-10). Predates the current roster."),

 # ---------------- 3. interface fidelity (fnat) -----------------------------
 ("3_interface_fnat", A, "F1_fnat_distributions.png", "use", "Per-pilot fnat distributions. Regenerated 2026-10-28, 12 pilots."),
 ("3_interface_fnat", A, "F2_passrate_bars.png", "use", "Fraction of states clearing the fnat gate, per pilot. Regenerated 2026-10-28."),
 ("3_interface_fnat", A, "F3_fnat_vs_iRMSD.png", "use", "fnat against interface RMSD. Regenerated 2026-10-28."),
 ("3_interface_fnat", A, "F4_interface_size.png", "use", "Interface contact counts. Regenerated 2026-10-28."),
 ("3_interface_fnat", A, "I1_iRMSD_distributions.png", "use", "Interface-RMSD distributions. Regenerated 2026-10-28."),
 ("3_interface_fnat", A, "I2_iRMSD_seg.png", "use", "Interface RMSD split by segment. Regenerated 2026-10-28."),
 ("3_interface_fnat", A, "I4_interface_geometry.png", "use", "Interface geometry summary. Regenerated 2026-10-28."),
 ("3_interface_fnat", P, "S1_bestworst_ets1.png", "caveat", "Best/worst scoring ETS1 states (2026-07-09 render)."),
 ("3_interface_fnat", P, "S1_bestworst_lef1.png", "caveat", "Best/worst scoring LEF1 states (2026-07-09 render)."),

 # ---------------- 4. DeepPBS training and evaluation -----------------------
 ("4_deeppbs_eval", A, "P1_family_table.png", "use", "Pilot-to-benchmark-family roster. Regenerated 2026-10-28 with the corrected motif-level map."),
 ("4_deeppbs_eval", A, "P2_baseline_by_family.png", "use",
  "Baseline DeepPBS accuracy by family. Regenerated 2026-10-28; tbp excluded via fig_common.QUARANTINED_ACCURACY."),
 ("4_deeppbs_eval", A, "P3_augeffect_by_family.png", "use",
  "Augmentation effect by MOTIF family, rebuilt 2026-10-28 as vertical violins and retitled to what it shows: "
  "'No motif family shows an augmentation gain that clears its own spread'. The August ETS headline of +0.042 "
  "collapses to +0.0013 (50.9% positive, n=110) once the motif-level family map is fixed and tbp is "
  "quarantined; current positives are TBP/beta-saddle +0.0217, HSF +0.0155, CSL/RBPJ +0.0102, Forkhead "
  "+0.0096 -- a spread centred near zero. TWO THINGS TO SAY OUT LOUD IF ASKED: the family axis is the "
  "130-entry benchmark's motif family, NOT the pilot roster (so the p53-like bucket is 5 benchmark entries, "
  "not a p53 pilot we ran), and the n are not independent because each family's entries recur once per pilot "
  "model -- violin width overstates the evidence. Both now stated in the caption."),
 ("4_deeppbs_eval", M, "M7_perfamily_seedlevel_accuracy_error.png", "use",
  "Per-pilot own-family accuracy and error at the level of the TRAINING SEED, rebuilt 2026-10-28 with a "
  "committed generator (make_M7.py) -- the August PNG had none, and carried two roster errors now fixed: it "
  "showed IRF (a RETIRED pilot) and TBP (accuracy-quarantined by the 1TGH->NDT80 mislabel) as rows. Now 9 "
  "pilots; LEF1 is legitimately absent, having no same-family benchmark entries. Deliberately NOT a violin: "
  "the unit of replication is the seed and there are only 5-6, so every seed is drawn as its own point with "
  "the mean and a 95% t-CI beside it. Retitled 'Augmentation moves own-family accuracy by less than the "
  "spread between training runs'. Carries review finding F6 in the caption: torch.manual_seed is never "
  "called in any of the 264 runs, so the arms are NOT paired by seed and must not be differenced seed-wise."),
 ("4_deeppbs_eval", D, "training_overfit_diagnostic.png", "caveat", "Training/validation overfit diagnostic (2026-08-26 render)."),

 # ---------------- 5. DNA shape ---------------------------------------------
 ("5_dna_shape", M, "B1_bend_decomposition.png", "use",
  "Bend fluctuation is carried by tilt and roll, not twist: holding two of three local DOFs at their per-step "
  "mean, tilt-only reconstructs median 6.4 deg of bend IQR, roll-only 7.4 deg, twist-only 0.63 deg "
  "(<1 deg in 8/10 pilots, ~4.7% of signal; only TBP reaches 2.8 deg). n=10, purely structural -- the "
  "training-side findings and the tbp quarantine do not reach it."),
 ("5_dna_shape", M, "B2_bend_localization.png", "use",
  "The fluctuation is centrally weighted: median per-step roll IQR 3.6 deg mid-duplex vs 2.1 deg at the termini "
  "(1.7x roll, 1.6x tilt, n=10)."),
 ("5_dna_shape", M, "B4_shape_descriptor_forest.png", "use",
  "RECOMMENDED LEAD for section 5, and a replacement for reading the question off scatter plots. All 15 "
  "candidate descriptors against the own-family augmentation effect in one forest: dot = Spearman rho, thin "
  "bar = bootstrap 95% CI, thick pale bar = leave-one-out range. Clean roster, n = 9. Two things it shows "
  "that a scatter cannot. (1) No single descriptor predicts: 1 of 15 axes reaches p < 0.05 against 0.8 "
  "expected by chance, and nothing survives BH-FDR (min q = 0.37). (2) The structure is in the SIGN by "
  "class -- all 5 dynamic-DNA descriptors negative (median rho -0.35), all 6 static-crystal descriptors "
  ">= -0.01 (median +0.21); more conformational fluctuation goes with less augmentation benefit. The "
  "dynamic-vs-static contrast (Mann-Whitney p = 0.0078) is DESCRIPTIVE only -- 15 rho values from "
  "overlapping descriptors on the same 9 pilots are not independent observations, and the figure says so. "
  "Vertical by default (descriptors on x); --orient h gives the horizontal forest. Generator: mechanism/make_shape_forest.py."),
 ("5_dna_shape", M, "B3_bend_reconstruction.png", "use",
  "THE TEST for the 'DNA shape predicts the augmentation effect' question, and the answer is mostly no. "
  "Rebuilt 2026-10-29 with the quarantine scoped to the effect panels. Panels 1-2 use the clean roster "
  "(n = 9, tbp excluded and drawn hollow in red); panel 3 is axis-vs-axis and keeps the full roster. "
  "Headline: the August bend-IQR correlation does NOT survive the roster cleanup -- rho = -0.72, p = 0.019 "
  "(n = 10) with tbp, rho = -0.63, p = 0.067 (n = 9) without, and tbp is the MAXIMUM point on that axis. The "
  "frozen arm never cleared it (-0.56 -> -0.39, p = 0.295). What DOES hold: the predictive axis is an "
  "end-to-end FRAME-ORIENTATION measure (rho = +0.81 with bend_uu, p = 0.0026, n = 11), not accumulated local "
  "curvature (rho = +0.05, p = 0.87). Do NOT title the section 'DNA shape predicts the augmentation effect' "
  "-- a rho on 9 points with one high-leverage pilot is not a predictor. Title it around WHICH descriptor, "
  "and note that the lab's own MGW-fluctuation axes reach p < 0.11 nowhere."),
 ("5_dna_shape", D, "iface_mgwfl_vs_accuracy.png", "caveat",
  "NEGATIVE result, and an honest one worth showing: the lab's own MGW-fluctuation metric does NOT track the "
  "augmentation effect (rho=-0.09 whole-duplex, -0.16 interface, both n.s.) while the global bend axis does. "
  "Render is 2026-08-26; interface_mgwfl.py needs re-running on Endeavour, where the AF3 pyCurves JSON lives."),
 ("5_dna_shape", M, "M9_mgwfl_vs_effect_3axis.png", "caveat", "MGW-FL against effect, three axes (2026-08-26). Companion to the negative above."),
 ("5_dna_shape", M, "M8_mgwfl_companion.png", "caveat", "MGW-FL companion panel (2026-08-26)."),
 ("5_dna_shape", D, "crossfamily_bend.png", "caveat", "Cross-family bend comparison (2026-08-26 render)."),
 ("5_dna_shape", D, "samefamily_augmentation_effect.png", "caveat", "Same-family augmentation effect (2026-08-26); see P3 note on the collapsed ETS claim."),
 ("5_dna_shape", D, "crossfamily_augmentation_effect.png", "caveat", "Cross-family augmentation effect (2026-08-26); same caveat."),
 ("5_dna_shape", D, "crystal_vs_ensemble_mgw.png", "norebuild", "No committed generator anywhere in the repo -- cannot be reproduced or updated as it stands."),
 ("5_dna_shape", D, "S2_shape_by_source.png", "use",
  "Per-base-pair Curves+ shape for EGR1 (1AAY) and CSL/RBPJ (3BRG) across ALL FIVE structure sources -- "
  "crystal, pipeline frozen, pipeline relaxed, AlphaFold3 and BioEmu2 -- every one run through the same "
  "pyCurves build and the same two axis conventions, so the curves are directly comparable. This could not be "
  "built before: the repo had no AF3 per-position pyCurves output at all and groove width had never been "
  "computed on BioEmu2 frames. Produced by job cb8a60c0: 589 structures, 1178 JSON outputs, 0 failures. "
  "Five features (minor groove width, inclination, tip, x- and y-displacement). Reading it: AF3's band is "
  "far the narrowest (median per-position IQR 0.105 A in groove width against 0.33-0.63 for the ensembles) "
  "because it has 10 samples AND is intrinsically rigid -- do not read its tightness as precision. The "
  "frozen arm tracks the crystal almost exactly in groove width (median |deviation| 0.095 A) because its DNA "
  "IS the crystal duplex, so that agreement is definitional, not a result. Generator: "
  "dna_relax/scripts/make_shape_by_source.py."),
 ("5_dna_shape", D, "S1_mgw_two_panel.png", "use",
  "REPLACES mgw_fl_all12_panels.png. Two pilots chosen to BRACKET the effect, not flatter it: engrailed "
  "(relaxed band 2.8x wider than frozen, the strongest of six) and LEF1 (1.6x, the weakest). Claim-titled "
  "'Relaxing the DNA widens the local groove fluctuation in every pilot' -- all six ratios exceed 1 and the "
  "script asserts it. Per-position minor groove width as median + q25-q75 band, so level and fluctuation "
  "read at once; the crystal is one structure and so has no band. Positions are kept only where BOTH arms "
  "reach 20 states (24 of 142 dropped) -- pyCurves leaves some positions on a handful of states, and that "
  "was actively distorting the old picture: FOXA looked like the weakest pilot at 1.13x purely because its "
  "positions 2, 12 and 13 rest on n = 2-4. With the floor FOXA is 1.65x and LEF1 is the true minimum. "
  "Generator: dna_relax/scripts/make_mgw_panels.py."),
 ("5_dna_shape", D, "mgw_fl_all12_panels.png", "superseded",
  "Superseded by S1_mgw_two_panel.png. No committed generator, a 12-panel layout still carrying the retired "
  "dux4 pilot, and its per-position band gave equal visual weight to positions resting on a single state."),
 ("5_dna_shape", D, "mgwfl_spectrum_by_tf.png", "norebuild", "No committed generator."),
 ("5_dna_shape", D, "shape_fidelity_matrix.png", "norebuild", "No committed generator."),
 ("5_dna_shape", D, "engrailed_mgwfl_exemplar.png", "norebuild", "No committed generator."),
 ("5_dna_shape", M, "M4_dnaflex_vs_effect.png", "superseded", "Rests on the withdrawn bend-IQR axis. See B3 for the resolution."),
 ("5_dna_shape", M, "M4b_bend_iqr_labeled.png", "superseded", "Withdrawn bend-IQR axis."),
 ("5_dna_shape", M, "M6_static_vs_dynamic.png", "superseded",
  "Rests on the withdrawn bend-IQR axis. The static induced-fit index also fails on its own terms: a median "
  "split puts ETS1 and TBP in the same group (Welch p=0.085, wrong direction)."),
 ("5_dna_shape", A, "M1_apo_holo_mechanism.png", "superseded", "M1 reachability is withdrawn; retained only for reference."),

 # ---------------- 6. BioEmu2 -----------------------------------------------
 ("6_bioemu2", D, "BE1a_bend_agreement.png", "use",
  "BioEmu2's sampled duplex reproduces the crystal bend, Spearman rho=0.99, n=11, median |error| 2.27 deg, "
  "within 3 deg on 8/11 -- including TBP's 110 deg kink (108.22 vs 110.10) and LEF1's 85.50 deg (87.30). "
  "MANDATORY CAVEAT, already in the title and caption: the pilots are deposited PDB entries and BioEmu2 is "
  "PDB-trained, so this may be recall rather than prediction. It is NOT a held-out test. The earlier "
  "'rebuilds the bend it was never shown' framing was withdrawn (commit d6053d6)."),
 ("6_bioemu2", D, "BE1b_bend_deviation.png", "use",
  "Per-TF signed bend deviation from crystal, BioEmu2 vs pipeline. The pipeline sits on zero by construction "
  "(it is handed the crystal duplex); BioEmu2 straddles it. Same held-out caveat as BE1a."),
 ("6_bioemu2", D, "BE1c_bp_width.png", "use",
  "Per-base-pair C1'-C1' width along the duplex. Mean |deviation| from crystal 0.25 A (BioEmu2) vs 0.24 A "
  "(pipeline frozen) over 10 TFs; ndt80 excluded, different bp count."),
 ("6_bioemu2", D, "BE2_fnat_vs_pipeline.png", "use",
  "THE dissociation, and the strongest BioEmu2 result: BioEmu2 median fnat exceeds the pipeline frozen arm in "
  "9 of 11 pilots (ets1 0.804 vs 0.783, median iRMSD 0.604 vs 0.962 A, CLES 0.68/0.76, p=1.2e-5/2.3e-10), "
  "collapsing only on tbp (0.000 vs 0.762) and ndt80 (0.000 vs 0.306). Yet the DeepPBS benchmark is null: "
  "BioEmu1 mean dPearson -0.0130 (positive 3/9), BioEmu2 -0.0169 (positive 1/9), nothing at q<0.1. "
  "Better interfaces, better DNA, no accuracy gain -> points at the shared-label objective, not the structures."),
 ("6_bioemu2", D, "BE1_bioemu2_dna_shape.png", "superseded",
  "Original 3-panel composite, split into BE1a/BE1b/BE1c and retitled. Retained because the standing poster "
  "audit still references it by name."),
]

# per-TF DNA shape panels, all regenerated 2026-10-28 in 2c2b369
PER_TF = ["ets1","egr1","engrailed","foxa","lef1","tbp","csl","err","nfat","runx","hsf","ndt80"]
for tf in PER_TF:
    FIGS.append(("5_dna_shape", D, f"{tf}_dna_shape.png", "use",
                 f"Per-step DNA shape profile for {tf}, regenerated 2026-10-28 (2c2b369)."))
FIGS.append(("5_dna_shape", D, "dux4_dna_shape.png", "superseded", "dux4 is a RETIRED pilot (fig_common.RETIRED)."))

SECTION_TITLES = {
    "1_need_and_diversity": "1. The need for the pipeline, and the diversity of structures (AF3 and docked BioEmu)",
    "2_pipeline":           "2. Pipeline details, including relaxed vs frozen DNA",
    "3_interface_fnat":     "3. Fidelity of the interface (fnat)",
    "4_deeppbs_eval":       "4. DeepPBS training and evaluation (BioEmu1 pipeline)",
    "5_dna_shape":          "5. DNA shape as a predictor of augmentation effects, and related results",
    "6_bioemu2":            "6. BioEmu2 initial results",
}
BADGE = {"use": "USE", "caveat": "USE WITH CAVEAT", "norebuild": "NOT REPRODUCIBLE", "superseded": "SUPERSEDED"}


def git_show(ref: str, path: str, dest: Path) -> bool:
    p = subprocess.run(["git", "show", f"{ref}:{path}"], capture_output=True)
    if p.returncode != 0:
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(p.stdout)
    return True


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default="HEAD")
    ap.add_argument("--outdir", default="docs/poster")
    a = ap.parse_args()
    out = Path(a.outdir)
    sha = subprocess.run(["git", "rev-parse", "--short", a.ref],
                         capture_output=True, text=True).stdout.strip()

    copied, missing = [], []
    for section, src, name, status, claim in FIGS:
        sub = "_superseded" if status == "superseded" else section
        dest = out / sub / name
        if git_show(a.ref, f"{src}/{name}", dest):
            copied.append((section, sub, name, status, claim))
        else:
            missing.append(f"{src}/{name}")

    lines = [f"# Poster figure candidates", "",
             f"Extracted from git ref `{a.ref}` (`{sha}`) by `docs/poster/collect_figures.py`.",
             "", "Figures come from the git ref, NOT the working tree: on 2026-10-28 the working",
             "tree was found holding the pre-regeneration (2026-08-27) renders of the F/I/R/P/M",
             "suite while HEAD held the refreshed ones from `2c2b369`.", "",
             "Status key:", "",
             "| badge | meaning |", "|---|---|",
             "| USE | regenerated on current data; the stated claim stands |",
             "| USE WITH CAVEAT | usable, but the note must travel with the figure |",
             "| NOT REPRODUCIBLE | no committed generator; cannot be regenerated as it stands |",
             "| SUPERSEDED | kept in `_superseded/` only so you can see what it used to say |", ""]

    for section in SECTION_TITLES:
        rows = [r for r in copied if r[0] == section and r[3] != "superseded"]
        if not rows:
            continue
        lines += [f"## {SECTION_TITLES[section]}", ""]
        for _, sub, name, status, claim in rows:
            lines += [f"### `{name}` — **{BADGE[status]}**", ""]
            lines += textwrap.wrap(claim, 100) + [""]

    sup = [r for r in copied if r[3] == "superseded"]
    if sup:
        lines += ["## `_superseded/` — do not put these on the poster", ""]
        for _, sub, name, status, claim in sup:
            lines += [f"### `{name}`", ""] + textwrap.wrap(claim, 100) + [""]

    if missing:
        lines += ["## Not found at this ref", ""] + [f"- `{m}`" for m in missing] + [""]

    (out / "MANIFEST.md").write_text("\n".join(lines) + "\n")
    print(f"ref {a.ref} ({sha}): copied {len(copied)}, missing {len(missing)}")
    for m in missing:
        print("  MISSING:", m)
    return 0


if __name__ == "__main__":
    sys.exit(main())
