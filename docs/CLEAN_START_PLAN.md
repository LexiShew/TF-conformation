# Clean-start plan (created 2026-12-02)

**Goal:** discard all stale / possibly TBP-contaminated results, keep only scripts and non-regenerable inputs, then rerun the full pipeline and every analysis from scratch with generalizable scripts.

**Decision (user, 2026-12-02):** prefer hours-to-days of rerunning over sorting which results are still valid. A full backup replaces the "archive with dated filenames" idea.

**Rules**
- Claude does not run `git commit` / `git push`; it gives the commands for the user to run.
- Do not delete anything until step 1 (backup) is verified.
- Update the Status column and the Log at the bottom as steps complete.

## Background: the TBP error
- `config/pilots/tbp.sh` labelled 1TGH (TBP) with NDT80's motif (`PWM_LABEL=MA0343.1.jaspar`) and scored it on NDT80 test entries (`TEST_PWM_FILTER=MA0343`).
- Introduced when the TBP pilot was created (exact date: see step 2). Diagnosed 2026-10-05, config fixed 2026-10-15.
- Error entered at stage 4 (`Y_pwm` in every npz), so stages 4-7 for TBP and anything pooled across pilots are invalid. Stages 1-3 are unaffected.
- Evidence docs (keep): `docs/tbp_label_audit.md`, `docs/tbp_label_error_downstream.md`, `output/stage7_eval/tbp_label_audit/`.
- Signature: `grep -rl '1tgh_state_[0-9]*_MA0343' .`; correct TBP npz are `1tgh_state_NNN_TBP_HUMAN.H11MO.0.A.npz`.
- Note: file mtimes are unreliable (bulk-touched 2026-08-27, 10-15, 10-21, 10-29 by copies/refactors).

## Steps

| # | Step | Status |
|---|------|--------|
| 1 | **Back up.** (a) Laptop: `backups/TF-conformation.backup.20261202/` (9.5 GB, checksum-verified). (b) Cluster snapshot (`/project2/rohs_102/shewchuk/TF-conformation`) pulled to `backups/TF-conformation.cluster.20261202/` (hardlinked against (a)); checksum-verified 2026-12-02 (only `.git` ref/log files differ). Cluster-only results: `af3/output/{dux4_5z6z,irf_1if1}`, `output/{stage3_min_be2,stage4_npz_be2,stage5_aug_be2}`. (c) User decision 2026-12-02: laptop copy is sufficient, no off-machine copy | done |
| 2 | **Date the TBP error** (done 2026-12-02): wrong label (`PWM_LABEL=MA0343.1.jaspar`, `TEST_PWM_FILTER=MA0343`) present in `config/pilots/tbp.sh` since the first commit `472ae3b` (2026-05-21). First contaminated artifacts: `output/stage4_npz/tbp/1tgh_state_001_MA0343.1.jaspar.npz`, 2026-07-06 17:43. Diagnosed 2026-10-05; config corrected 2026-10-15; registry-generated configs `7977ac4` 2026-10-20. Contamination window = all TBP stage 4+ results and anything pooling them, 2026-07-06 to 2026-10-15. TBP stages 1-3 unaffected. Only other config whose label/filter changed at the registry switch: `foxa` test filter widened (`MA1683\|FOXA` -> `FOXO\|FOXA\|MA1683`) | done |
| 3 | **GitHub** (done 2026-12-02): `.gitignore` `output/` anchored to `/output/`; per-TF AF3 scores/summary/terms now tracked; tag `pre-reset-2026-12` pushed; laptop, GitHub and cluster all at `c63a04c`. Cluster's unpushed commit `d72014e` (seed-paired bioemu2 benchmark) merged and pushed. No weights pushed (contaminated or to be retrained); upload final weights after clean rerun via Releases / Zenodo / LFS | done |
| 4 | **Remove DUX4 and IRF pilots** (user decision 2026-12-02: IRF dropped entirely, like DUX4; IRF chains were scrambled, possibly palindromic DNA). Delete pilot scripts/config/results, incl. `af3/output/{dux4_5z6z,irf_1if1}` on the cluster, `stage7_eval/ab_idfiles/id_irf_ab.txt`, `samefam_irf_*` figures. `irf`/`1if1` also appears in analysis scripts (`make_M7.py`, `make_samefamily.py`, `make_bend_decomposition.py`, `fig_common.py`, `stats.py`) and CSVs, and in benchmark inputs (`data/folds`, `config/deeppbs_pdb_pwms.csv`, `bioemu2/worklist`); classify pilot vs benchmark before touching. First classify every `dux4` hit: `data/folds/*.txt`, `stage5_build_aug/folds*`, `config/pilots.tsv`, `config/bioemu_pdb_classification.tsv`, `config/deeppbs_pdb_pwms.csv`, `palette.py`, `analysis/common/fig_common.py`, `analysis/analyses/dna_relax/scripts/make_mgw_panels.py`, `analysis/analyses/mechanism/make_samefamily.py`. Benchmark entries in fold files are inputs: leave unless user confirms. **Local deletion done 2026-12-02** (see `docs/dux4_irf_removal_inventory.md`); cluster-side deletion done 2026-12-02 (archive: `/project2/rohs_102/shewchuk/archive/TF-conformation_dux4_irf_2026-12-02.tar.gz`). Benchmark folds/inputs deliberately left alone. Remaining: strip dux4/irf pilot branches from scripts (fold into step 6) | done except script cleanup |
| 5 | **Delete regenerable results** (list below + preflight findings). Preflight done 2026-12-02. **Local deletion done 2026-12-02**; cluster deletion pending go-ahead (cluster repo must `git pull` first) | local done |
| 6 | **Review and refactor scripts** (on the clean tree; missing-path failures reveal hardcoding): check math, remove hardcoded paths, standardize output names (`YYYY-MM-DD_<analysis>_<pilot>.ext`), write provenance sidecar (git hash, date, inputs). Start with `analysis/common/` | todo |
| 7 | **Meta runner**: `run_all_analyses` driven by `config/pilots.tsv` so new pilots need only a registry entry | todo |
| 8 | **Rerun full pipeline** stages (TBP with corrected label) then all analyses; check stage 2-3 seeding so old vs new numbers aren't mixed | todo |
| 9 | **Validation script**: flag outputs older than their inputs/scripts, any `MA0343` on TBP files, any `dux4`/`irf`; **check every pilot's `PWM_LABEL` against the TF of its crystal structure** (the TBP error was an unnoticed copy-paste; configs only show labels didn't change, not that they're right); run before every poster/deck build | todo |
| 10 | **Annotate docs** with contaminated TBP claims (6 files listed in `tbp_label_error_downstream.md`); rebuild poster/decks from new results; upload final weights | todo |

## Step 5 preflight findings (2026-12-02)
Read-only check; nothing deleted for step 5 yet.

**Things that look like results but are hand-made inputs (KEEP, move to `config/` later):**
- `analysis/data/family_annotation.csv`: no script writes it ("130-entry benchmark is fixed", RCSB + curated; hand-patched for TBP on 2026-10-15). Not regenerable
- `analysis/analyses/rmsd_analysis/pfams_maybe_final.csv` (input of `pivot_pfam_info.py`; `pivoted_pfams.csv` and `rmsds_with_pfam.csv` are derived and regenerable) and `monomer_pfams_primary.csv`
- `analysis/analyses/dna_relax/stiffness_prior/*` (small tracked tables built from `/project2/rohs_102/share/HexABC_data`)
- `analysis/data/{conditions_axes,trial_matrix,results_inventory}.csv`: no writer script found; hand-built bookkeeping of old conditions. Stale: delete and let the meta runner rebuild an inventory

**External dependencies outside the repo (must survive the wipe):**
- `data/assembly2024/` (247 MB, gitignored; base DeepPBS training npz), `structures/` (1.8 GB), `af3/output/` (kept: scores tracked, models ignored)
- `/project2/rohs_102/shewchuk/DeepPBS/run/folds/valid0.txt` (target of symlinks `stage5_build_aug/folds_aug/valid0_{tbp,egr1}.txt`) and `/project2/.../DeepPBS/run/models` (imported by `analysis/analyses/importance/interpret_tfconf*.py` instead of the vendored `stage6_train/models`). Fix in step 6
- `/project2/rohs_102/shewchuk/DeepPBS_outputs` and `DeepPBS_data` (defaults in `stage5_build_aug/build_*training_configs.py`, `eval_benchmark.sh` docs), `/project2/rohs_102/share/{alphafold3,HexABC_data}`, `/scratch1/shewchuk/{.cache/huggingface,.bioemu_embeds_cache,deeppbs_min_tmp}`, conda envs under `/project2/rohs_102/shewchuk/conda` and `/home1/shewchuk/.conda`
- Do not delete any of these. Whether the pipeline still works without the DeepPBS dirs is untested

**Hardcoding scale (step 6):** 2,864 references to `/project2/rohs_102/shewchuk/TF-conformation` across 85 scripts, plus `/home/raktim` in `stage7_eval/make_dataset.py`, `make_benchmark_set.py`, `predict.py`. `lib/common.sh` is self-locating (`TFCONF_DIR`) but still hardcodes `PROJECT_ROOT`

**`output/` refinement:** keep `stage1_bioemu/` and the raw BioEmu2 samples in `bioemu2/<pdb>_complex/` (`samples.xtc`, `topology.*`, `states/`); the BioEmu2 track is exploratory and a 698-chain sweep was in flight on 2026-10-22 (no jobs running now). Derived files there (`gate_raw_summary.tsv`, `ets1_comparison*.csv`, `physicality.json`) are regenerable. Delete `stage2_docked`, `stage3_min*` (incl. `_be2`), `stage4_npz*`, `stage5_aug*`, `stage6_train`, `stage7_eval` (except `tbp_label_audit/`), `interpret_results*`, `viz`, `images`. Keep the empty top-level `output/` skeleton

**Done 2026-12-02 after preflight:**
- Deleted stale bookkeeping CSVs (`conditions_axes`, `trial_matrix`, `results_inventory`, in `analysis/` and `analysis/data/`) and the regenerable `output/bioemu2/{gate_raw_summary.tsv,ets1_comparison*.csv}` (local and cluster). The rest of step 5 not yet run
- Removed `/home/raktim` dependency: `stage7_eval/make_dataset.py` and `make_benchmark_set.py` now read the vendored `stage4_preprocess/*.npy`, `data/assembly2024` and `data/folds` (env overrides `JASPAR_DATASET_NPY`, `ORIG_ASSEMBLY_DIR`, `ORIG_FOLDS_DIR`); fixed a missing-slash bug on the assembly path in `make_benchmark_set.py`; deleted a dead commented block in `predict.py`. Their fold-writing code is still disabled in `'''` blocks and both use unseeded `random.shuffle`, so they do not reproduce the frozen `data/folds` (smoke run gave 155 benchmark entries vs 130 in `id.txt`). Leave the folds frozen
- Rule: never modify anything outside the repo or `/project2/rohs_102/shewchuk/`; shared dirs (`/project2/rohs_102/share/...`) are read-only for us

**Step 5 local deletion, 2026-12-02 (what was removed / kept):**
- Removed: `output/{stage2_docked,stage3_min*,stage4_npz*,stage5_aug*,stage6_train,interpret_results*,viz,images}`; `output/stage7_eval/*` except `tbp_label_audit/`; `slurm_output/*` and `af3/slurm_output`; all `__pycache__`; in `analysis/` every non-code file (11,500+ csv/json/png/pdb/xtc/npz/inp/log/html) except the keep list below; in `docs/` all png/pptx/jpg (poster panels, deck, figure decks)
- Kept in `analysis/` (hand-made inputs): `data/family_annotation.csv`, `analyses/nmr_rmsd/pairs.csv`, `analyses/rmsd_analysis/{pfams_maybe_final,monomer_pfams_primary}.csv`, `analyses/dna_relax/data/family_map.json`, `analyses/dna_relax/stiffness_prior/stiffness_table.json`. Plus all scripts, shell/sbatch and `.md` docs (stale findings docs are not annotated yet)
- Kept in `output/`: `stage1_bioemu/`, `bioemu2/` (raw samples), `stage7_eval/tbp_label_audit/`
- Recover anything via tag `pre-reset-2026-12` or `backups/TF-conformation.backup.20261202/`

## Keep (non-regenerable inputs, code, evidence)
- Code/config: scripts, `config/`, `lib/`, `palette.py`, `tools/`, `wrappers/`, `hpc_stage/`, stage dirs' code, all `README.md`
- `af3/output/` (expensive, terms-of-use, unaffected)
- `structures/`, `data/folds/`, PWM/JASPAR inputs
- `output/stage1_bioemu`, `output/bioemu2` (expensive GPU step, unaffected; keep in place)
- Human-written reports in `docs/`, TBP audit evidence (above)

## Delete and regenerate
- `output/stage2_docked`, `stage3_min*`, `stage4_npz*`, `stage5_aug*`, `stage6_train`, `stage7_eval` (except `tbp_label_audit/`), `interpret_results*`, `viz`, `images`
- `analysis/` results, figures, data CSVs, `analysis/analyses/*` outputs (keep scripts)
- `docs/poster/`, `docs/deck/*.pptx` and other `.pptx` (rebuild later), `slurm_output/`, `__pycache__/`

## Open questions
- Are `dux4` entries in `data/folds/` benchmark data or pilot-specific?
- Are stages 2-3 seeded (reproducible)?
- Cluster `output/` may differ from the laptop's beyond the `_be2` dirs; compare after the snapshot finishes

## Log
- 2026-12-02: plan written.
- 2026-12-02: step 2 done (dates in table). Cluster snapshot checksum-verified; step 1 done.
- 2026-12-02: step 4 done locally and on the cluster (inventory doc has details, archive on cluster); script cleanup folded into step 6.
- 2026-12-02: step 3 done (see table). Laptop backup verified. Cluster found 1 commit ahead and 40 behind; merged, pushed, laptop fast-forwarded. Cluster snapshot to laptop started.
- Cluster repo path: `/project2/rohs_102/shewchuk/TF-conformation` (`ssh endeavour` works non-interactively; no jobs were running at 2026-12-02). Do not delete on the cluster without explicit user go-ahead.
