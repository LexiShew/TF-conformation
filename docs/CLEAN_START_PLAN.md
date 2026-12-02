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
| 5 | **Delete regenerable results** (list below). Before deleting, grep slurm scripts / `hpc_stage/` for paths into deleted dirs | todo |
| 6 | **Review and refactor scripts** (on the clean tree; missing-path failures reveal hardcoding): check math, remove hardcoded paths, standardize output names (`YYYY-MM-DD_<analysis>_<pilot>.ext`), write provenance sidecar (git hash, date, inputs). Start with `analysis/common/` | todo |
| 7 | **Meta runner**: `run_all_analyses` driven by `config/pilots.tsv` so new pilots need only a registry entry | todo |
| 8 | **Rerun full pipeline** stages (TBP with corrected label) then all analyses; check stage 2-3 seeding so old vs new numbers aren't mixed | todo |
| 9 | **Validation script**: flag outputs older than their inputs/scripts, any `MA0343` on TBP files, any `dux4`/`irf`; **check every pilot's `PWM_LABEL` against the TF of its crystal structure** (the TBP error was an unnoticed copy-paste; configs only show labels didn't change, not that they're right); run before every poster/deck build | todo |
| 10 | **Annotate docs** with contaminated TBP claims (6 files listed in `tbp_label_error_downstream.md`); rebuild poster/decks from new results; upload final weights | todo |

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
