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
| 1 | **Back up** whole `TF-conformation/` outside the repo (e.g. `rsync -a TF-conformation/ ~/backups/TF-conformation_2026-12-02/`), verify (`rsync -anc` or `diff -rq`), check disk space first (~5 GB results), make a second copy off this disk | todo |
| 2 | **Date the TBP error**: `git log --follow config/pilots/tbp.sh` (when MA0343 label was introduced) | todo |
| 3 | **GitHub**: resolve/merge `refactor/analysis-layout`, check `.gitignore`, push scripts + config, tag snapshot (e.g. `pre-reset-2026-12`). No weights now (all contaminated or to be retrained); upload final weights after clean rerun via Git LFS / Releases / Zenodo | todo |
| 4 | **Remove DUX4**: delete pilot scripts/config/results. First classify every `dux4` hit: `data/folds/*.txt`, `stage5_build_aug/folds*`, `config/pilots.tsv`, `config/bioemu_pdb_classification.tsv`, `config/deeppbs_pdb_pwms.csv`, `palette.py`, `analysis/common/fig_common.py`, `analysis/analyses/dna_relax/scripts/make_mgw_panels.py`, `analysis/analyses/mechanism/make_samefamily.py`. Benchmark entries in fold files are inputs: leave unless user confirms | todo |
| 5 | **Delete regenerable results** (list below). Before deleting, grep slurm scripts / `hpc_stage/` for paths into deleted dirs | todo |
| 6 | **Review and refactor scripts** (on the clean tree; missing-path failures reveal hardcoding): check math, remove hardcoded paths, standardize output names (`YYYY-MM-DD_<analysis>_<pilot>.ext`), write provenance sidecar (git hash, date, inputs). Start with `analysis/common/` | todo |
| 7 | **Meta runner**: `run_all_analyses` driven by `config/pilots.tsv` so new pilots need only a registry entry | todo |
| 8 | **Rerun full pipeline** stages (TBP with corrected label) then all analyses; check stage 2-3 seeding so old vs new numbers aren't mixed | todo |
| 9 | **Validation script**: flag outputs older than their inputs/scripts, any `MA0343` on TBP files, any `dux4`; run before every poster/deck build | todo |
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
- Where should the second backup copy live?

## Log
- 2026-12-02: plan written; no steps started.
