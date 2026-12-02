# DUX4 / IRF removal inventory (2026-12-02)

Step 4 of `docs/CLEAN_START_PLAN.md`. Both pilots were already retired 2026-10-15
(`docs/retired_pilots.md`): DUX4 is a homodimer and never produced a result; IRF's 1if1 duplex
resolves as two helices in 3DNA (91-94% silent attrition) and its test subset is one PDB (7jm4).
`config/pilots/dux4.sh` and `irf.sh` are already gone, and `config/pilots.tsv` has no pilot row for either.

**Status 2026-12-02:** section A deleted locally (git rm of tracked files, plus local untracked output dirs, pycurves_batch inputs, `irf_pass`, `combined_assembly_irf`, prepost_min renders). Cluster-side deletion still pending explicit go-ahead. Engrailed subset: DUX4 entries (and the MA0468 DUX4-motif entry) dropped from `id_engrailed_ab.txt` (now 6 entries); `config/pilots.tsv` note updated. Backup copies still hold everything. Classification:

## A. Pilot results and files -> delete (after backup verified)
Local (tracked):
- `analysis/analyses/dna_relax/data/dux4_dna_{perbp,perres,perstate}.csv`, `dux4_dna_register.json`
- `analysis/analyses/dna_relax/figures/dux4_dna_shape.png`
- `analysis/figures/pymol/dux4_{af3,bioemu}.png`
- `docs/poster/_superseded/dux4_dna_shape.png`
- `analysis/analyses/mechanism/figures/samefam_pwm/samefam_irf_{1,2,3}_7jm4.png`
- `analysis/analyses/rmsd_analysis/plots/indiv_rmsd_plots/5z6z.png`
- `stage7_eval/ab_idfiles/id_irf_ab.txt` (the IRF-only test subset, 4 chains of 7jm4)
- `stage5_build_aug/folds_aug/valid0_dux4.txt` is listed by an earlier grep but not present; nothing to do

Local and cluster (untracked, mostly wiped by step 5 anyway):
- `output/stage2_docked/{dux4,irf}`, `output/stage3_min/{dux4,dux4_pass,irf,irf_pass}`, `output/stage3_min_dnarelax/{dux4,irf}`, `output/stage4_npz/{dux4,irf}`, `output/stage4_npz_dnarelax/{dux4,irf}`
- `output/stage1_bioemu/{1if1_chainA,1if1_chainB,5z6z_chainA}_conformations` (survive step 5 unless removed here)
- Cluster only: `af3/output/{dux4_5z6z,irf_1if1}`

Generated cross-pilot tables contain dux4/irf rows (`perseed_perentry.csv`, `perentry_accuracy.csv`,
`crosspilot_*.csv`, `rmsds_with_pfam.csv`, `bend_*` CSVs, `family_annotation.csv`): all regenerated
in the rerun, so no hand edit.

## B. Benchmark inputs -> KEEP (editing changes training/test sets and invalidates models)
- `data/folds/{train*,valid*,id}.txt`, `stage5_build_aug/folds/*`, `stage5_build_aug/folds_aug/*`: DUX4 (5z6z, 5zfz, 6u81, 6a8r, 5z2t, 6dfy) and IRF (1if1) entries are ordinary DeepPBS benchmark entries
- `config/deeppbs_pdb_pwms.csv`, `config/bioemu_pdb_classification.tsv`, `bioemu2/worklist/*.tsv`
- `stage4_preprocess/jaspar_h11mo_cluster_wise_dna_containing_dataset.npy`, `lib/deeppbs/_data/*`
- `stage7_eval/ab_idfiles/id_engrailed_ab.txt`: Homeodomain family-transfer subset (DUX4|MEIS2|CDX2); decide separately, since DUX4 is a homodimer (open question below)
- `config/pilots.tsv` engrailed note mentioning `DUX4|MEIS2|CDX2`

## C. Code and docs -> already mostly handled, review in step 6
- `analysis/common/fig_common.py` has `RETIRED = {"dux4","irf"}`; `palette.py` comments; `scripts/pipeline/validate_pilot.py` maps Pfam PF02257 to "irf"; comments in `stage2_redock.py`, `build_training_configs.py`; pilot-name references in `make_mgw_panels.py`, `make_samefamily.py`, `make_bend_decomposition.py`, `poster/collect_figures.py`, `pycurves_array.sh`, `recover_failed_states.sh`, `apply_2026-10-15_fixes.sh`, `stage3_recover_array.sh`. Drop pilot-specific branches when generalizing; keep generic Pfam-family handling
- Docs mention both pilots historically; `docs/retired_pilots.md` is the record. Leave them

## Decisions
- 2026-12-02: DUX4 entries dropped from the engrailed family-transfer subset (homodimer).
