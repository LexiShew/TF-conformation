#!/bin/bash
#SBATCH --job-name=pyc_probe
#SBATCH --partition=rohs
#SBATCH --account=rohs_102
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:25:00
set -eo pipefail
B=/project2/rohs_102/shewchuk/TF-conformation
PYC=/project2/rohs_102/shewchuk/conda/envs/pycurves
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
source /apps/conda/miniforge3/24.11.3/etc/profile.d/conda.sh
conda activate "$PYC"
mkdir -p out && cd out

echo "### 1. AF3 cif -> DNA-only pdb (gemmi)"
python - << 'PY'
import gemmi, os
B="/project2/rohs_102/shewchuk/TF-conformation"
cif=f"{B}/af3/output/egr1_1aay/seed-1_sample-0/egr1_1aay_seed-1_sample-0_model.cif"
st=gemmi.read_structure(cif); st.setup_entities()
print("  chains:", [(ch.name, len(ch), gemmi.PolymerType(ch.get_polymer().check_polymer_type()).name) for ch in st[0]])
# keep DNA chains only
m=st[0]
drop=[ch.name for ch in m if gemmi.PolymerType(ch.get_polymer().check_polymer_type()).name not in ("Dna","DnaRnaHybrid")]
for n in drop: m.remove_chain(n)
st.setup_entities()
st.write_pdb("af3_egr1_s1s0_dna.pdb")
print("  wrote af3_egr1_s1s0_dna.pdb  chains now:", [ch.name for ch in st[0]])
PY

echo "### 2. time pycurves on one structure per source"
time_one () {  # $1 label  $2 input pdb
  [ -f "$2" ] || { echo "  MISSING $1 -> $2"; return; }
  s=$(date +%s)
  pycurves "$2" --format json --output-file "probe_$1_legacy.json" --axis-convention legacy >/dev/null 2>&1 \
    && echo "  $1 legacy OK $(( $(date +%s)-s ))s" || echo "  $1 legacy FAIL $(( $(date +%s)-s ))s"
  s=$(date +%s)
  pycurves "$2" --format json --output-file "probe_$1_cp.json" --axis-convention curvesplus >/dev/null 2>&1 \
    && echo "  $1 curvesplus OK $(( $(date +%s)-s ))s" || echo "  $1 curvesplus FAIL $(( $(date +%s)-s ))s"
}
time_one crystal  "$B/structures/source_chains/1aay_chains/1aay_dna.pdb"
time_one frozen   "$(ls $B/output/stage3_min/egr1/1aay_state_*.pdb | head -1)"
time_one relaxed  "$(ls $B/output/stage3_min_dnarelax/egr1/1aay_state_*.pdb | head -1)"
time_one bioemu2  "$(ls $B/output/bioemu2/1aay_complex/states_1copy/*.pdb | head -1)"
time_one af3      "af3_egr1_s1s0_dna.pdb"
time_one csl_be2  "$(ls $B/output/bioemu2/3brg_complex/states_1copy/*.pdb | head -1)"

echo "### 3. do the outputs carry per-bp features?"
python - << 'PY'
import json,glob
for f in sorted(glob.glob("probe_*_legacy.json"))[:2]+sorted(glob.glob("probe_*_cp.json"))[:2]:
    try: js=json.load(open(f))
    except Exception as e: print(" ",f,"unreadable",e); continue
    dfs=js.get("dataframes",{})
    g=dfs.get("groove",{}).get("data",{})
    print(f"  {f}: dataframes={list(dfs)[:6]} groove_levels={len(g)}")
PY
echo "### done"
