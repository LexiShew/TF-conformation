#!/bin/bash
# pyCurves over egr1 (1AAY) and csl (3BRG) for crystal / frozen / relaxed / af3 / bioemu2.
set -eo pipefail
B=/project2/rohs_102/shewchuk/TF-conformation
PYC=/project2/rohs_102/shewchuk/conda/envs/pycurves
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
source /apps/conda/miniforge3/24.11.3/etc/profile.d/conda.sh
conda activate "$PYC"
mkdir -p out/json out/af3_dna && cd out

echo "### 1. AF3 cif -> DNA-only PDB"
python - << 'PY'
import gemmi, glob, os
B="/project2/rohs_102/shewchuk/TF-conformation"
for tf,pid in [("egr1","1aay"),("csl","3brg")]:
    cifs=sorted(glob.glob(f"{B}/af3/output/{tf}_{pid}/seed-*_sample-*/*_model.cif"))
    for cif in cifs:
        tag=os.path.basename(os.path.dirname(cif))          # seed-1_sample-0
        st=gemmi.read_structure(cif); st.setup_entities()
        m=st[0]
        drop=[ch.name for ch in m
              if gemmi.PolymerType(ch.get_polymer().check_polymer_type()).name
              not in ("Dna","DnaRnaHybrid")]
        for n in drop: m.remove_chain(n)
        st.setup_entities()
        out=f"af3_dna/{tf}_{tag}_dna.pdb"
        st.write_pdb(out)
    print(f"  {tf}: {len(cifs)} AF3 models converted")
PY

echo "### 2. worklist"
WL=worklist.tsv; : > "$WL"
emit () { printf "%s\t%s\t%s\t%s\n" "$1" "$2" "$3" "$4" >> "$WL"; }
for pair in "egr1 1aay" "csl 3brg"; do
  set -- $pair; tf=$1; pid=$2
  cx="$B/structures/source_chains/${pid}_chains/${pid}_dna.pdb"
  [ -f "$cx" ] && emit "$tf" crystal crystal "$cx"
  for f in "$B/output/stage3_min/$tf/${pid}_state_"*.pdb; do [ -f "$f" ] || continue
    emit "$tf" frozen "$(basename "$f" .pdb | sed -E 's/.*_state_//')" "$f"; done
  for f in "$B/output/stage3_min_dnarelax/$tf/${pid}_state_"*.pdb; do [ -f "$f" ] || continue
    emit "$tf" relaxed "$(basename "$f" .pdb | sed -E 's/.*_state_//')" "$f"; done
  for f in af3_dna/${tf}_seed-*_dna.pdb; do [ -f "$f" ] || continue
    emit "$tf" af3 "$(basename "$f" _dna.pdb | sed "s/^${tf}_//")" "$PWD/$f"; done
  for f in "$B/output/bioemu2/${pid}_complex/states_1copy/"*.pdb; do [ -f "$f" ] || continue
    emit "$tf" bioemu2 "$(basename "$f" .pdb | sed -E 's/.*_state_//')" "$f"; done
done
echo "  rows: $(wc -l < "$WL")"; cut -f1,2 "$WL" | sort | uniq -c

echo "### 3. pycurves (legacy + curvesplus)"
n=0; ok=0; fail=0
while IFS=$'\t' read -r tf cond state inpdb; do
  n=$((n+1))
  for conv in legacy curvesplus; do
    o="json/${tf}_${cond}_${state}_${conv}.json"
    [ -f "$o" ] && continue
    if pycurves "$inpdb" --format json --output-file "$o" --axis-convention "$conv" >/dev/null 2>&1; then
      ok=$((ok+1)); else fail=$((fail+1)); echo "  FAIL ${tf}/${cond}/${state}/${conv}"; fi
  done
  [ $((n % 50)) -eq 0 ] && echo "  ...$n/$(wc -l < "$WL") structures ($ok ok, $fail fail)"
done < "$WL"
echo "  done: $n structures, $ok json ok, $fail fail"

echo "### 4. aggregate per-position"
python - << 'PY'
import json,glob,csv,os,statistics as st
from collections import defaultdict
def minorwidth(js):
    out={}
    try: g=js["dataframes"]["groove"]["data"]
    except (KeyError,TypeError): return out
    for lvl,e in g.items():
        try:
            s0=e["sub_levels"].get("0") or e["sub_levels"].get(0)
            if s0 and s0.get("minor_width") is not None: out[int(lvl)]=float(s0["minor_width"])
        except (KeyError,TypeError,ValueError): pass
    return out
def cpparams(js):
    out={}
    try: rows=js["dataframes"]["curvesplus_base_pair_axis"]
    except (KeyError,TypeError): return out
    for i,r in enumerate(rows,start=1):
        d={}
        for k in ("inclin","tip","xdisp","ydisp"):
            v=r.get(k)
            if v is not None:
                try: d[k]=float(v)
                except (ValueError,TypeError): pass
        if d: out[i]=d
    return out
values=defaultdict(list); nbp=defaultdict(set)
for lp in sorted(glob.glob("json/*_legacy.json")):
    base=os.path.basename(lp)[:-len("_legacy.json")]
    tf,cond,state=base.split("_",2)
    try: js=json.load(open(lp))
    except Exception: continue
    mw=minorwidth(js)
    for lvl,v in mw.items(): values[(tf,cond,"minor_width",lvl)].append(v)
    if mw: nbp[(tf,cond)].add(max(mw))
for cp in sorted(glob.glob("json/*_curvesplus.json")):
    base=os.path.basename(cp)[:-len("_curvesplus.json")]
    tf,cond,state=base.split("_",2)
    try: js=json.load(open(cp))
    except Exception: continue
    pr=cpparams(js)
    for bp,d in pr.items():
        for k,v in d.items(): values[(tf,cond,k,bp)].append(v)
rows=[]
for (tf,cond,feat,pos),vals in values.items():
    sv=sorted(vals); n=len(sv)
    rows.append((tf,cond,feat,pos,n,round(st.median(sv),4),
                 round(sv[int(0.25*(n-1))],4), round(sv[int(0.75*(n-1))],4)))
rows.sort(key=lambda r:(r[0],r[2],r[1],r[3]))
with open("pycurves_perposition_3source.csv","w",newline="") as fh:
    w=csv.writer(fh); w.writerow(["tf","cond","feature","position","n_states","median","q25","q75"]); w.writerows(rows)
print("  wrote pycurves_perposition_3source.csv:",len(rows),"rows")
# register check: how many positions does each tf/cond cover?
cov=defaultdict(set)
for (tf,cond,feat,pos) in values:
    if feat=="minor_width": cov[(tf,cond)].add(pos)
print("  minor_width position coverage per tf/cond (register check):")
for k in sorted(cov): print(f"    {k[0]:<6} {k[1]:<9} n_positions={len(cov[k]):<3} range={min(cov[k])}-{max(cov[k])}")
PY
echo "### done"
