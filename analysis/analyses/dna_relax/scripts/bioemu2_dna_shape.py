#!/usr/bin/env python3
"""
bioemu2_dna_shape.py — DNA shape of BioEmu2-sampled complexes vs the BioEmu1 pipeline.

The question stages 1-3 cannot ask: the pipeline Kabsch-docks every frame onto the
CRYSTAL duplex, so its DNA is the crystal's by construction and Stage 3 only lets it
relax. BioEmu2 samples the duplex itself, so its DNA geometry is a prediction.

WHAT IS AND IS NOT COMPARABLE
-----------------------------
BioEmu2 frames live in their own arbitrary coordinate frame and are never superposed
onto the crystal. Any measure that needs a shared frame is therefore meaningless for
them -- that is the same mistake that produced the retracted `fnat median 0.000`
(see bioemu2/extract_one_copy.py). So this script computes ONLY frame-independent,
internal-geometry descriptors:

  global bend angle   principal-axis split of the bp-centre helix, two halves
  max adjacent P-P    fraying proxy (~6-7 A canonical, >~9 A = unwinding)
  per-bp C1'-C1'      base-pair width (groove/pairing proxy)

It does NOT compute DNA-backbone RMSD vs the docked reference or per-residue P
displacement, both of which batch_dna_shape_v2.py reports for the pipeline arms --
those require the common frame BioEmu2 frames do not have.

INPUT: BioEmu2 frames must be the ONE-COPY tree (bioemu2/extract_one_copy.py).
The raw states hold the whole deposited assembly (2 protein copies, 2 duplexes for
1K79) and the register detection would pair strands across copies.

Usage:
  python bioemu2_dna_shape.py --tf ets1 --pdb 1k79
Writes <dna_relax>/data/bioemu2_<tf>_dna_shape_{perstate,perbp}.csv
"""
import os, sys, glob, csv, json, argparse
from pathlib import Path
import numpy as np
import importlib.util

HERE = Path(__file__).resolve().parent
RELAX = HERE.parent
ROOT = HERE.parents[3]

_spec = importlib.util.spec_from_file_location("bds", HERE / "batch_dna_shape_v2.py")
bds = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(bds)


def descriptors(paths, label):
    """Frame-independent DNA descriptors for every state in `paths`.

    The register is detected PER FRAME, not once from the first frame. BioEmu2's
    one-copy frames do not all keep the same chain ids -- extract_one_copy.py picks
    whichever deposited copy is intact, so a 1K79 run yields 52 frames on chains
    (F,C,D) and 48 on (E,A,B). Detecting the register once silently returned NaN for
    the 48 that did not match, which is how the first version of this script reported
    a NaN median bend. Per-frame detection costs little and removes the failure mode.
    """
    rows, perbp, n_skip = [], {}, 0
    for f in paths:
        st = bds.load(f)
        reg = bds.detect_register(st)
        if len(reg) < 4:
            n_skip += 1
            continue
        bend = bds.bend_angle(st, reg)
        if not np.isfinite(bend):
            n_skip += 1
            continue
        name = os.path.basename(f)
        sid = name.split("_state_")[1].split(".")[0] if "_state_" in name else name
        rows.append(dict(set=label, state=sid, n_bp=len(reg),
                         bend=round(float(bend), 3),
                         maxppgap=round(float(bds.maxppgap(st)), 3)))
        for bp in reg:
            r = bds.bp_center(st, bp)
            if r:
                perbp.setdefault(bp[0][1], []).append(r[1])
    return rows, perbp, n_skip


PILOTS = {"ets1":"1k79","egr1":"1aay","engrailed":"3hdd","foxa":"1vtn","lef1":"2lef",
          "tbp":"1tgh","csl":"3brg","err":"1lo1","nfat":"1a66","runx":"1hjc",
          "hsf":"5d5u","ndt80":"2euv"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tf", default="all", help="pilot name, or 'all'")
    ap.add_argument("--out-prefix", default=None)
    a = ap.parse_args()

    tfs = sorted(PILOTS) if a.tf == "all" else [a.tf]
    allrows, allbp = [], {}
    for tf in tfs:
        pdb = PILOTS[tf]
        b2dir = ROOT / "output" / "bioemu2" / f"{pdb}_complex" / "states_1copy"
        if not b2dir.is_dir():
            print(f"{tf:10s} SKIP - no {b2dir.name}/ (run bioemu2/extract_one_copy.py --tf-name {tf};"
                  f" scoring the raw states pairs strands across deposited copies)")
            continue
        print(f"{tf} ({pdb})")
        srcs = {
            "BioEmu2 complex":  sorted(glob.glob(str(b2dir / "*.pdb"))),
            "pipeline frozen":  sorted(glob.glob(str(ROOT/"output"/"stage3_min"/tf/"*_state_*.pdb"))),
            "pipeline relaxed": sorted(glob.glob(str(ROOT/"output"/"stage3_min_dnarelax"/tf/"*_state_*.pdb"))),
            "crystal":          sorted(glob.glob(str(ROOT/"output"/"stage2_docked"/tf/"*_state_*.pdb")))[:1],
        }
        for label, paths in srcs.items():
            if not paths:
                continue
            rows, perbp, n_skip = descriptors(paths, label)
            for r in rows:
                r["tf"] = tf
            allrows += rows
            for br, vals in perbp.items():
                allbp[(tf, label, br)] = vals
            if rows:
                b = [r["bend"] for r in rows]; g = [r["maxppgap"] for r in rows]
                print(f"  {label:18s} n={len(rows):4d} skip={n_skip:3d}  bend med={np.median(b):6.2f} "
                      f"IQR={np.percentile(b,75)-np.percentile(b,25):5.2f}  maxP-P med={np.median(g):5.2f} "
                      f"max={np.max(g):5.2f}  >9A={sum(1 for x in g if x>9)}")

    if not allrows:
        sys.exit("ERROR: nothing computed")
    pref = a.out_prefix or str(RELAX / "data" / "bioemu2_dna_shape")
    cols = ["tf", "set", "state", "n_bp", "bend", "maxppgap"]
    with open(pref + "_perstate.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        w.writerows([{k: r[k] for k in cols} for r in allrows])
    with open(pref + "_perbp.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["tf", "set", "bp_resseq", "mean_c1c1", "sd_c1c1", "n"])
        for (tf, label, br), vals in sorted(allbp.items()):
            w.writerow([tf, label, br, round(float(np.mean(vals)), 4),
                        round(float(np.std(vals)), 4), len(vals)])
    print(f"\nwrote {pref}_perstate.csv ({len(allrows)} rows) and {pref}_perbp.csv")


if __name__ == "__main__":
    main()
