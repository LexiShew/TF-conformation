#!/usr/bin/env python3
"""Render the BioEmu2-sampled ensemble per pilot, in the house style (PyMOL, headless).

Companion to render_ensembles.py, which draws the AF3 (lavender) and BioEmu 1
(teal) arms. Same scene construction, same camera, same crystal reference, so
the three images tile as a matched triptych:

  crystal protein : opaque dark-grey cartoon (the reference bound pose)
  crystal DNA     : white surface, transparency 0.55 (binding context)
  BioEmu2 (N)     : soft-rose cartoon, semi-transparent

Colour #C98BB8 matches the BioEmu2 arm of the D1b diversity figure.

INPUT MUST BE THE ONE-COPY TREE (bioemu2/extract_one_copy.py). Raw BioEmu2 states
hold the whole deposited assembly - two protein copies and two duplexes for 1K79 -
and the chain ids differ frame to frame, so the protein is selected as
`polymer.protein` rather than `chain A` (which render_ensembles.py can assume for
the docked pipeline frames but is wrong here).

Usage:  pymol -cq render_ensembles_bioemu2.py -- <pilot|all> [out_dir] [repo_root]
Run in the `pymol` conda env; ray-tracing needs a compute node, not the login node.
"""
import os, sys, glob
from pymol import cmd

C_CRYST = "0x404040"
C_BE2   = "0xC98BB8"   # soft rose - matches D1b
N_FRAMES = 10          # same count the other two arms draw

PILOTS = {"ets1":"1k79","tbp":"1tgh","egr1":"1aay","engrailed":"3hdd","foxa":"1vtn",
          "lef1":"2lef","csl":"3brg","err":"1lo1","nfat":"1a66","runx":"1hjc",
          "hsf":"5d5u","ndt80":"2euv"}
ORDER = ["ets1","tbp","egr1","engrailed","foxa","lef1","csl","err","nfat","runx","ndt80"]


def build_stack(name, paths, ref_sel, max_frames=None):
    if max_frames and len(paths) > max_frames:
        step = len(paths) / float(max_frames)
        paths = [paths[int(i * step)] for i in range(max_frames)]
    st = 0
    for p in paths:
        cmd.load(p, "tmp")
        try:
            cmd.align("tmp and polymer.protein and name CA", ref_sel)
        except Exception:
            cmd.delete("tmp"); continue
        st += 1
        cmd.create(name, "tmp and polymer.protein", 1, st)
        cmd.delete("tmp")
    return st


def render_pilot(pilot, outdir, base):
    pdb = PILOTS[pilot]
    b2 = sorted(glob.glob(f"{base}/output/bioemu2/{pdb}_complex/states_1copy/*.pdb"))
    if not b2:
        print(f"{pilot}: SKIP - no states_1copy/ under output/bioemu2/{pdb}_complex")
        return
    cmd.reinitialize(); cmd.bg_color("white")

    cryst_prot = sorted(glob.glob(f"{base}/structures/source_chains/{pdb}_chains/{pdb}_chain*_protein.pdb"))[0]
    cmd.load(cryst_prot, "cryst")
    ref_sel = "cryst and name CA"

    dna = f"{base}/structures/source_chains/{pdb}_chains/{pdb}_dna.pdb"
    has_dna = os.path.isfile(dna)
    if has_dna:
        cmd.load(dna, "dna_all")
        contact = sorted({a.chain for a in cmd.get_model("dna_all within 5 of cryst").atom})
        cmd.create("dna", f"dna_all and ({' or '.join(f'chain {c}' for c in contact)})"
                          if contact else "dna_all")
        cmd.delete("dna_all")

    n = build_stack("be2", b2, ref_sel, max_frames=N_FRAMES)

    cmd.set("cartoon_sampling", 6); cmd.set("cartoon_fancy_helices", 0)
    cmd.set("cartoon_flat_sheets", 1); cmd.set("all_states", 1)
    cmd.set("transparency_mode", 1); cmd.set("ray_opaque_background", 0)
    cmd.set("antialias", 2); cmd.set("ray_shadows", 0); cmd.set("ray_trace_mode", 0)
    cmd.color(C_CRYST, "cryst"); cmd.color(C_BE2, "be2")
    if has_dna:
        cmd.color("white", "dna"); cmd.set("surface_quality", 1)

    # identical interface-facing camera to render_ensembles.py
    import numpy as np
    view_sel = "cryst or dna" if has_dna else "cryst"
    cmd.orient(view_sel)
    if has_dna:
        pc = np.asarray(cmd.get_coords("cryst")).mean(0)
        dxyz = np.asarray(cmd.get_coords("dna")); dc = dxyz.mean(0)
        v = pc - dc; nv = np.linalg.norm(v)
        if nv > 1e-6:
            v = v / nv
            axis = np.linalg.svd(dxyz - dc, full_matrices=False)[2][0]
            axis = axis / np.linalg.norm(axis)
            cam_z = np.cross(v, axis)
            cam_z = np.array([0., 0., 1.]) if np.linalg.norm(cam_z) < 1e-3 else cam_z / np.linalg.norm(cam_z)
            up = axis - np.dot(axis, cam_z) * cam_z; up = up / np.linalg.norm(up)
            right = np.cross(up, cam_z); right = right / np.linalg.norm(right)
            view = list(cmd.get_view())
            view[0:9] = [*right, *up, *cam_z]
            cmd.set_view(view)
    cmd.zoom(view_sel, buffer=8)

    os.makedirs(outdir, exist_ok=True)
    cmd.hide("everything")
    cmd.show("cartoon", "cryst or be2")
    cmd.set("cartoon_transparency", 0.0, "cryst")
    cmd.set("cartoon_tube_radius", 0.3, "cryst")
    cmd.set("cartoon_transparency", 0.55, "be2")
    if has_dna:
        cmd.show("surface", "dna"); cmd.color("white", "dna")
        cmd.set("transparency", 0.55, "dna")
    out = os.path.join(outdir, f"{pilot}_bioemu2.png")
    cmd.png(out, width=1200, height=1200, dpi=200, ray=1)
    print(f"{pilot}_bioemu2: states={n} DNA={has_dna} -> {out}")
    sys.stdout.flush()


def main():
    args = [a for a in sys.argv[1:] if a != "--" and not a.endswith(".py")]
    target = args[0] if args else "all"
    outdir = args[1] if len(args) > 1 else "."
    base   = args[2] if len(args) > 2 else "/project2/rohs_102/shewchuk/TF-conformation"
    for p in (ORDER if target == "all" else target.split(",")):
        render_pilot(p, outdir, base)


main()
