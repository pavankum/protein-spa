"""Still PNG previews with headless PyMOL, for people and for multimodal review.

Styles (prep-review oriented):
  overview      cartoon by chain, ligands as sticks, ions as spheres, lipids as lines
  confidence    cartoon coloured by AlphaFold pLDDT bands, or by B-factor (blue->red)
  finding       grey cartoon, the given atoms (e.g. a triage finding) as magenta sticks, zoomed
  ligand_site   ligands plus residues within 5 A as sticks, zoomed on the ligands
  system_box    solvated system: water as dots, ions as spheres, periodic cell outline

Every style can render several camera views in one call (front, side, top), so a
feature hidden behind the molecule in one projection shows in another. The
parameters are written as JSON next to the PNGs with a manifest, and the
generated PyMOL script is kept so a picture can be reproduced or edited.

Idea credit: MDClaw's render_structure_preview (styles, multi-view, manifest).
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from protein_spa.viz._util import default_output_dir, error, now_iso, sanitize_name, write_json

STYLES = ("overview", "confidence", "finding", "ligand_site", "system_box")
VIEWS = ("front", "side", "top")

# The PyMOL side: a fixed program that reads its parameters from JSON.
_PYMOL_PROGRAM = r'''
import json, sys
from pymol import cmd
P = json.loads(open(sys.argv[-1]).read())
cmd.set("retain_order", 1)          # keep file order so 'index' == file position + 1
cmd.set("pdb_retain_ids", 1)
cmd.load(P["structure"], "m")
cmd.select("hl", "none")            # select by file index before anything renumbers atoms
for start in range(0, len(P["atoms"]), 400):
    chunk = "+".join(str(i + 1) for i in P["atoms"][start:start + 400])
    cmd.select("hl", "hl or (m and index " + chunk + ")")
labels = []
cmd.iterate("hl", "labels.append('%s/%s%s/%s' % (chain, resn, resi, name))", space={"labels": labels})
cmd.remove("not alt ''+A")          # one conformer for the picture
cmd.hide("everything")
cmd.bg_color(P["background"])
for k, v in {"ray_opaque_background": 1, "orthoscopic": 1, "depth_cue": 0, "antialias": 2,
             "cartoon_fancy_helices": 1, "cartoon_side_chain_helper": 1, "stick_radius": 0.18,
             "sphere_scale": 0.4, "ray_shadows": 0}.items():
    cmd.set(k, v)
cmd.select("prot", "polymer.protein")
cmd.select("nuc", "polymer.nucleic")
cmd.select("wat", "solvent")
cmd.select("ions", "inorganic and not solvent")
cmd.select("lip", "resn " + "+".join(P["lipids"]))
cmd.select("lig", "organic and not polymer and not solvent and not lip")
def n(sel): return cmd.count_atoms(sel)
cmd.show("cartoon", "prot or nuc")
cmd.util.cbc("prot")
cmd.color("orange", "nuc")
if n("lig"):
    cmd.show("sticks", "lig"); cmd.util.cbay("lig")
if n("ions"):
    cmd.show("spheres", "ions"); cmd.color("slate", "ions")
if n("lip"):
    cmd.show("lines", "lip"); cmd.color("grey60", "lip")

style = P["style"]
focus = None
if style == "confidence":
    b = [a.b for a in cmd.get_model("name CA and (prot or nuc)").atom]
    if P["confidence"] == "plddt":
        cmd.set_color("plddt_vh", [0.0, 0.325, 0.839]); cmd.set_color("plddt_c", [0.396, 0.796, 0.953])
        cmd.set_color("plddt_l", [1.0, 0.859, 0.075]); cmd.set_color("plddt_vl", [1.0, 0.490, 0.271])
        cmd.color("plddt_vl", "prot or nuc")
        cmd.color("plddt_l", "(prot or nuc) and b > 50")
        cmd.color("plddt_c", "(prot or nuc) and b > 70")
        cmd.color("plddt_vh", "(prot or nuc) and b > 90")
    elif b:
        b.sort()
        lo, hi = b[int(0.05 * (len(b) - 1))], b[int(0.95 * (len(b) - 1))]
        cmd.spectrum("b", "blue_white_red", "prot or nuc", minimum=lo, maximum=max(hi, lo + 1e-3))
elif style == "finding":
    cmd.color("grey80", "prot or nuc")
    if P["atoms"] and n("hl"):
        cmd.show("sticks", "byres hl")
        cmd.color("grey50", "byres hl and elem C")
        cmd.show("spheres", "hl"); cmd.set("sphere_scale", 0.3, "hl")
        cmd.color("magenta", "hl")
        focus = "hl"
elif style == "ligand_site" and n("lig"):
    cmd.select("site", "byres ((prot or nuc) within 5 of lig)")
    cmd.show("sticks", "site and not name N+C+O")
    cmd.color("grey70", "site and elem C")
    focus = "lig"
elif style == "system_box":
    if n("wat"):
        cmd.show("spheres", "wat and elem O"); cmd.color("lightblue", "wat")
        cmd.set("sphere_scale", 0.18, "wat"); cmd.set("sphere_transparency", 0.75, "wat")
    cmd.color("purple", "ions and elem Na"); cmd.color("yellow", "ions and elem Cl")
    sym = cmd.get_symmetry("m")
    if sym and min(sym[:3]) > 2.0 and max(abs(x - 90.0) for x in sym[3:6]) < 0.5:
        a, bb, c = sym[:3]
        ext = cmd.get_extent("m")
        cx, cy, cz = [(ext[0][k] + ext[1][k]) / 2 for k in range(3)]
        xs, ys, zs = (cx - a / 2, cx + a / 2), (cy - bb / 2, cy + bb / 2), (cz - c / 2, cz + c / 2)
        corners = [(x, y, z) for x in xs for y in ys for z in zs]
        obj = []
        for i, j in [(0,1),(0,2),(0,4),(1,3),(1,5),(2,3),(2,6),(3,7),(4,5),(4,6),(5,7),(6,7)]:
            obj += [2.0, 1.0, 6.0, 0.1, 0.55, 0.1, 4.0, *corners[i], 4.0, *corners[j], 3.0]
        cmd.load_cgo(obj, "cell")
        P["_cell"] = "orthorhombic %.1f x %.1f x %.1f A" % (a, bb, c)
    else:
        P["_cell"] = "not drawn (none or non-orthorhombic)"
if P["atoms"] and style != "finding" and n("hl"):
    cmd.show("sticks", "byres hl"); cmd.color("magenta", "hl and elem C")
    focus = focus or "hl"

if style == "system_box":
    cmd.reset()                     # axis-aligned: box edges stay parallel to the image
elif True:
    cmd.orient("visible" if not focus else focus)
if style == "system_box":
    cmd.zoom("all", 2.0)
elif focus:
    cmd.zoom(focus, P["zoom_buffer"])
else:
    cmd.zoom("visible", 2.0)
base = cmd.get_view()
turns = {"front": None, "side": ("y", 90), "top": ("x", 90)}
written = []
for view in P["views"]:
    cmd.set_view(base)
    if turns[view]:
        cmd.turn(*turns[view])
    out = P["outputs"][view]
    cmd.png(out, width=P["width"], height=P["height"], dpi=P["dpi"], ray=1 if P["ray"] else 0)
    written.append(out)
json.dump({"written": written, "atoms": cmd.count_atoms("m"), "highlighted": len(labels),
           "highlighted_labels": labels[:30],
           "cell": P.get("_cell")}, open(P["report"], "w"))
'''


def _pymol_executable() -> str | None:
    explicit = os.environ.get("SPA_VIZ_PYMOL")
    if explicit:
        return explicit if os.access(explicit, os.X_OK) else None
    sibling = Path(sys.executable).with_name("pymol")
    return str(sibling) if sibling.exists() else shutil.which("pymol")


def render_structure_preview(structure_file: str, style: str = "overview", views: list[str] | None = None,
                             atoms: list[int] | None = None, output_dir: str | None = None,
                             output_name: str | None = None, width: int = 1200, height: int = 900,
                             dpi: int = 150, ray: bool = True, background: str = "white",
                             zoom_buffer: float = 6.0, timeout: int = 300, finding_id: str | None = None) -> dict:
    """Render PNG preview(s) of a PDB/mmCIF structure with headless PyMOL.

    style: overview | confidence | finding | ligand_site | system_box.
    views: any of front/side/top (default ["front"]; system_box defaults to
    ["front", "top"]). atoms: 0-based atom indices in file order to highlight
    (pass a triage finding's "atoms"), or finding_id: a triage finding id
    such as "empty_metal_site-1" (implies style="finding"). Writes PNGs, the PyMOL program, its
    parameters and a manifest; returns their paths. A preview is for looking:
    show it to a person or a multimodal reviewer, then record the outcome with
    register_visual_review. It is not evidence that preparation is correct.
    """
    path = Path(structure_file).expanduser()
    if not path.is_file():
        return error("structure_not_found", f"No such file: {path}")
    if path.suffix.lower() not in (".pdb", ".ent", ".cif", ".mmcif"):
        return error("structure_format_unsupported", "Use a .pdb, .ent, .cif or .mmcif file")
    if style not in STYLES:
        return error("preview_style_unsupported", f"Unknown style {style!r}", hints=[f"Use one of {STYLES}"])
    views = list(views or (["front", "top"] if style == "system_box" else ["front"]))
    bad = [v for v in views if v not in VIEWS]
    if bad or not views:
        return error("preview_view_unsupported", f"Unknown views {bad}", hints=[f"Use any of {VIEWS}"])
    if finding_id and atoms is None:
        from protein_spa.viz.triage import triage_structure

        tri = triage_structure(str(path))
        match = [f for f in tri.get("findings", []) if f["id"] == finding_id]
        if not match:
            return error("preview_finding_not_found", f"No triage finding {finding_id!r}",
                         hints=["Run triage_structure and use an id from its findings."])
        atoms = match[0]["atoms"]
        if style == "overview":
            style = "finding"
    if style == "finding" and not atoms:
        return error("preview_atoms_required", "style='finding' needs the atoms to highlight",
                     hints=["Pass a triage finding's 'atoms' list."])
    pymol = _pymol_executable()
    if not pymol:
        return error("pymol_not_available", "PyMOL executable not found",
                     hints=["Install pymol-open-source in this env, or set SPA_VIZ_PYMOL=/path/to/pymol."])
    confidence = "bfactor"
    if style == "confidence":
        from protein_spa.viz.triage import triage_structure

        if path.suffix.lower() in (".pdb", ".ent"):
            tri = triage_structure(str(path))
            confidence = tri.get("confidence", {}).get("kind", "bfactor") if tri.get("success") else "bfactor"
    from protein_spa.viz.triage import LIPIDS

    out_dir = Path(output_dir).expanduser().resolve() if output_dir else default_output_dir("previews")
    out_dir.mkdir(parents=True, exist_ok=True)
    base = sanitize_name(output_name or f"{path.stem}.{finding_id or style}")
    outputs = {v: str(out_dir / f"{base}.{v}.png") for v in views}
    params = {"structure": str(path.resolve()), "style": style, "views": views, "atoms": [int(a) for a in atoms or []],
              "outputs": outputs, "width": int(width), "height": int(height), "dpi": int(dpi), "ray": bool(ray),
              "background": background, "zoom_buffer": float(zoom_buffer), "confidence": confidence,
              "lipids": sorted(LIPIDS), "report": str(out_dir / f"{base}.render.json")}
    program = out_dir / f"{base}.pymol.py"
    params_file = out_dir / f"{base}.params.json"
    program.write_text(_PYMOL_PROGRAM)
    params_file.write_text(json.dumps(params, indent=2))
    try:
        run = subprocess.run([pymol, "-cq", str(program), "--", str(params_file)], capture_output=True,
                             text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return error("pymol_render_timeout", f"PyMOL did not finish within {timeout} s",
                     hints=["Use ray=false, fewer views, or a smaller width/height."])
    report = {}
    try:
        report = json.loads(Path(params["report"]).read_text())
    except (OSError, ValueError):
        pass
    pngs = [outputs[v] for v in views if Path(outputs[v]).is_file()]
    if run.returncode != 0 or not pngs:
        return error("pymol_render_failed", "PyMOL did not write the preview",
                     stderr=run.stderr[-2000:], stdout=run.stdout[-2000:])
    manifest = {"created_at": now_iso(), "tool": "render_structure_preview", "structure_file": str(path.resolve()),
                "style": style, "finding_id": finding_id, "views": views, "pngs": pngs, "highlighted_atoms": report.get("highlighted", 0),
                "confidence_coloring": confidence if style == "confidence" else None, "cell": report.get("cell"),
                "highlighted_labels": report.get("highlighted_labels", []),
                "pymol_program": str(program), "params": str(params_file),
                "pymol_stdout": run.stdout[-2000:]}
    manifest_path = out_dir / f"{base}.manifest.json"
    write_json(manifest_path, manifest)
    return {"success": True, "pngs": pngs, "views": views, "style": style, "finding_id": finding_id,
            "manifest": str(manifest_path),
            "confidence_coloring": manifest["confidence_coloring"], "highlighted_atoms": manifest["highlighted_atoms"],
            "highlighted_labels": manifest["highlighted_labels"],
            "next_action": "Look at the PNG(s) (or show them to the user), then record what you saw with "
                           "register_visual_review. A clean picture does not validate the chemistry."}
