"""Triage, view, preview, review, analysis and export on the repo's test structures."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from conftest import EIGHT_J01, PIAS1, SIX_V01, need
from protein_spa.viz.analysis import analyze_trajectory
from protein_spa.viz.export import export_viewer_page
from protein_spa.viz.preview import _pymol_executable, render_structure_preview
from protein_spa.viz.review import list_visual_reviews, register_visual_review
from protein_spa.viz.triage import triage_structure
from protein_spa.viz.view import StructureView


# ---------------------------------------------------------------------- triage
def test_triage_pias1_flags_empty_zinc_site_and_disorder():
    t = triage_structure(str(need(PIAS1)))
    assert t["success"] and t["clash_count"] == 0
    by_cat = {f["category"]: f for f in t["findings"]}
    zn = by_cat["empty_metal_site"]
    assert zn["severity"] == "action"
    for res in ("CYS351", "HIS353", "CYS374", "CYS377"):
        assert res in zn["title"]
    assert by_cat["low_confidence"]["title"].startswith("279 residues")
    assert t["confidence"]["kind"] == "plddt"
    assert t["confidence"]["bins"] == {"very_high_>90": 281, "confident_70-90": 64, "low_50-70": 27, "very_low_<=50": 279}
    assert [(s["first"], s["last"]) for s in t["confidence"]["confident_segments"]] == \
        [("3", "66"), ("131", "157"), ("162", "187"), ("193", "417")]


def test_triage_membrane_systems():
    t = triage_structure(str(need(SIX_V01)))
    assert t["method"] == "ELECTRON MICROSCOPY" and t["clash_count"] == 0
    kinds = {h["resname"]: h["kind"] for h in t["het_groups"]}
    assert kinds["PT5"] == "lipid" and kinds["CA"] == "metal/ion"
    his = [f for f in t["findings"] if f["category"] == "empty_metal_site"]
    assert len(his) == 1 and his[0]["severity"] == "review"      # one merged His549 ring, not four

    t = triage_structure(str(need(EIGHT_J01)))
    severe = [f for f in t["findings"] if f["category"] == "clash" and f["severity"] == "action"]
    assert severe and all("PIO" in f["title"] and "ARG87" in f["title"] for f in severe)


def test_triage_errors_are_structured(tmp_path):
    missing = triage_structure(str(tmp_path / "nope.pdb"))
    assert missing["success"] is False and missing["error_code"]


# ---------------------------------------------------------------------- view
def test_view_maps_findings_to_display_indices(md_fixture):
    top, dcd = md_fixture
    v = StructureView(str(top), str(dcd))
    info = v.info()
    assert info["hide_solvent"] and info["frame_count"] == 20 and info["show_cell"]
    assert len(v.frame_bytes(3)) == info["atom_count"] * 12
    assert v.pdb_text.count("\nATOM") + v.pdb_text.startswith("ATOM") >= info["atom_count"] - 50
    with pytest.raises(ValueError):
        v.frame_bytes(20)
    sub = StructureView(str(top), str(dcd), hide_solvent=False, max_frames=5)
    assert sub.info()["frame_count"] == 5 and sub.info()["stride"] == 4
    assert sub.info()["atom_count"] == sub.n_source


def test_view_annotate_pias1():
    v = StructureView(str(need(PIAS1)))
    a = v.annotate(triage_structure(str(PIAS1)))
    zn = next(f for f in a["findings"] if f["category"] == "empty_metal_site")
    assert len(zn["shown"]) == 5 and len(zn["context"]) == 28      # SG x3 + ND1/NE2; 3 Cys + 1 His
    assert zn["focus"]["radius"] > 4
    per = a["confidence"]["per_residue"]
    assert len(per) == 651 and all(p["shown"] for p in per)
    assert v.residue(100)["label"].startswith("A/")


def test_view_rejects_mismatched_trajectory(md_fixture):
    _, dcd = md_fixture
    with pytest.raises(ValueError, match="atoms"):
        StructureView(str(need(PIAS1)), str(dcd))


# ---------------------------------------------------------------------- preview / review
needs_pymol = pytest.mark.skipif(not _pymol_executable(), reason="PyMOL not installed")


@needs_pymol
def test_preview_finding_by_id(tmp_path):
    r = render_structure_preview(str(need(PIAS1)), finding_id="empty_metal_site-1", views=["front", "side"],
                                 width=400, height=300, ray=False, output_dir=str(tmp_path))
    assert r["success"], r
    assert r["style"] == "finding" and len(r["pngs"]) == 2
    assert sorted(r["highlighted_labels"]) == sorted(
        ["A/CYS351/SG", "A/HIS353/ND1", "A/HIS353/NE2", "A/CYS374/SG", "A/CYS377/SG"])
    assert Path(r["pngs"][0]).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


@needs_pymol
def test_preview_confidence_and_errors(tmp_path):
    r = render_structure_preview(str(need(PIAS1)), style="confidence", width=300, height=200, ray=False,
                                 output_dir=str(tmp_path))
    assert r["success"] and r["confidence_coloring"] == "plddt"
    assert render_structure_preview(str(PIAS1), style="nope")["error_code"] == "preview_style_unsupported"
    assert render_structure_preview(str(PIAS1), finding_id="nope-1")["error_code"] == "preview_finding_not_found"


def test_review_record_and_listing(tmp_path):
    image = tmp_path / "a.png"
    image.write_bytes(b"\x89PNG fake")
    r = register_visual_review(str(image), verdict="needs_attention", reviewer="multimodal_llm",
                               checks={"flagged_site": "fail", "framing": "pass"}, structure_file=str(PIAS1),
                               output_dir=str(tmp_path / "rev"))
    assert r["success"] and r["requires_user_confirmation"] and r["failed_checks"] == ["flagged_site"]
    record = json.loads(Path(r["review_file"]).read_text())
    assert len(record["image_sha256"]) == 64 and record["checks"]["components"]["result"] == "not_checked"
    assert register_visual_review(str(image), verdict="looks_ok", reviewer="not_available")["error_code"] == "review_inconsistent"
    assert register_visual_review(str(image), verdict="ok?", reviewer="human")["error_code"] == "review_verdict_invalid"
    listed = list_visual_reviews(str(tmp_path / "rev"), structure_file=str(PIAS1))["reviews"]
    assert len(listed) == 1 and listed[0]["verdict"] == "needs_attention"


# ---------------------------------------------------------------------- analysis / export
def test_analysis(md_fixture, tmp_path):
    top, dcd = md_fixture
    r = analyze_trajectory(str(top), str(dcd), output_dir=str(tmp_path), timestep_ps=0.1)
    assert r["success"] and r["frames"] == 20
    assert r["series"]["rmsd"][0] == pytest.approx(0, abs=0.01)   # float32 QCP noise is ~0.005 A
    assert 0 < r["rmsd_A"]["max"] < 3 and 5 < r["rg_A"]["first"] < 20
    assert len(r["series"]["rmsf"]) == 65
    for path in r["files"].values():
        assert Path(path).is_file()
    assert analyze_trajectory(str(top), str(dcd), rmsf_selection="name XX")["error_code"] == "analysis_selection_empty"


def test_analysis_ignores_the_periodic_box(md_fixture, tmp_path):
    """A second chain in another periodic image is not motion: it used to be measured as 120 A of it."""
    import mdtraj as md

    top, _ = md_fixture
    one = md.load(str(top)).atom_slice(md.load(str(top)).topology.select("protein"))
    two = one.stack(one)
    box = 8.0
    xyz = np.repeat(two.xyz, 4, axis=0) + 0.5
    for frame in range(4):  # the copy hops to a neighbouring image, frame by frame
        xyz[frame, one.n_atoms:, 0] += box * frame
    traj = md.Trajectory(xyz, two.topology)
    traj.unitcell_lengths = np.tile([box, box, box], (len(xyz), 1))
    traj.unitcell_angles = np.tile([90.0, 90.0, 90.0], (len(xyz), 1))
    traj[0].save_pdb(str(tmp_path / "dimer.pdb"))
    traj.save_dcd(str(tmp_path / "dimer.dcd"))

    r = analyze_trajectory(str(tmp_path / "dimer.pdb"), str(tmp_path / "dimer.dcd"), output_dir=str(tmp_path))
    assert r["success"] and r["imaged"]
    assert r["rmsd_A"]["max"] < 0.1
    assert abs(r["rg_A"]["change"]) < 0.1


def test_export_static_page_and_budget(md_fixture, tmp_path):
    top, dcd = md_fixture
    r = export_viewer_page(str(top), str(dcd), output_dir=str(tmp_path), max_frames=50)
    assert r["success"] and r["frames"] == 20
    small = export_viewer_page(str(top), str(dcd), output_dir=str(tmp_path), output_name="small", max_bytes=300_000)
    assert small["success"] and 1 < small["frames"] < 20 and small["page_bytes"] <= 300_000 and small["notes"]
    page = Path(small["output_file"]).read_text()
    assert 'window.SPA_MODE="static"' in page and 'id="spa-data"' in page and "integrity=" in page
    data = json.loads(page.split('id="spa-data">', 1)[1].split("</script>", 1)[0])
    import base64
    import gzip

    frames = np.frombuffer(gzip.decompress(base64.b64decode(data["frames_gz"])), dtype="<f4")
    assert frames.size == small["frames"] * 3 * data["info"]["atom_count"]
    assert data["info"]["frame_sources"][0] == 0
    too_small = export_viewer_page(str(need(PIAS1)), output_dir=str(tmp_path), max_bytes=100_000)
    assert too_small["error_code"] == "export_too_large"


def test_cli_triage_json_is_clean(md_fixture):
    import subprocess
    import sys

    top, dcd = md_fixture
    run = subprocess.run([sys.executable, "-m", "protein_spa.viz", "export", str(top), "--traj", str(dcd), "--max-frames", "2",
                          "--output", str(Path(top).parent / "cli")], capture_output=True, text=True,
                         cwd=Path(__file__).resolve().parents[2])
    assert run.returncode == 0, run.stderr
    assert json.loads(run.stdout)["frames"] == 2          # DCD reader chatter must not reach stdout


def test_pymol_path_override(monkeypatch, tmp_path):
    fake = tmp_path / "pymol"
    fake.write_text("#!/bin/sh\nexit 0\n")
    fake.chmod(0o755)
    monkeypatch.setenv("SPA_VIZ_PYMOL", str(fake))
    assert _pymol_executable() == str(fake)
    monkeypatch.setenv("SPA_VIZ_PYMOL", str(tmp_path / "missing"))
    r = render_structure_preview(str(need(PIAS1)), output_dir=str(tmp_path))
    assert r["error_code"] == "pymol_not_available"
