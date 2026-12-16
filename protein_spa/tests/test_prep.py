"""The preparation pipeline: one end-to-end run, plus the rules that decide what it produces.

The end-to-end run uses a slice of the committed PIAS1 model, so it needs no network and takes
about a second. It is the test that catches a broken import, a renamed helper or a step that stops
writing its outputs — the failures that used to reach `main`.
"""

from __future__ import annotations

import gemmi
import pytest

from conftest import PIAS1, need
from protein_spa import checks, clean, protonation, structure
from protein_spa.changelog import ChangeLog
from protein_spa.cli import _given, main
from protein_spa.parametrize import box_text
from protein_spa.pipeline import Options, run
from protein_spa.viz.triage import triage_structure

# Residues of the PIAS1 SAP domain used as the test protein, and the sequence said to be deposited:
# three unmodelled residues at each end, so both chain ends need a cap.
FIRST, LAST, FLANK = 11, 45, 3


@pytest.fixture(scope="module")
def small_protein(tmp_path_factory):
    """A 35-residue protein with a deposited sequence longer than the model."""
    st = gemmi.read_structure(str(need(PIAS1)))
    st.setup_entities()
    chain = st[0]["A"]
    out = gemmi.Structure()
    out.name, out.cell, out.spacegroup_hm = "SAP", st.cell, st.spacegroup_hm
    model = gemmi.Model("1")
    new = gemmi.Chain("A")
    for res in chain:
        if FIRST <= res.seqid.num <= LAST:
            new.add_residue(res)
    model.add_chain(new)
    out.add_model(model)
    out.setup_entities()
    entity = out.get_entity_of(out[0]["A"].get_polymer())
    entity.full_sequence = [r.name for r in chain if FIRST - FLANK <= r.seqid.num <= LAST + FLANK]
    out.assign_label_seq_id()
    path = tmp_path_factory.mktemp("prep") / "sap.pdb"
    out.write_pdb(str(path))
    return path


def _prep(source, outdir, **kwargs) -> dict:
    opts = Options(source=str(source), outdir=outdir, name="sap", offline=True, parametrize=False, **kwargs)
    return run(opts)


# ------------------------------------------------------------------ end to end
def test_prep_small_protein_end_to_end(small_protein, tmp_path):
    result = _prep(small_protein, tmp_path / "out")
    checklist, report = result["checklist"], result["report"]

    # The force field is the gate: it fails if a residue, cap or hydrogen is wrong.
    assert checklist.items["V.1"][0] == "PASS", checklist.items["V.1"][1]
    assert checklist.items["V.6"][0] == "PASS"
    assert report["ff14sb"]["ok"] and not report["ff14sb"]["unexpected"]
    assert report["net_charge"]["valid"]
    assert float(report["net_charge"]["total"]).is_integer()
    assert not report["duplicates"]

    # Both ends are unresolved in the deposited sequence, so both are capped.
    prepared = gemmi.read_structure(str(result["paths"]["complex_pdb"]))
    names = [r.name for ch in prepared[0] for r in ch]
    assert names.count("ACE") == 1 and names.count("NME") == 1
    assert sum(1 for ch in prepared[0] for r in ch for a in r if a.is_hydrogen()) > 100

    for key in ("complex_pdb", "complex_cif", "protein_pdb", "log", "checklist", "report"):
        assert result["paths"][key].is_file()
    assert result["log"].section("review")  # a run that raises no question at all would be suspect


def test_capping_switched_off_places_no_caps(small_protein, tmp_path):
    """`cap_termini: false` used to be reported as honoured while Spruce capped anyway."""
    result = _prep(small_protein, tmp_path / "nocaps", cap_termini=False)
    prepared = gemmi.read_structure(str(result["paths"]["complex_pdb"]))
    names = [r.name for ch in prepared[0] for r in ch]
    assert "ACE" not in names and "NME" not in names


def test_prep_with_the_open_source_backend(small_protein, tmp_path):
    result = _prep(small_protein, tmp_path / "openmm", backend="openmm")
    assert result["checklist"].items["V.1"][0] == "PASS", result["checklist"].items["V.1"][1]


def test_a_neutral_lysine_keeps_its_peptide_bonds(small_protein, tmp_path):
    """OpenMM's PDB reader neither bonds LYN nor renames it, so the chain used to break there."""
    result = _prep(small_protein, tmp_path / "ph12", ph=12.0)
    names = [r.name for ch in gemmi.read_structure(str(result["paths"]["complex_pdb"]))[0] for r in ch]
    assert "LYN" in names, "no neutral lysine at pH 12; the fixture or PROPKA changed, so pick another pH"
    # Before the fix the LYN and the residue before it both came back without a template.
    assert result["report"]["ff14sb"]["ok"] and not result["report"]["ff14sb"]["unexpected"]
    assert result["checklist"].items["V.1"][0] == "PASS", result["checklist"].items["V.1"][1]


# ------------------------------------------------------------------ input names
def test_protonation_states_in_residue_names_are_undone():
    """Input already prepared elsewhere (HID/HIE/CYX) must not skip this tool's pH decision."""
    st = gemmi.read_structure(str(need(PIAS1)))
    for ch in st[0]:
        for r in ch:
            if r.name == "HIS":
                r.name = "HIE"
    log = ChangeLog()
    clean.normalise_variants(st, log)
    assert not [r for ch in st[0] for r in ch if r.name == "HIE"]
    assert any("decided again at the assay pH" in e.text for e in log.section("changed"))


def test_long_chain_names_are_shortened():
    """A two-character chain name used to lose its first character in PDB text, silently."""
    st = gemmi.read_structure(str(need(PIAS1)))
    st[0][0].name = "AB"
    log = ChangeLog()
    assert structure.shorten_chain_names(st, log) == {"AB": "A"}
    assert [ch.name for ch in st[0]] == ["A"]
    assert any("AB → A" in e.text for e in log.section("review"))


def test_residues_sharing_a_number_get_their_own_pka(tmp_path):
    """PROPKA names a residue by chain and number, so 14, 14A and 14B had to be told apart."""
    st = gemmi.read_structure(str(need(PIAS1)))
    chain = st[0]["A"]
    second = chain[1]
    second.seqid.num, second.seqid.icode = chain[0].seqid.num, "A"
    renumbered = protonation.write_protein_heavy(st, tmp_path / "propka.pdb")
    real = sorted(renumbered.values())
    assert len(set(real)) == len(real)  # every residue is still its own
    assert (chain.name, chain[0].seqid.num, " ") in real
    assert (chain.name, second.seqid.num, "A") in real
    moved = [k for k, v in renumbered.items() if k[1] != v[1]]
    assert len(moved) == 1


# ------------------------------------------------------------------ shared checks
def test_overlapping_waters_next_to_each_other_are_found():
    """The 'sequence neighbour' rule is about bonded residues; two waters are never bonded."""
    text = ("CRYST1  50.000  50.000  50.000  90.00  90.00  90.00 P 1           1\n"
            "HETATM    1  O   HOH A 101      10.000  10.000  10.000  1.00 10.00           O\n"
            "HETATM    2  O   HOH A 102      11.400  10.000  10.000  1.00 10.00           O\nEND\n")
    st = gemmi.read_pdb_string(text)
    found = checks.close_contacts(st, 2.2)
    assert len(found) == 1 and round(found[0][0], 1) == 1.4


def test_numbering_jump_without_a_break_is_not_a_gap(tmp_path):
    """The review tool reported 'unmodelled residues' where the chain is continuous."""
    def residue(num, x):
        return (f"ATOM  {num * 4 - 3:5d}  N   ALA A{num:4d}    {x:8.3f}   0.000   0.000  1.00 10.00           N\n"
                f"ATOM  {num * 4 - 2:5d}  CA  ALA A{num:4d}    {x + 1.0:8.3f}   0.000   0.000  1.00 10.00           C\n"
                f"ATOM  {num * 4 - 1:5d}  C   ALA A{num:4d}    {x + 2.0:8.3f}   0.000   0.000  1.00 10.00           C\n"
                f"ATOM  {num * 4:5d}  O   ALA A{num:4d}    {x + 2.5:8.3f}   1.000   0.000  1.00 10.00           O\n")
    # Residues 1, 2 and then 20: numbering jumps, but every peptide bond is intact.
    path = tmp_path / "jump.pdb"
    path.write_text(residue(1, 0.0) + residue(2, 3.3) + residue(20, 6.6) + "END\n")
    t = triage_structure(str(path))
    assert t["success"]
    assert [f for f in t["findings"] if f["category"] == "gap"] == []
    assert t["chains"][0]["gaps"] == 0


# ------------------------------------------------------------------ command line
def test_abbreviated_options_are_refused(small_protein, capsys):
    """`--pad 2.0` was accepted and then ignored in favour of the settings file."""
    with pytest.raises(SystemExit) as exc:
        main(["prep", str(small_protein), "--pad", "2.0"])
    assert exc.value.code == 2
    assert "unrecognized arguments" in capsys.readouterr().err


def test_options_joined_to_their_short_flag_count_as_given():
    assert "outdir" in _given(["prep", "X", "-omine"])
    assert "padding_nm" in _given(["prep", "X", "--padding=2.0"])


def test_box_text_follows_the_settings():
    fixed = Options(source="X", box_size_nm=(8.0, 8.0, 9.0))
    assert box_text(fixed) == "a 8 × 8 × 9 nm box"
    assert box_text(Options(source="X", box_shape="cube", padding_nm=1.2)) == "a cube box with 1.2 nm padding"
