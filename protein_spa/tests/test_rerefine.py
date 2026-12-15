"""Re-refinement without Phenix: stand-in programs on the PATH exercise everything around it."""

from __future__ import annotations

import sys

import gemmi
import pytest

from protein_spa import rerefine, sources, structure
from protein_spa.changelog import ChangeLog

# Two one-residue chains 30 Å apart, each with a water; both belong to assembly 1.
MODEL = """\
REMARK 350 BIOMOLECULE: 1
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1
ATOM      1  N   GLY A   1       1.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       2.400   0.000   0.000  1.00 10.00           C
TER
ATOM      3  N   GLY B   1      31.000   0.000   0.000  1.00 10.00           N
ATOM      4  CA  GLY B   1      32.400   0.000   0.000  1.00 10.00           C
TER
HETATM    5  O   HOH A 101       5.000   0.000   0.000  1.00 10.00           O
HETATM    6  O   HOH B 101      35.000   0.000   0.000  1.00 10.00           O
END
"""

# Stand-in for both programs. 'refine' shifts every atom by 1 Å in y, adds a hydrogen, deletes water B 101
# and adds a water beside chain B in a chain of its own, as Phenix does.
PHENIX = """\
#!{python}
import sys, gemmi
if "ready_set" in sys.argv[0]:
    open("1ABC.updated.pdb", "w").write(open(sys.argv[1]).read())
    sys.exit()
open("args", "w").write(" ".join(sys.argv[1:]))
if {fail}:
    sys.exit("Sorry: bad data")
st = gemmi.read_structure("1ABC.updated.pdb")
for cra in st[0].all():
    cra.atom.pos.y += 1
h = gemmi.Atom(); h.name = "H"; h.element = gemmi.Element("H"); st[0]["A"][0].add_atom(h)
del st[0]["B"][1]
water = st[0]["A"][1].clone(); water.seqid = gemmi.SeqId(1, " "); water.subchain = "S"
water[0].pos = gemmi.Position(29, 0, 0)
solvent = gemmi.Chain("S"); solvent.add_residue(water); st[0].add_chain(solvent)
st.setup_entities(); st.make_mmcif_document().write_file("1ABC_001.cif")
print("bulk-solvent and scaling: r(all,work,free)=0.2010 0.2000 0.2500 n_refl.: 2")
print("bulk-solvent and scaling: r(all,work,free)=0.1910 0.1900 0.2450 n_refl.: 2")
print("Start R-work = 0.3000, R-free = 0.6000\\nFinal R-work = 0.1900, R-free = {r_free}")
"""

SF = """\
data_r1abcsf
_cell.length_a 50
_cell.length_b 50
_cell.length_c 50
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_symmetry.space_group_name_H-M 'P 1'
loop_
_refln.index_h
_refln.index_k
_refln.index_l
_refln.status
_refln.F_meas_au
_refln.{sigma}
_refln.F_calc
1 0 0 o 10 1 11
2 0 0 {second} 20 1 21
"""


@pytest.fixture
def refine(tmp_path, monkeypatch):
    def go(r_free="0.2400", second="f", sigma="F_meas_sigma_au", fail=False):
        for program in ("ready_set", "refine"):
            exe = tmp_path / f"phenix.{program}"
            exe.write_text(PHENIX.format(python=sys.executable, r_free=r_free, fail=fail))
            exe.chmod(0o755)
        monkeypatch.setenv("PATH", str(tmp_path), prepend=":")
        monkeypatch.setattr(sources, "fetch_structure_factors",
                            lambda pdb_id, dest: dest.write_text(SF.format(second=second, sigma=sigma)))
        st = gemmi.read_pdb_string(MODEL)
        st.setup_entities()
        st.make_mmcif_document().write_file(str(tmp_path / "1ABC.cif"))  # as from the RCSB: assemblies by chain label
        st = structure.load(tmp_path / "1ABC.cif")
        log = ChangeLog()
        out = rerefine.run(st, "1ABC", tmp_path / "work", log)
        return st, out, " ".join(e.text for e in log.section("review")), (tmp_path / "work" / "args").read_text()
    return go


def test_refined_atoms_replace_deposited_ones(refine, tmp_path):
    st, out, review, args = refine()
    sel = structure.select(st, "auto", None, ChangeLog())  # the added water must survive assembly generation
    assert [(ch.name, [r.name for r in ch]) for ch in sel[0]] == [("A", ["GLY", "HOH"]), ("B", ["GLY", "HOH"])]
    assert sel[0]["A"][0]["CA"][0].pos.y == pytest.approx(1)
    assert sel[0]["B"][1][0].pos.x == pytest.approx(29)
    assert not any(cra.atom.is_hydrogen() for cra in sel[0].all())
    assert (out["start_r_free"], out["final_r_free"], out["free_set"]) == (0.25, 0.24, "deposited")
    assert "generate" not in args and "did not improve" not in review
    mtz = gemmi.read_mtz_file(str(tmp_path / "work" / "1ABC-sf.mtz"))
    assert {c.label for c in mtz.columns} == {"H", "K", "L", "FP", "SIGFP", "FreeR_flag"}


def test_weak_results_are_flagged(refine):
    _, out, review, args = refine(r_free="0.2600", second="o")
    assert out["free_set"] == "generated" and "r_free_flags.generate=True" in args
    assert "did not improve" in review and "no R-free set" in review


def test_failures_are_reported(refine, monkeypatch):
    with pytest.raises(RuntimeError, match="phenix.refine failed .*bad data"):
        refine(fail=True)
    with pytest.raises(RuntimeError, match="no measured amplitudes"):
        refine(sigma="pdbx_FWT")
    monkeypatch.setattr(rerefine.shutil, "which", lambda _: None)
    with pytest.raises(RuntimeError, match="phenix_env.sh"):
        refine()
