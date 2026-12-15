"""Shared fixtures. Structures come from protein_spa/tests/data/pdb_tests; the
small solvated trajectory is generated once per session with OpenMM."""

from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]  # repository root
PDB_TESTS = Path(__file__).resolve().parent / "data" / "pdb_tests"
PIAS1 = PDB_TESTS / "PIAS1" / "AF-O75925-F1-model_v6.pdb"
SIX_V01 = PDB_TESTS / "6v01" / "6V01.pdb"
EIGHT_J01 = PDB_TESTS / "8j01" / "8J01.pdb"


def need(path: Path) -> Path:
    if not path.is_file():
        pytest.skip(f"missing test structure {path}")
    return path


@pytest.fixture(autouse=True)
def _outputs(tmp_path, monkeypatch):
    monkeypatch.setenv("SPA_VIZ_OUTPUT", str(tmp_path / "out"))


@pytest.fixture(scope="session")
def md_fixture(tmp_path_factory):
    """(topology.pdb, traj.dcd): PIAS1 1-65 solvated, 20 frames. Reused via $SPA_VIZ_FIXTURES."""
    cached = os.environ.get("SPA_VIZ_FIXTURES")
    if cached and (Path(cached) / "sap_traj.dcd").is_file():
        return Path(cached) / "sap_topology.pdb", Path(cached) / "sap_traj.dcd"
    if not (importlib.util.find_spec("openmm") and importlib.util.find_spec("pdbfixer")):
        pytest.skip("openmm/pdbfixer not installed; cannot build the MD fixture")
    out = tmp_path_factory.mktemp("md")
    need(PIAS1)
    subprocess.run([sys.executable, str(Path(__file__).with_name("make_md_fixture.py")), str(out)],
                   check=True, capture_output=True)
    return out / "sap_topology.pdb", out / "sap_traj.dcd"
