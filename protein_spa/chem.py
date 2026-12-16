"""Residue and component vocabularies used to classify structure contents.

These lists encode general structural-biology knowledge (residue atom sets,
common crystallisation additives, cofactors, ions). They are defaults only:
every classification can be overridden from the command line with
``--keep`` / ``--remove`` / ``--ligand``.
"""

from __future__ import annotations

# Heavy atoms of the 20 standard amino acids (PDB names, no OXT).
BACKBONE = ("N", "CA", "C", "O")
SIDECHAIN_HEAVY = {
    "ALA": ("CB",),
    "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("CB", "CG", "OD1", "ND2"),
    "ASP": ("CB", "CG", "OD1", "OD2"),
    "CYS": ("CB", "SG"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "GLY": (),
    "HIS": ("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
    "ILE": ("CB", "CG1", "CG2", "CD1"),
    "LEU": ("CB", "CG", "CD1", "CD2"),
    "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "MET": ("CB", "CG", "SD", "CE"),
    "PHE": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "PRO": ("CB", "CG", "CD"),
    "SER": ("CB", "OG"),
    "THR": ("CB", "OG1", "CG2"),
    "TRP": ("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "TYR": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "VAL": ("CB", "CG1", "CG2"),
}
STANDARD_AA = frozenset(SIDECHAIN_HEAVY)

# AMBER/ff14SB names for protonation variants, mapped to their parent residue.
AMBER_VARIANTS = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS",
    "ASH": "ASP", "GLH": "GLU", "LYN": "LYS",
    "CYX": "CYS", "CYM": "CYS",
}
CAPS = frozenset({"ACE", "NME", "NMA"})
# The two AMBER variant names OpenMM's PDB reader neither bonds nor renames, so a file carrying one
# comes back with the chain broken at that residue. See validate.register_pdb_residues.
PDB_UNREADABLE = {n: AMBER_VARIANTS[n] for n in ("LYN", "CYM")}
# Names that only record a protonation state (AMBER and CHARMM); the parent residue is the same molecule.
PROTONATION_VARIANTS = {**AMBER_VARIANTS, "HSD": "HIS", "HSE": "HIS", "HSP": "HIS"}
# Every residue name that stands for a standard amino acid -> that amino acid
# (AMBER and CHARMM protonation names, and selenomethionine).
RESIDUE_PARENT = {**PROTONATION_VARIANTS, "MSE": "MET"}
AMINO_NAMES = STANDARD_AA | frozenset(RESIDUE_PARENT)
NUCLEIC = frozenset({"A", "C", "G", "U", "T", "DA", "DC", "DG", "DT", "DU", "ADE", "CYT", "GUA", "THY", "URA"})

# Modified residues with an unambiguous standard parent that differs only by
# an atom substitution, so they can be converted without losing information.
CONVERTIBLE_MODIFIED = {
    "MSE": ("MET", {"SE": ("SD", "S")}),  # selenomethionine -> methionine
}

WATER = frozenset({"HOH", "WAT", "DOD", "H2O", "SOL", "TIP", "TIP3", "TIP3P", "TIP4", "TIP4P", "OPC"})

# Monatomic ions: residue name -> formal charge.
ION_CHARGE = {
    "LI": 1, "NA": 1, "K": 1, "RB": 1, "CS": 1,
    "MG": 2, "CA": 2, "SR": 2, "BA": 2,
    "ZN": 2, "MN": 2, "MN3": 3, "FE": 3, "FE2": 2, "CO": 2, "3CO": 3,
    "NI": 2, "CU": 2, "CU1": 1, "CD": 2, "HG": 2, "PT": 2, "PB": 2,
    "AL": 3, "GA": 3, "YB": 3, "LA": 3, "GD": 3, "TB": 3,
    "CL": -1, "BR": -1, "IOD": -1, "F": -1,
}
# Ions that the ff14SB/TIP3P ion set in OpenMM can parameterise directly.
FF_IONS = frozenset({"LI", "NA", "K", "RB", "CS", "MG", "CL", "BR", "IOD", "F",
                     "CA", "ZN"})
# Transition metals and other ions usually bound to the protein for a reason.
STRUCTURAL_METALS = frozenset({"ZN", "MN", "MN3", "FE", "FE2", "CO", "3CO", "NI",
                               "CU", "CU1", "CD", "MG", "CA", "HG"})
METAL_ELEMENTS = frozenset({"Li", "Na", "K", "Rb", "Cs", "Mg", "Ca", "Sr", "Ba",
                            "Zn", "Mn", "Fe", "Co", "Ni", "Cu", "Cd", "Hg", "Pt",
                            "Pb", "Al", "Ga", "Yb", "La", "Gd", "Tb", "Mo", "W", "V"})

# Common crystallisation and buffer additives (excipients). Removed by default
# because they come from the crystallisation medium, not the assay ([1] p. 15).
EXCIPIENTS = frozenset({
    "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "2PE", "PE4", "PE8", "15P",
    "12P", "PG0", "PGO", "PGR", "MPD", "MRD", "DMS", "DMF", "ACT", "ACY", "FMT",
    "SO4", "PO4", "SCN", "NO3", "CIT", "FLC", "TRS", "BME", "DTT", "DTU", "IMD",
    "EPE", "MES", "BTB", "B3P", "TAR", "TLA", "MLI", "MLA", "IPA", "EOH", "MOH",
    "ACN", "AZI", "NH4", "BU3", "SIN", "CO3", "BCT", "TBU", "MPO", "CXS", "HEZ",
    "BEN", "PEU", "PPI", "POL", "1BO", "IOH", "BU1", "UNX", "OXL", "MLT", "NHE",
    "SRT", "LMT", "BOG", "HTG", "DIO", "CAC", "PGA", "2OP", "GBL",
})
# Phosphate and sulfate can also sit in genuine anion-binding sites.
AMBIGUOUS_EXCIPIENTS = frozenset({"SO4", "PO4", "ACT", "ACY", "CIT", "FLC", "TAR", "MLI"})

COFACTORS = frozenset({
    "HEM", "HEC", "HEA", "HEB", "HDD", "CLA", "BCL", "FAD", "FDA", "FMN", "NAD",
    "NAI", "NAP", "NDP", "ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "GTP", "GDP",
    "GNP", "GSP", "GCP", "SAM", "SAH", "SFG", "COA", "ACO", "PLP", "PMP", "TPP",
    "TDP", "B12", "CNC", "F3S", "SF4", "FES", "MGD", "H4B", "BH4", "THF", "FOL",
    "UDP", "UTP", "CTP", "CDP", "PQQ", "LPA", "BTN", "UQ1", "U10", "MQ7", "ADN",
})
GLYCANS = frozenset({
    "NAG", "NDG", "BMA", "MAN", "FUC", "FUL", "GAL", "GLA", "GLC", "BGC", "SIA",
    "XYS", "XYP", "A2G", "NGA", "FRU", "SUC", "TRE", "GCU", "BDP", "IDS", "MMA",
})
LIPIDS = frozenset({
    "OLC", "OLA", "OLB", "PLM", "MYR", "STE", "CLR", "CHD", "Y01", "POV", "PCW",
    "PEE", "PEF", "PGW", "LHG", "CDL", "LDA", "DPC", "D10", "D12", "UND", "HEX",
    "POPC", "POPE", "POPG", "POPS", "DOPC", "DOPE", "DPPC", "DMPC", "DLPC", "CHL1", "CHOL",
    "PIP2", "PIP3", "PT5", "PIO", "LPP",
})

# Titratable residues with ff14SB variants: name -> (state if protonated,
# state if deprotonated). The default at neutral pH is listed first.
TITRATABLE = {
    "ASP": ("ASH", "ASP"),
    "GLU": ("GLH", "GLU"),
    "HIS": ("HIP", "HIS"),
    "LYS": ("LYS", "LYN"),
    "CYS": ("CYS", "CYM"),
}

# Plain-language names for residue variants, used in the change log.
STATE_WORDS = {
    "HID": "HID (neutral histidine, H on Nδ1)",
    "HIE": "HIE (neutral histidine, H on Nε2)",
    "HIP": "HIP (doubly protonated histidine, charge +1)",
    "ASH": "ASH (protonated, neutral aspartic acid)",
    "GLH": "GLH (protonated, neutral glutamic acid)",
    "LYN": "LYN (neutral lysine)",
    "CYM": "CYM (deprotonated cysteine, charge −1)",
    "CYX": "CYX (disulfide-bonded cysteine)",
}

# van der Waals radii (Å) for clash checks.
VDW = {"H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
       "F": 1.47, "Cl": 1.75, "Br": 1.85, "I": 1.98, "Se": 1.90}
POLAR = frozenset({"N", "O"})


# Polymer atoms that are not side-chain atoms: protein backbone, plus the nucleic-acid backbone.
POLYMER_BACKBONE = frozenset(BACKBONE) | {"OXT", "P", "OP1", "OP2", "O5'", "C5'", "C4'", "C3'", "O3'"}


def parent(name: str) -> str:
    """Standard amino-acid name for a residue name: HID -> HIS, MSE -> MET; other names unchanged."""
    return RESIDUE_PARENT.get(name, name)


def expected_heavy(name: str) -> tuple:
    """Heavy-atom names of a complete standard amino acid (no OXT); () for any other residue."""
    p = parent(name)
    return BACKBONE + SIDECHAIN_HEAVY[p] if p in SIDECHAIN_HEAVY else ()
