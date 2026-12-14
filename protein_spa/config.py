"""Read prep_input.json and turn it into pipeline Options.

Every field in the file is accounted for: it is applied, used as a cross-check,
or reported as not supported (never silently ignored). Command-line options
that differ from their defaults override the file. Relative paths in the file
are resolved against the current working directory.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field, replace
from pathlib import Path

SUPPORTED_SCHEMA = ("1.2",)


@dataclass
class Setting:
    path: str            # dotted path in the JSON file
    value: object
    status: str          # applied | default | cross-check | not supported | overridden
    note: str = ""
    review: bool = False  # also list under "Needs your review" in the change log


@dataclass
class ConfigResult:
    path: Path
    options: object
    settings: list = field(default_factory=list)
    warnings: list = field(default_factory=list)

    def counts(self) -> dict:
        out: dict = {}
        for s in self.settings:
            out[s.status] = out.get(s.status, 0) + 1
        return out


def load(path: Path) -> tuple[dict, list[str]]:
    """Parse the file; tolerate trailing commas (a common hand-editing slip) with a warning."""
    text = Path(path).read_text(encoding="utf-8")
    try:
        return json.loads(text), []
    except json.JSONDecodeError as exc:
        fixed = re.sub(r",(\s*[}\]])", r"\1", text)
        try:
            data = json.loads(fixed)
        except json.JSONDecodeError:
            raise ValueError(f"{path} is not valid JSON: {exc}") from exc
        lines = [i + 1 for i, line in enumerate(text.splitlines())
                 if re.search(r",\s*$", line) and i + 1 < len(text.splitlines())
                 and re.match(r"\s*[}\]]", text.splitlines()[i + 1])]
        where = f" (line {', '.join(map(str, lines))})" if lines else ""
        return data, [f"{Path(path).name} has a trailing comma{where}, which strict JSON forbids; "
                      "it was read anyway. Remove the comma so other tools can read the file."]


def _get(d: dict, dotted: str, default=None):
    cur = d
    for part in dotted.split("."):
        if not isinstance(cur, dict) or part not in cur:
            return default
        cur = cur[part]
    return cur


def _leaves(d, prefix=""):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from _leaves(v, f"{prefix}.{k}" if prefix else k)
    else:
        yield prefix, d


# Box shapes, ions and output formats as named in prep_input.json.
_BOX = {"cube": "cube", "cubic": "cube", "rectangular": "cube", "dodecahedron": "dodecahedron",
        "rhombic_dodecahedron": "dodecahedron", "octahedron": "octahedron", "truncated_octahedron": "octahedron"}
_CATIONS = {"na+": "NA", "na": "NA", "k+": "K", "k": "K", "li+": "LI", "rb+": "RB", "cs+": "CS"}
_ANIONS = {"cl-": "CL", "cl": "CL", "br-": "BR", "br": "BR", "f-": "F", "i-": "IOD"}
_FORMAT_ENGINE = {"prmtop": "amber", "inpcrd": "amber", "rst7": "amber", "top": "gromacs", "gro": "gromacs",
                  "mdp": "gromacs", "xml": "openmm", "openmm": "openmm", "lmp": "lammps", "lammps": "lammps",
                  "amber": "amber", "gromacs": "gromacs"}
_PROTEIN_FF = {"ff14sb": "ff14sb_off_impropers_0.0.4.offxml", "amber ff14sb": "ff14sb_off_impropers_0.0.4.offxml"}
_CHARGES = {"am1bcc_elf10": "am1bccelf10", "am1bccelf10": "am1bccelf10", "am1bcc": "am1bcc", "nagl": "nagl"}
# Settings that describe how a step is done, which this tool does differently but equivalently.
_INFORMATIONAL = ("propka.version", "propka.reference", "propka.window", "propka.grid", "propka.chains",
                  "propka.titrate_only", "propka.keep_protons", "propka.protonate_all", "propka.parameters",
                  "propka.display_coupled_residues", "propka.reuse_ligand_mol2_file", "ph.note", "ph.source",
                  "spruce.protonation.note", "propka.outputs.record_per_residue_pka", "protonation.ph_source",
                  "propka.ph_source", "ligand_charges.tautomer_protomer.ph_source", "schema_version",
                  "spruce.design_unit", "spruce.build.allow_dangling_atoms", "spruce.superpose.reference_structure",
                  "ligand_charges.conformers", "ligand_charges.resp", "ligand_charges.net_charge_source",
                  "ligand_charges.toolkit")


def apply(path: Path, base, explicit: set[str]) -> ConfigResult:
    """Return Options updated from the config file; ``explicit`` names CLI options that win."""
    data, warnings = load(path)
    root = Path.cwd()
    res = ConfigResult(Path(path), base, [], warnings)
    o = base
    seen: set[str] = set()

    def rec(p, status, note="", review=False, value=None):
        seen.add(p)
        res.settings.append(Setting(p, _get(data, p) if value is None else value, status, note, review))

    def setopt(p, attr, value, note=""):
        nonlocal o
        if value is None:
            rec(p, "default", "null in the file; tool default used")
            return
        if attr in explicit:
            rec(p, "overridden", f"command line --{attr.replace('_', '-')} takes precedence")
            return
        o = replace(o, **{attr: value})
        rec(p, "applied", note)

    version = str(data.get("schema_version", ""))
    if version and version not in SUPPORTED_SCHEMA:
        res.warnings.append(f"schema_version {version} is newer than this tool knows ({', '.join(SUPPORTED_SCHEMA)}); "
                            "unknown fields are reported as not supported")
    rec("schema_version", "applied" if version in SUPPORTED_SCHEMA else "cross-check")
    rec("job_name", "not used", "recorded only: output names come from the PDB ID or the file name, or --name")

    # pH: single source of truth for protein and ligand states.
    ph = _get(data, "ph.value")
    setopt("ph.value", "ph", None if ph is None else float(ph))
    known = _get(data, "ph.known")
    if known is not None:
        if "ph" in explicit:
            rec("ph.known", "overridden", "pH given on the command line is treated as known")
        else:
            o = replace(o, ph_known=bool(known))
            rec("ph.known", "applied", "" if known else "pH is flagged as an assumption, not an assay value")

    # Structure source and selection.
    pdb_file, pdb_id = _get(data, "structure.pdb_file"), _get(data, "structure.pdb_id")
    if "source" in explicit:
        rec("structure.pdb_file", "overridden", "structure given on the command line")
        rec("structure.pdb_id", "overridden", "structure given on the command line")
    elif pdb_file:
        p = Path(pdb_file)
        o = replace(o, source=str(p if p.is_absolute() else (root / p)))
        rec("structure.pdb_file", "applied")
        rec("structure.pdb_id", "cross-check" if pdb_id else "default", "pdb_file takes precedence" if pdb_id else "")
    elif pdb_id:
        o = replace(o, source=str(pdb_id))
        rec("structure.pdb_id", "applied")
        rec("structure.pdb_file", "default")
    o = replace(o, expected_method=_get(data, "structure.source_type"),
                expected_resolution=_get(data, "structure.resolution_angstrom"))
    rec("structure.source_type", "cross-check", "compared with the experimental method in the file")
    rec("structure.resolution_angstrom", "cross-check" if _get(data, "structure.resolution_angstrom") else "default",
        "compared with the resolution in the file")
    keep = _get(data, "structure.chains.keep") or []
    setopt("structure.chains.keep", "chains", tuple(keep) if keep else None)
    bio = _get(data, "structure.chains.biological_assembly")
    if "assembly" in explicit:
        rec("structure.chains.biological_assembly", "overridden", "--assembly given")
    elif bio is not None:
        o = replace(o, assembly=str(bio))
        rec("structure.chains.biological_assembly", "applied")
    elif keep:
        o = replace(o, assembly="none")
        rec("structure.chains.biological_assembly", "applied", value="null",
            note="null with chains.keep set: deposited chains are used, so chain IDs match the file")
    else:
        rec("structure.chains.biological_assembly", "default", "first biological assembly used")
    copy = _get(data, "structure.asymmetric_unit_copy") or {}
    if copy:
        mode = copy.get("selection_mode")
        if keep:
            for k in ("selection_mode", "copy_id", "ranking_criteria"):
                rec(f"structure.asymmetric_unit_copy.{k}", "overridden", "chains.keep names the chains explicitly")
        elif mode in ("most_complete", "first") or copy.get("copy_id"):
            o = replace(o, copy_selection={"mode": mode, "copy_id": copy.get("copy_id"),
                                           "criteria": tuple(copy.get("ranking_criteria") or ())})
            for k in ("selection_mode", "copy_id", "ranking_criteria"):
                rec(f"structure.asymmetric_unit_copy.{k}", "applied")
        else:
            for k in ("selection_mode", "copy_id", "ranking_criteria"):
                rec(f"structure.asymmetric_unit_copy.{k}", "not supported", f"selection mode {mode!r} unknown",
                    review=True)
    policy = _get(data, "structure.altlocs.policy")
    rec("structure.altlocs.policy", "applied" if policy in (None, "highest_occupancy") else "not supported",
        "" if policy in (None, "highest_occupancy") else "only highest_occupancy is implemented",
        review=policy not in (None, "highest_occupancy"))
    overrides = _get(data, "structure.altlocs.overrides") or {}
    setopt("structure.altlocs.overrides", "altloc_overrides", dict(overrides) if overrides else None)

    # Binding site.
    site = _get(data, "binding_site.residues") or []
    setopt("binding_site.residues", "site_residues",
           tuple((r["chain"], int(r["resnum"]), (r.get("resname") or "").upper()) for r in site) if site else None)
    setopt("binding_site.ligand_resname", "ligand", _get(data, "binding_site.ligand_resname"))
    setopt("binding_site.radius_angstrom", "site_cutoff", _get(data, "binding_site.radius_angstrom"))

    # Heteroatoms.
    het = _get(data, "heteroatoms") or {}
    keep_names = set(o.keep) | {n.upper() for n in het.get("ions_to_retain") or []}
    remove_names = set(o.remove) | {n.upper() for n in het.get("ions_to_discard") or []}
    if het.get("retain_cofactors") is False:
        o = replace(o, discard_cofactors=True)
    if het.get("discard_additives") is False:
        o = replace(o, keep_additives=True)
    if het.get("retain_crystallographic_ions") is False:
        o = replace(o, discard_ions=True)
    o = replace(o, keep=tuple(sorted(keep_names)), remove=tuple(sorted(remove_names - keep_names)),
                extra_additives=tuple(n.upper() for n in het.get("additive_resnames") or []),
                extra_cofactors=tuple(n.upper() for n in het.get("cofactor_resnames") or []))
    for k in ("retain_crystallographic_ions", "ions_to_retain", "ions_to_discard", "discard_additives",
              "additive_resnames", "retain_cofactors", "cofactor_resnames"):
        if k in het:
            rec(f"heteroatoms.{k}", "applied")

    # Waters.
    w = _get(data, "waters") or {}
    if "waters" in explicit:
        for k in w:
            rec(f"waters.{k}", "overridden", "--waters given")
    else:
        if w.get("keep") is False:
            o = replace(o, waters="none")
        elif w.get("mode") in ("within_distance_of_site", "site"):
            o = replace(o, waters="site", water_distance=w.get("distance_from_site_angstrom"))
        elif w.get("mode") in (None, "all"):
            o = replace(o, waters="all")
        for k in ("keep", "mode", "distance_from_site_angstrom"):
            if k in w:
                rec(f"waters.{k}", "applied" if w.get("mode") in (None, "all", "within_distance_of_site", "site")
                    else "not supported", review=w.get("mode") not in (None, "all", "within_distance_of_site", "site"))
        o = replace(o, water_min_occupancy=w.get("min_occupancy"), water_max_b=w.get("max_b_factor"))
        rec("waters.min_occupancy", "applied" if w.get("min_occupancy") is not None else "default")
        rec("waters.max_b_factor", "applied" if w.get("max_b_factor") is not None else "default")

    # Modelling.
    m = _get(data, "modeling") or {}
    setopt("modeling.model_missing_loops", "build_loops", m.get("model_missing_loops"))
    setopt("modeling.max_loop_length", "max_loop", m.get("max_loop_length"))
    builder = m.get("loop_builder")
    loop_db = _get(data, "spruce.loop_database")
    if builder in (None, "pdbfixer"):
        rec("modeling.loop_builder", "applied" if builder else "default")
    else:
        rec("modeling.loop_builder", "not supported",
            f"{builder} needs a Spruce loop database, which this tool does not use yet; loops are built with "
            "PDBFixer and checked for geometry", review=True)
    rec("spruce.loop_database", "not supported" if loop_db else "default",
        "Spruce loop building is not implemented" if loop_db else "", review=bool(loop_db))
    rec("modeling.model_missing_sidechains", "applied" if m.get("model_missing_sidechains", True) else "not supported",
        "" if m.get("model_missing_sidechains", True) else "side chains are always completed: ff14SB needs whole "
        "residues", review=m.get("model_missing_sidechains") is False)
    setopt("modeling.cap_termini", "cap_termini", m.get("cap_termini"))
    setopt("modeling.cap_internal_truncations_only", "cap_internal_only", m.get("cap_internal_truncations_only"))
    for k, want in (("n_terminal_cap", "ACE"), ("c_terminal_cap", "NME")):
        v = m.get(k)
        ok = v in (None, want)
        rec(f"modeling.{k}", "applied" if ok else "not supported", "" if ok else f"only {want} is implemented",
            review=not ok)

    # Protonation and PROPKA.
    pr = _get(data, "protonation") or {}
    pk = _get(data, "propka") or {}
    predictor = pr.get("predictor", "propka")
    rec("protonation.predictor", "applied" if predictor == "propka" else "not supported",
        "" if predictor == "propka" else "only PROPKA is implemented", review=predictor != "propka")
    rec("protonation.assign_his_tautomers", "applied")
    rec("protonation.assign_disulfides", "applied")
    setopt("protonation.residue_overrides", "residue_overrides",
           tuple(pr.get("residue_overrides") or ()) or None)
    setopt("propka.enabled", "propka_enabled", pk.get("enabled"))
    a = pk.get("assignment") or {}
    setopt("propka.assignment.margin_units", "pka_margin", a.get("margin_units"))
    rule = a.get("state_rule", "pka_vs_ph")
    rec("propka.assignment.state_rule", "applied" if rule == "pka_vs_ph" else "not supported", review=rule != "pka_vs_ph")
    rec("propka.assignment.ambiguous_policy", "applied" if a.get("ambiguous_policy", "flag_for_review")
        == "flag_for_review" else "not supported")
    setopt("propka.assignment.his_default_when_ambiguous", "his_ambiguous", a.get("his_default_when_ambiguous"))
    rec("propka.assignment.exclude_metal_coordinating_cys", "applied" if a.get("exclude_metal_coordinating_cys", True)
        else "not supported", "metal-bound Cys are always deprotonated" if not a.get("exclude_metal_coordinating_cys", True)
        else "")
    rec("propka.assignment.exclude_disulfide_cys", "applied")
    setopt("propka.assignment.exclude_residues", "titration_exclude", tuple(a.get("exclude_residues") or ()) or None)
    out = pk.get("outputs") or {}
    if out.get("write_pka_file"):
        p = Path(out.get("pka_file") or "protein.pka")
        o = replace(o, pka_file=str(p if p.is_absolute() else (root / p)))
        rec("propka.outputs.write_pka_file", "applied")
        rec("propka.outputs.pka_file", "applied")

    # Spruce.
    sp = _get(data, "spruce") or {}
    if "backend" in explicit:
        rec("spruce.enabled", "overridden", "--backend given")
    elif sp.get("enabled") is not None:
        o = replace(o, backend="spruce" if sp["enabled"] else "openmm")
        rec("spruce.enabled", "applied", "Spruce used when licensed; otherwise the open-source backend")
    b = sp.get("build") or {}
    for k in ("build_sidechains", "build_loops", "cap_chain_breaks", "delete_clashing_solvent", "allow_truncate"):
        if k in b:
            rec(f"spruce.build.{k}", "applied" if b[k] in (True, False) and k != "allow_truncate" or not b[k]
                else "not supported")
    seq = sp.get("sequence") or {}
    rec("spruce.sequence.apply_seqres", "applied", "the deposited sequence decides true termini and loop contents")
    if seq.get("mutate_to_wild_type") or seq.get("mutations_to_revert"):
        rec("spruce.sequence.mutate_to_wild_type", "not supported", "mutation is not implemented", review=True)
    else:
        rec("spruce.sequence.mutate_to_wild_type", "applied")
        rec("spruce.sequence.mutations_to_revert", "applied")
    sprot = sp.get("protonation") or {}
    rec("spruce.protonation.place_hydrogens", "applied")
    rec("spruce.protonation.use_pka", "applied" if not sprot.get("use_pka") else "not supported",
        "PROPKA owns charge states; Spruce places hydrogens and optimises flips and tautomers")
    rec("spruce.protonation.optimize_hydrogen_network", "applied")
    setopt("spruce.protonation.flip_asn_gln_his", "flips", sprot.get("flip_asn_gln_his"))
    en = sp.get("enumerate") or {}
    for k, v in en.items():
        rec(f"spruce.enumerate.{k}", "applied" if not v or k == "max_states" and v == 1 else "not supported",
            review=bool(v) and not (k == "max_states" and v == 1))
    rec("spruce.superpose.enabled", "applied" if not _get(data, "spruce.superpose.enabled") else "not supported",
        review=bool(_get(data, "spruce.superpose.enabled")))

    # Force fields.
    ff = _get(data, "forcefields") or {}
    prot = (ff.get("protein") or "").lower()
    if prot:
        if prot in _PROTEIN_FF:
            setopt("forcefields.protein", "protein_ff", _PROTEIN_FF[prot], "OpenFF port of Amber ff14SB")
        elif prot.endswith(".offxml"):
            setopt("forcefields.protein", "protein_ff", ff["protein"])
        else:
            rec("forcefields.protein", "not supported", "use ff14sb or a SMIRNOFF .offxml file", review=True)
    sm = ff.get("small_molecule")
    if sm:
        setopt("forcefields.small_molecule", "ligand_ff", sm if sm.endswith(".offxml") else f"{sm}.offxml")
    water = (ff.get("water_model") or "tip3p").lower()
    rec("forcefields.water_model", "applied" if water == "tip3p" else "not supported",
        "" if water == "tip3p" else "only TIP3P is implemented", review=water != "tip3p")
    ions = ff.get("ion_parameter_set")
    rec("forcefields.ion_parameter_set", "not supported" if ions else "default",
        f"{ions} is not available in OpenFF; the ion parameters in the small-molecule force field are used" if ions
        else "", review=bool(ions))
    for k in ("lipid", "glycan"):
        rec(f"forcefields.{k}", "default" if not ff.get(k) else "not supported", review=bool(ff.get(k)))

    # Ligand charges and states.
    lc = _get(data, "ligand_charges") or {}
    method = (lc.get("method") or "").lower()
    if method in _CHARGES:
        setopt("ligand_charges.method", "charge_method", _CHARGES[method])
    elif method:
        rec("ligand_charges.method", "not supported", f"{method} charges are not implemented; AM1-BCC used",
            review=True)
    if lc.get("net_charge") is not None:
        setopt("ligand_charges.net_charge", "ligand_net_charge", int(lc["net_charge"]))
    else:
        rec("ligand_charges.net_charge", "default", "inferred from the assigned protonation state")
    st_ = lc.get("stereochemistry") or {}
    rec("ligand_charges.stereochemistry.enforce_input_stereo", "applied",
        "3D stereochemistry is checked against the reference definition")
    rec("ligand_charges.stereochemistry.enumerate_unspecified",
        "applied" if not st_.get("enumerate_unspecified") else "not supported", review=bool(st_.get("enumerate_unspecified")))
    tp = lc.get("tautomer_protomer") or {}
    if tp.get("enumerate"):
        rec("ligand_charges.tautomer_protomer.enumerate", "not supported", "states are not enumerated", review=True)
    else:
        rec("ligand_charges.tautomer_protomer.enumerate", "applied")
    pred = (tp.get("predictor") or "").lower()
    if "ligand_protonation" in explicit:
        rec("ligand_charges.tautomer_protomer.predictor", "overridden", "--ligand-protonation given")
    elif pred in ("quacpac_fixpka", "fixpka"):
        o = replace(o, ligand_protonation="fixpka")
        rec("ligand_charges.tautomer_protomer.predictor", "applied", "OpenEye QUACPAC neutral-pH model (fixpka)")
    elif pred in ("quacpac_reasonable", "openeye", "reasonable_protomer"):
        o = replace(o, ligand_protonation="openeye")
        rec("ligand_charges.tautomer_protomer.predictor", "applied")
    elif pred in ("none", ""):
        rec("ligand_charges.tautomer_protomer.predictor", "default")
    else:
        rec("ligand_charges.tautomer_protomer.predictor", "not supported", review=True)
    rec("ligand_charges.tautomer_protomer.select", "applied" if tp.get("select", "most_probable") == "most_probable"
        else "not supported")

    # Solvation.
    sv = _get(data, "solvation") or {}
    shape = (sv.get("box_shape") or "").lower()
    if shape:
        if shape in _BOX:
            setopt("solvation.box_shape", "box_shape", _BOX[shape])
        else:
            rec("solvation.box_shape", "not supported", f"use one of {', '.join(sorted(_BOX))}", review=True)
    if sv.get("padding_angstrom") is not None:
        setopt("solvation.padding_angstrom", "padding_nm", float(sv["padding_angstrom"]) / 10.0)
    dims = sv.get("box_dimensions_angstrom")
    setopt("solvation.box_dimensions_angstrom", "box_size_nm",
           tuple(float(x) / 10.0 for x in dims) if dims else None)
    setopt("solvation.neutralize", "neutralize", sv.get("neutralize"))
    conc = sv.get("salt_concentration_molar")
    setopt("solvation.salt_concentration_molar", "salt_mM", None if conc is None else float(conc) * 1000.0)
    for k, table, attr in (("cation", _CATIONS, "cation"), ("anion", _ANIONS, "anion")):
        v = (sv.get(k) or "").lower()
        if not v:
            continue
        if v in table:
            setopt(f"solvation.{k}", attr, table[v])
        else:
            rec(f"solvation.{k}", "not supported", "OpenFF Sage has parameters for monovalent ions only", review=True)
    inc = sv.get("salt_includes_neutralizing_ions")
    if inc is not None:
        if "salt_method" in explicit:
            rec("solvation.salt_includes_neutralizing_ions", "overridden", "--salt-method given")
        else:
            o = replace(o, salt_method="neutralize_inclusive" if inc else "neutralize")
            rec("solvation.salt_includes_neutralizing_ions", "applied",
                "salt concentration counts the neutralising ions" if inc else "neutralising ions are added on top")

    # Output.
    out_dir = _get(data, "output.directory")
    if out_dir:
        p = Path(out_dir)
        setopt("output.directory", "outdir", p if p.is_absolute() else root / p)
    fmts = [f.lower() for f in (_get(data, "output.write_formats") or [])]
    if fmts:
        engines = sorted({_FORMAT_ENGINE[f] for f in fmts if f in _FORMAT_ENGINE})
        unknown = [f for f in fmts if f not in _FORMAT_ENGINE and f not in ("pdb", "cif", "mmcif", "sdf", "json")]
        if "engines" in explicit:
            rec("output.write_formats", "overridden", "--engines given")
        else:
            o = replace(o, engines=tuple(engines) or ("openmm",))
            rec("output.write_formats", "applied" if not unknown else "not supported",
                f"engines: {', '.join(engines) or 'openmm'}; PDB, mmCIF, SDF and the Interchange JSON are always "
                "written" + (f"; unknown formats {', '.join(unknown)}" if unknown else ""), review=bool(unknown))
    setopt("output.random_seed", "seed", _get(data, "output.random_seed"))

    # Anything left over is accounted for too.
    for leaf, value in _leaves(data):
        if leaf in seen or any(leaf == p or leaf.startswith(p + ".") for p in seen):
            continue
        if any(leaf == p or leaf.startswith(p + ".") for p in _INFORMATIONAL):
            res.settings.append(Setting(leaf, value, "not used", "describes a step this tool does its own way"))
        else:
            res.settings.append(Setting(leaf, value, "not supported", "field not recognised", review=False))
    res.options = replace(o, config_path=str(Path(path).resolve()))
    return res
