#!/usr/bin/env python3
"""Runnable Quantum ESPRESSO pw.x inputs driven by a material spec.

A material spec (materials/<name>.yaml or .json) holds everything that is a
fact about the oxide rather than about one calculation: structure prototype,
cell parameters with their source, species labels with pseudopotentials and
starting moments, magnetic ordering, Hubbard terms, surface face, and DFT
defaults. This module turns an ASE Atoms object plus a spec into a pw.x
input for scf, relax or vc-relax.

Species are *labels*, not elements. For a nonmagnetic rutile oxide the labels
are just "Ir" and "O". For an antiferromagnet such as hematite the spec can
declare "Fe1" and "Fe2" for the same element with opposite moments, and the
caller passes a per-atom label list. Fixed atoms come from the Atoms object's
FixAtoms constraint.

Pure functions, no I/O beyond reading the spec and writing the input file.
Nothing here runs QE.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from ase.data import atomic_masses, atomic_numbers


# ---------------------------------------------------------------- spec I/O

def load_material(path) -> Dict[str, Any]:
    """Load a material spec (YAML or JSON) and check the keys this module needs."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"material spec not found: {path}")
    text = path.read_text()
    if path.suffix.lower() == ".json":
        spec = json.loads(text)
    else:
        try:
            import yaml  # type: ignore
        except ImportError as exc:
            raise ImportError("PyYAML is needed for a YAML spec: pip install pyyaml, "
                              "or save the spec as JSON") from exc
        spec = yaml.safe_load(text)
    if not isinstance(spec, dict):
        raise ValueError(f"spec did not parse to a mapping: {path}")

    for key in ("name", "species", "dft"):
        if key not in spec:
            raise KeyError(f"material spec {path} has no '{key}' block")
    labels = [s["label"] for s in spec["species"]]
    if len(labels) != len(set(labels)):
        raise ValueError(f"duplicate species labels in {path}: {labels}")
    for s in spec["species"]:
        for key in ("label", "element", "pseudo"):
            if key not in s:
                raise KeyError(f"species entry {s} lacks '{key}'")
    return spec


def species_by_label(spec: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    return {s["label"]: s for s in spec["species"]}


def labels_for_atoms(atoms, spec: Dict[str, Any],
                     labels: Optional[Sequence[str]] = None) -> List[str]:
    """Per-atom species labels.

    If `labels` is given it is checked and returned. Otherwise each atom gets
    the unique label for its element; an element with more than one label in
    the spec (a magnetic sublattice) must be labelled by the caller, and an
    element with no label is an error.
    """
    table = species_by_label(spec)
    symbols = atoms.get_chemical_symbols()

    if labels is not None:
        labels = list(labels)
        if len(labels) != len(atoms):
            raise ValueError(f"{len(labels)} labels for {len(atoms)} atoms")
        for lab, sym in zip(labels, symbols):
            if lab not in table:
                raise KeyError(f"label {lab!r} is not in the spec")
            if table[lab]["element"] != sym:
                raise ValueError(f"label {lab!r} is for {table[lab]['element']}, "
                                 f"atom is {sym}")
        return labels

    by_element: Dict[str, List[str]] = {}
    for lab, s in table.items():
        by_element.setdefault(s["element"], []).append(lab)
    out = []
    for sym in symbols:
        cands = by_element.get(sym, [])
        if not cands:
            raise KeyError(f"spec has no species for element {sym}")
        if len(cands) > 1:
            raise ValueError(f"element {sym} has labels {cands}; pass per-atom "
                             "labels (magnetic sublattices need them)")
        out.append(cands[0])
    return out


# ---------------------------------------------------------------- helpers

def qe_value(value: Any) -> str:
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, (int, float)):
        return str(value)
    return f"'{value}'"


def unique_in_order(items: Sequence[str]) -> List[str]:
    seen, out = set(), []
    for x in items:
        if x not in seen:
            out.append(x)
            seen.add(x)
    return out


def constraint_flags(atoms, i: int) -> Tuple[int, int, int]:
    """QE if_pos flags: (0,0,0) for an atom held by a FixAtoms constraint."""
    for c in atoms.constraints:
        if hasattr(c, "get_indices") and i in set(int(k) for k in c.get_indices()):
            return (0, 0, 0)
    return (1, 1, 1)


def kpoints_from_spacing(atoms, kspacing: float, slab: bool) -> str:
    """Monkhorst-Pack mesh from a spacing in 1/Angstrom.

    nk_i = ceil(|b_i| / kspacing), |b_i| = 2*pi*|reciprocal row i|.
    kspacing 0.17 gives 3x6x1 for the 12.7 x 6.3 A IrO2(110) 2x2 cell.
    For a slab the mesh along the third vector is 1.
    """
    rec = 2.0 * np.pi * np.linalg.norm(np.asarray(atoms.cell.reciprocal()), axis=1)
    nk = [max(1, int(np.ceil(b / kspacing))) for b in rec]
    if slab:
        nk[2] = 1
    return f"{nk[0]} {nk[1]} {nk[2]} 0 0 0"


# ---------------------------------------------------------------- writer

def write_pw_input(atoms, spec: Dict[str, Any], output_path, calculation: str,
                   prefix: str, kpoints: str, labels: Optional[Sequence[str]] = None,
                   ecutwfc: Optional[float] = None, ecutrho: Optional[float] = None,
                   nspin: Optional[int] = None, dipole: bool = False,
                   forc_conv_thr: float = 1.0e-3, etot_conv_thr: float = 1.0e-5,
                   nstep: int = 200, cell_dofree: str = "all",
                   press_conv_thr: float = 0.5) -> Dict[str, Any]:
    """Write a pw.x input. Returns the settings actually used, for metadata.

    Defaults for cutoffs, smearing, functional and nspin come from the spec;
    the keyword arguments override them for one calculation.
    """
    if calculation not in ("scf", "relax", "vc-relax"):
        raise ValueError(f"calculation must be scf, relax or vc-relax, not {calculation!r}")
    if dipole and calculation == "vc-relax":
        raise ValueError("a dipole correction makes no sense for a bulk vc-relax")

    dft = spec["dft"]
    mag = spec.get("magnetism", {}) or {}
    hub = spec.get("hubbard") or None

    ecutwfc = float(ecutwfc if ecutwfc is not None else dft["ecutwfc"])
    ecutrho = float(ecutrho if ecutrho is not None else dft["ecutrho"])
    nspin = int(nspin if nspin is not None else mag.get("nspin", 1))
    input_dft = str(dft.get("input_dft", "PBE"))
    occupations = str(dft.get("occupations", "smearing"))
    smearing = str(dft.get("smearing", "mv"))
    degauss = float(dft.get("degauss", 0.02))
    vdw_corr = dft.get("vdw_corr")  # e.g. "dft-d3"; None means none
    pseudo_dir = str(spec.get("pseudo_dir", "inputs/pseudopotentials/upf"))
    conv_thr = dft.get("conv_thr", "1.0d-8")
    mixing_beta = float(dft.get("mixing_beta", 0.3))

    atom_labels = labels_for_atoms(atoms, spec, labels)
    species = unique_in_order(atom_labels)
    table = species_by_label(spec)

    L = ["&CONTROL",
         f"  calculation = {qe_value(calculation)},",
         f"  prefix = {qe_value(prefix)},",
         f"  pseudo_dir = {qe_value(pseudo_dir)},",
         "  outdir = './qe_tmp',",
         "  verbosity = 'high',"]
    if calculation in ("relax", "vc-relax"):
        L += [f"  nstep = {int(nstep)},",
              f"  forc_conv_thr = {forc_conv_thr},",
              f"  etot_conv_thr = {etot_conv_thr},"]
    if dipole:
        L += ["  tefield = .true.,", "  dipfield = .true.,"]
    L += ["/", "",
          "&SYSTEM",
          "  ibrav = 0,",
          f"  nat = {len(atoms)},",
          f"  ntyp = {len(species)},",
          f"  ecutwfc = {ecutwfc},",
          f"  ecutrho = {ecutrho},",
          f"  input_dft = {qe_value(input_dft)},",
          f"  occupations = {qe_value(occupations)},",
          f"  smearing = {qe_value(smearing)},",
          f"  degauss = {degauss},",
          f"  nspin = {nspin},"]
    if vdw_corr:
        L.append(f"  vdw_corr = {qe_value(vdw_corr)},")
    moments = {}
    if nspin == 2:
        # one starting moment per species label, in ATOMIC_SPECIES order
        for k, lab in enumerate(species, start=1):
            m = float(table[lab].get("moment", 0.0))
            moments[lab] = m
            L.append(f"  starting_magnetization({k}) = {m},")
    if dipole:
        # sawtooth along the third cell vector, discontinuity in the vacuum
        L += ["  edir = 3,", "  emaxpos = 0.95,", "  eopreg = 0.05,", "  eamp = 0.0,"]
    L += ["/", "",
          "&ELECTRONS",
          f"  conv_thr = {conv_thr},",
          f"  mixing_beta = {mixing_beta},",
          "  electron_maxstep = 200,",
          "/", ""]
    if calculation in ("relax", "vc-relax"):
        L += ["&IONS", "  ion_dynamics = 'bfgs',", "/", ""]
    if calculation == "vc-relax":
        L += ["&CELL", "  cell_dynamics = 'bfgs',",
              f"  cell_dofree = {qe_value(cell_dofree)},",
              f"  press_conv_thr = {press_conv_thr},", "/", ""]

    L.append("ATOMIC_SPECIES")
    for lab in species:
        el = table[lab]["element"]
        L.append(f"{lab:4s} {float(atomic_masses[atomic_numbers[el]]):.6f}  {table[lab]['pseudo']}")
    L += ["", "CELL_PARAMETERS angstrom"]
    for row in np.asarray(atoms.get_cell()):
        L.append(f"  {row[0]: .10f}  {row[1]: .10f}  {row[2]: .10f}")
    L += ["", "ATOMIC_POSITIONS angstrom"]
    for i, (lab, p) in enumerate(zip(atom_labels, atoms.get_positions())):
        fx, fy, fz = constraint_flags(atoms, i)
        L.append(f"{lab:4s} {p[0]: .10f}  {p[1]: .10f}  {p[2]: .10f}  {fx} {fy} {fz}")
    L += ["", "K_POINTS automatic", f"  {kpoints}", ""]

    hubbard_terms = []
    if hub:
        # QE >= 7.1 HUBBARD card: U <label>-<manifold> <value in eV>
        proj = hub.get("projector", "ortho-atomic")
        L.append(f"HUBBARD ({proj})")
        for t in hub.get("terms", []):
            if t["label"] in species:
                L.append(f"U {t['label']}-{t['manifold']} {float(t['U'])}")
                hubbard_terms.append(dict(t))
        L.append("")

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(L))

    return {"material": spec["name"], "calculation": calculation, "prefix": prefix,
            "kpoints": kpoints, "ecutwfc": ecutwfc, "ecutrho": ecutrho,
            "input_dft": input_dft, "vdw_corr": vdw_corr,
            "occupations": occupations, "smearing": smearing, "degauss": degauss,
            "nspin": nspin, "starting_magnetization": moments,
            "species": [{"label": lab, "element": table[lab]["element"],
                         "pseudo": table[lab]["pseudo"]} for lab in species],
            "hubbard": hubbard_terms or None,
            "dipole_correction": bool(dipole),
            "forc_conv_thr": forc_conv_thr, "etot_conv_thr": etot_conv_thr,
            "nstep": nstep,
            "cell_dofree": cell_dofree if calculation == "vc-relax" else None,
            "fixed_atoms": [i for i in range(len(atoms))
                            if constraint_flags(atoms, i) == (0, 0, 0)],
            "pseudo_dir": pseudo_dir}
