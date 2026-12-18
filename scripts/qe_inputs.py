#!/usr/bin/env python3
"""Runnable Quantum ESPRESSO pw.x inputs for the IrOx_VQE slab rebuild.

Extends optimization_iro2_qe_pseudopotential.py (left unchanged) with what a
real bulk vc-relax or slab relax needs: a k-mesh from a reciprocal spacing,
spin polarisation with a starting moment on Ir, relaxation thresholds, a
&CELL block for vc-relax, and an opt-in dipole correction for ASYMMETRIC
slabs only. Fixed atoms come from the structure's ASE FixAtoms constraint.
"""

from pathlib import Path
import sys

import numpy as np
from ase.data import atomic_masses, atomic_numbers

sys.path.insert(0, str(Path(__file__).resolve().parent))
from optimization_iro2_qe_pseudopotential import (  # noqa: E402
    constraint_flags, element_pseudo_file, load_manifest, qe_value,
    unique_symbols_in_order,
)


def kpoints_from_spacing(atoms, kspacing, slab):
    """Monkhorst-Pack mesh from a spacing in 1/Angstrom.

    nk_i = ceil(|b_i| / kspacing) with |b_i| = 2*pi*|reciprocal vector|.
    kspacing 0.17 gives 3x6x1 for the 12.7 x 6.3 A IrO2(110) 2x2 cell.
    For a slab the mesh along z is 1.
    """
    rec = 2.0 * np.pi * np.linalg.norm(np.asarray(atoms.cell.reciprocal()), axis=1)
    nk = [max(1, int(np.ceil(b / kspacing))) for b in rec]
    if slab:
        nk[2] = 1
    return f"{nk[0]} {nk[1]} {nk[2]} 0 0 0"


def write_pw_input(atoms, manifest, output_path, calculation, prefix, kpoints,
                   ecutwfc=None, ecutrho=None, nspin=2, starting_magnetization=0.2,
                   dipole=False, forc_conv_thr=1.0e-3, etot_conv_thr=1.0e-5,
                   nstep=200, cell_dofree="all", press_conv_thr=0.5):
    """Write a pw.x input. Returns the settings actually used, for metadata."""
    if dipole and calculation == "vc-relax":
        raise ValueError("a dipole correction makes no sense for a bulk vc-relax")

    d = manifest.get("calculation_defaults", {})
    ecutwfc = float(ecutwfc if ecutwfc is not None else d.get("ecutwfc", 60))
    ecutrho = float(ecutrho if ecutrho is not None else d.get("ecutrho", 480))
    input_dft = str(d.get("input_dft") or manifest.get("exchange_correlation", "PBE"))
    occupations = str(d.get("occupations", "smearing"))
    smearing = str(d.get("smearing", "mv"))
    degauss = float(d.get("degauss", 0.02))
    pseudo_dir = manifest.get("pseudo_dir", "inputs/pseudopotentials/upf")

    symbols = atoms.get_chemical_symbols()
    species = unique_symbols_in_order(symbols)
    elements = manifest.get("elements", {})
    missing = [s for s in species if s not in elements]
    if missing:
        raise KeyError("manifest has no pseudopotential for: " + ", ".join(missing))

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
          f"  nspin = {int(nspin)},"]
    if int(nspin) == 2:
        # one starting moment per species, in ATOMIC_SPECIES order; Ir only
        for k, s in enumerate(species, start=1):
            L.append(f"  starting_magnetization({k}) = "
                     f"{starting_magnetization if s == 'Ir' else 0.0},")
    if dipole:
        # sawtooth along z with the discontinuity in the vacuum
        L += ["  edir = 3,", "  emaxpos = 0.95,", "  eopreg = 0.05,", "  eamp = 0.0,"]
    L += ["/", "",
          "&ELECTRONS",
          "  conv_thr = 1.0d-8,",
          "  mixing_beta = 0.3,",
          "  electron_maxstep = 200,",
          "/", ""]
    if calculation in ("relax", "vc-relax"):
        L += ["&IONS", "  ion_dynamics = 'bfgs',", "/", ""]
    if calculation == "vc-relax":
        L += ["&CELL", "  cell_dynamics = 'bfgs',",
              f"  cell_dofree = {qe_value(cell_dofree)},",
              f"  press_conv_thr = {press_conv_thr},", "/", ""]

    L.append("ATOMIC_SPECIES")
    for s in species:
        L.append(f"{s:2s}  {float(atomic_masses[atomic_numbers[s]]):.6f}  "
                 f"{element_pseudo_file(elements[s], s)}")
    L += ["", "CELL_PARAMETERS angstrom"]
    for row in np.asarray(atoms.get_cell()):
        L.append(f"  {row[0]: .10f}  {row[1]: .10f}  {row[2]: .10f}")
    L += ["", "ATOMIC_POSITIONS angstrom"]
    for i, (s, p) in enumerate(zip(symbols, atoms.get_positions())):
        fx, fy, fz = constraint_flags(atoms, i)
        L.append(f"{s:2s}  {p[0]: .10f}  {p[1]: .10f}  {p[2]: .10f}  {fx} {fy} {fz}")
    L += ["", "K_POINTS automatic", f"  {kpoints}", ""]

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(L))

    return {"calculation": calculation, "prefix": prefix, "kpoints": kpoints,
            "ecutwfc": ecutwfc, "ecutrho": ecutrho, "input_dft": input_dft,
            "occupations": occupations, "smearing": smearing, "degauss": degauss,
            "nspin": int(nspin),
            "starting_magnetization_Ir": starting_magnetization if int(nspin) == 2 else None,
            "dipole_correction": bool(dipole),
            "forc_conv_thr": forc_conv_thr, "etot_conv_thr": etot_conv_thr,
            "nstep": nstep,
            "cell_dofree": cell_dofree if calculation == "vc-relax" else None,
            "fixed_atoms": [i for i in range(len(atoms))
                            if constraint_flags(atoms, i) == (0, 0, 0)],
            "pseudo_dir": pseudo_dir}
