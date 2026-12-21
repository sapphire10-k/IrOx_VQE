#!/usr/bin/env python3
"""Symmetric, gate-verified slab from a material spec.

    python scripts/build_symmetric_slab.py materials/iro2.yaml --layers 5
    python scripts/build_symmetric_slab.py materials/iro2.yaml --layers 7 \
        --bulk-from outputs/qe/bulk/iro2_bulk.out --write-relax-input

Construction (generalised from build_canonical_110_slab.py):
  1. Bulk cell from the spec (experimental) or from a relaxed pw.x output.
  2. A z-periodic stack of --layers + 1 metal planes along the spec's Miller
     index (ase.build.surface, periodic=True; an even count is needed because
     the rutile(110) lattice repeat is two planes), then the bottom plane and
     its oxygens are removed, leaving an odd stack with a metal plane at the
     centre.
  3. The stack is rolled through its periodic boundary in fine steps. Each
     candidate is judged on BOTH faces by the termination rule the spec names
     (the bottom face is judged by flipping z). The middle of the widest
     passing window is selected.
  4. Mirror symmetry about the central plane is checked.
  5. The central trilayer (central metal plane plus the oxygens within half an
     inter-plane spacing of it) is frozen with FixAtoms; both faces relax.
Writes <out-dir>/<name>_<hkl>_L<layers>_<r1>x<r2>.traj, a QE-format structure
container (.in, no calculation settings), a provenance JSON, and optionally a
runnable pw.x relax input via qe_inputs.write_pw_input.
Nothing is run.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from ase.build import surface
from ase.constraints import FixAtoms
from ase.io import read, write

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_bulk_input import bulk_from_spec, check_magnetism, require_filled  # noqa: E402
from qe_inputs import kpoints_from_spacing, load_material, write_pw_input  # noqa: E402
from triage_surface_oxygens import triage  # noqa: E402


# ----------------------------------------------------------- termination rules

def rule_stoichiometric_rutile_110(candidate, spec, surface_threshold=1.5, metal_cutoff=2.2):
    """Pass if the top face is the canonical stoichiometric rutile(110)
    termination (bridging O over 6-fold metal rows, exposed 5-fold cus rows).

    triage_surface_oxygens.triage is written for Ir; for another rutile metal
    the symbols are swapped to Ir on a copy for the geometric test only.
    """
    metal = next(b["element"] for b in spec["structure"]["basis"] if b["element"] != "O")
    c = candidate.copy()
    if metal != "Ir":
        c.set_chemical_symbols(["Ir" if s == metal else s for s in c.get_chemical_symbols()])
    r = triage(c, surface_threshold, metal_cutoff)
    return bool(r["bond_audit"]["passed"] and r["canonical_110"]), r


TERMINATION_RULES = {
    "stoichiometric_rutile_110": rule_stoichiometric_rutile_110,
}


# ----------------------------------------------------------- helpers

def flipped(atoms):
    """Copy with z -> -z and re-centred, so the bottom face becomes the top."""
    f = atoms.copy()
    pos = f.get_positions()
    pos[:, 2] = -pos[:, 2]
    f.set_positions(pos)
    f.center(axis=2)
    return f


def build_candidate(periodic, roll, repeat, vacuum):
    s = periodic.copy()
    sp = s.get_scaled_positions()
    sp[:, 2] = (sp[:, 2] + roll) % 1.0
    s.set_scaled_positions(sp)
    s = s.repeat((repeat[0], repeat[1], 1))
    s.center(vacuum=vacuum, axis=2)
    s.set_pbc((True, True, False))
    return s


def widest_window_midpoint(passing, n_steps):
    step = 1.0 / n_steps
    windows, cur = [], [passing[0]]
    for d in passing[1:]:
        if abs(d - cur[-1]) <= step * 1.5:
            cur.append(d)
        else:
            windows.append(cur)
            cur = [d]
    windows.append(cur)
    if len(windows) > 1 and abs((passing[0] + 1.0) - passing[-1]) <= step * 1.5:
        windows[0] = windows.pop() + windows[0]
    best = max(windows, key=len)
    return best[len(best) // 2], len(best)


def metal_planes(atoms, metal, tol=0.3):
    """Sorted z of the metal planes (cluster metal z within tol)."""
    z = np.sort([a.position[2] for a in atoms if a.symbol == metal])
    planes, cur = [], [z[0]]
    for v in z[1:]:
        if v - cur[-1] <= tol:
            cur.append(v)
        else:
            planes.append(float(np.mean(cur)))
            cur = [v]
    planes.append(float(np.mean(cur)))
    return planes

def trim_bottom_plane(slab, metal, vacuum):
    """Remove the lowest metal plane and the oxygens that belong to it (those
    below the midpoint to the next plane), then re-centre in the vacuum."""
    planes = metal_planes(slab, metal)
    zcut = 0.5 * (planes[0] + planes[1])
    keep = [i for i, a in enumerate(slab) if a.position[2] > zcut]
    s = slab[keep]
    s.center(vacuum=vacuum, axis=2)
    return s


def mirror_deviation(atoms, z0):
    """Max distance (A) from each atom to its best mirror partner about z0,
    allowing in-plane periodic images."""
    pos = atoms.get_positions()
    sym = np.array(atoms.get_chemical_symbols())
    cell = np.asarray(atoms.get_cell())[:2, :2]
    worst = 0.0
    for i in range(len(atoms)):
        target = pos[i].copy()
        target[2] = 2 * z0 - pos[i, 2]
        same = np.where(sym == sym[i])[0]
        d = pos[same] - target
        # minimum-image in x, y
        frac = np.linalg.solve(cell.T, d[:, :2].T).T
        frac -= np.round(frac)
        d[:, :2] = frac @ cell
        worst = max(worst, float(np.min(np.linalg.norm(d, axis=1))))
    return worst


def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ----------------------------------------------------------- main

def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("material", help="materials/<name>.yaml")
    p.add_argument("--layers", type=int, default=5, help="odd number of metal planes")
    p.add_argument("--bulk-from", default=None,
                   help="relaxed pw.x output (vc-relax); default is the spec's experimental cell")
    p.add_argument("--repeat", type=int, nargs=2, default=None, help="overrides surface.repeat")
    p.add_argument("--vacuum", type=float, default=None, help="A, overrides surface.vacuum_A")
    p.add_argument("--scan-steps", type=int, default=192)
    p.add_argument("--symmetry-tol", type=float, default=0.05, help="A")
    p.add_argument("--allow-asymmetric", action="store_true",
                   help="write even if the mirror check fails (records it in provenance)")
    p.add_argument("--out-dir", default="outputs/slabs")
    p.add_argument("--write-relax-input", action="store_true",
                   help="also write a pw.x relax input via qe_inputs (kspacing_slab, nspin from spec)")
    p.add_argument("--nspin", type=int, choices=[1, 2], default=None)
    args = p.parse_args()

    if args.layers % 2 == 0 or args.layers < 3:
        raise SystemExit("--layers must be odd and at least 3 (central plane frozen)")

    spec = load_material(args.material)
    require_filled(spec)
    check_magnetism(spec)
    surf = spec.get("surface") or {}
    rule_name = surf.get("termination")
    if not rule_name:
        raise SystemExit(f"{spec['name']}: surface.termination is null; decide the termination "
                         "and name its rule in the spec before building a slab")
    if rule_name not in TERMINATION_RULES:
        raise SystemExit(f"termination rule {rule_name!r} is not implemented; known rules: "
                         + ", ".join(TERMINATION_RULES))
    rule = TERMINATION_RULES[rule_name]
    miller = tuple(int(x) for x in surf.get("miller", [1, 1, 0]))
    repeat = args.repeat or surf.get("repeat", [1, 1])
    vacuum = args.vacuum if args.vacuum is not None else float(surf.get("vacuum_A", 15.0))
    metal = next(b["element"] for b in spec["structure"]["basis"] if b["element"] != "O")

    # 1. bulk
    if args.bulk_from:
        bulk = read(args.bulk_from, format="espresso-out", index=-1)
        bulk.set_constraint()
        bulk_origin = {"kind": "relaxed", "file": args.bulk_from,
                       "sha256": sha256_of(args.bulk_from)}
    else:
        bulk = bulk_from_spec(spec)
        bulk_origin = {"kind": "experimental", "source": spec["structure"].get("source")}
    bulk_cellpar = [float(x) for x in bulk.cell.cellpar()]

    # 2. periodic stack, one plane taller than wanted (even count is periodic-valid)
    periodic = surface(bulk, miller, layers=args.layers + 1, vacuum=None, periodic=True)

    # 3. roll scan on the even stack, both faces, then trim to odd
    rolls = np.linspace(0, 1, args.scan_steps, endpoint=False)
    passing = []
    for d in rolls:
        cand = build_candidate(periodic, d, repeat, vacuum)
        top_ok, _ = rule(cand, spec)
        if not top_ok:
            continue
        bot_ok, _ = rule(flipped(cand), spec)
        if bot_ok:
            passing.append(d)
    if not passing:
        raise SystemExit("no roll passes the termination rule on both faces of the even stack; "
                         "inspect the stack (right Miller index? rule matches the prototype?)")
    roll, window = widest_window_midpoint(passing, args.scan_steps)
    even_slab = build_candidate(periodic, roll, repeat, vacuum)
    slab = trim_bottom_plane(even_slab, metal, vacuum)
    top_ok, top_report = rule(slab, spec)
    bot_ok, bot_report = rule(flipped(slab), spec)
    if not (top_ok and bot_ok):
        raise SystemExit("final gate failed on the trimmed slab; refusing to write "
                         f"(top {top_ok}, bottom {bot_ok})")
    # 4. symmetry about the central metal plane
    planes = metal_planes(slab, metal)
    if len(planes) != args.layers:
        print(f"[warn] found {len(planes)} {metal} planes, expected {args.layers}")
    z0 = planes[len(planes) // 2]
    dev = mirror_deviation(slab, z0)
    symmetric = dev <= args.symmetry_tol
    if not symmetric and not args.allow_asymmetric:
        raise SystemExit(f"slab is not mirror-symmetric about z={z0:.3f} A "
                         f"(max deviation {dev:.3f} A > {args.symmetry_tol}); "
                         "use --allow-asymmetric to write it anyway")

    # 5. freeze the central trilayer
    spacing = float(np.median(np.diff(planes))) if len(planes) > 1 else 0.0
    z = slab.get_positions()[:, 2]
    frozen = np.abs(z - z0) < 0.5 * spacing
    slab.set_constraint(FixAtoms(mask=frozen))

    # outputs
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    hkl = "".join(str(abs(m)) for m in miller)
    stem = f"{spec['name']}_{hkl}_L{args.layers}_{repeat[0]}x{repeat[1]}"
    traj_path = out / f"{stem}.traj"
    in_path = out / f"{stem}.in"
    prov_path = out / f"{stem}_provenance.json"

    write(str(traj_path), slab)
    cif_path = out / f"{stem}.cif"
    write(str(cif_path), slab)
    pseudos = {s["element"]: s["pseudo"] for s in spec["species"]}
    write(str(in_path), slab, format="espresso-in", pseudopotentials=pseudos)

    relax_settings = None
    relax_path = None
    if args.write_relax_input:
        kspacing = float(spec["dft"].get("kspacing_slab", 0.17))
        kpoints = kpoints_from_spacing(slab, kspacing, slab=True)
        relax_path = out / f"{stem}_relax.in"
        relax_settings = write_pw_input(slab, spec, relax_path, calculation="relax",
                                        prefix=stem, kpoints=kpoints, nspin=args.nspin,
                                        dipole=False)
        relax_settings["kspacing_invA"] = kspacing

    prov = {
        "stage": "symmetric_slab",
        "material_spec": str(args.material),
        "material_spec_sha256": sha256_of(args.material),
        "bulk": bulk_origin,
        "bulk_cellpar_A_deg": bulk_cellpar,
        "miller": list(miller),
        "layers": args.layers,
        "repeat": list(repeat),
        "vacuum_A": vacuum,
        "termination_rule": rule_name,
        "roll": {"selected": float(roll), "passing": len(passing),
                 "scan_steps": args.scan_steps, "window": window},
        "n_atoms": len(slab),
        "formula": slab.get_chemical_formula(),
        "metal_plane_z_A": planes,
        "central_plane_z_A": z0,
        "mirror_max_deviation_A": dev,
        "mirror_symmetric": bool(symmetric),
        "frozen_atoms": [int(i) for i in np.where(frozen)[0]],
        "n_frozen": int(frozen.sum()),
        "top_face": {"bridging_o": top_report.get("bridging_o_indices"),
                     "in_plane_o": top_report.get("in_plane_o_indices"),
                     "top_metal_coordinations": sorted(set(top_report.get("top_ir_plane_coordinations", [])))},
        "bottom_face_passed": bool(bot_ok),
        "files": {"traj": str(traj_path), "structure_container": str(in_path),
                  "relax_input": str(relax_path) if relax_path else None},
        "relax_settings": relax_settings,
        "note": "The .in next to the .traj is a structure container with no calculation "
                "settings. The _relax.in, if written, is the runnable pw.x input.",
    }
    prov_path.write_text(json.dumps(prov, indent=2))

    print(f"[ok] {stem}: {len(slab)} atoms {slab.get_chemical_formula()}, "
          f"roll {roll:.4f} (window {window}/{args.scan_steps}), "
          f"{len(planes)} {metal} planes, mirror dev {dev:.3f} A, "
          f"{int(frozen.sum())} atoms frozen about z={z0:.2f} A")
    print(f"[ok] top-face bridging O: {top_report.get('bridging_o_indices')}")
    print(f"[ok] wrote {traj_path}, {in_path}, {prov_path}"
          + (f", {relax_path}" if relax_path else ""))


if __name__ == "__main__":
    main()
