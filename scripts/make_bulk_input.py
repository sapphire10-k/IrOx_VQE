#!/usr/bin/env python3
"""Bulk pw.x input (vc-relax by default) from a material spec.

    python scripts/make_bulk_input.py materials/iro2.yaml
    python scripts/make_bulk_input.py materials/ruo2.yaml --out-dir outputs/qe/bulk
    python scripts/make_bulk_input.py materials/iro2.yaml --calculation scf --kspacing 0.12

Builds the conventional cell from the spec's spacegroup, cell parameters and
Wyckoff basis with ase.spacegroup.crystal, then writes
    <out-dir>/<name>_bulk.in            pw.x input
    <out-dir>/<name>_bulk_start.traj    the starting structure
    <out-dir>/<name>_bulk_provenance.json  spec hash, settings, k-mesh
Nothing is run. A spec with any required field still null is refused with the
field named; a spec whose magnetism needs per-atom sublattice labels is refused
until that labelling rule exists in the slab builder.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

from ase.io import write
from ase.spacegroup import crystal

sys.path.insert(0, str(Path(__file__).resolve().parent))
from qe_inputs import (kpoints_from_spacing, load_material,  # noqa: E402
                       write_pw_input)


def find_nulls(obj, path=""):
    """Paths of every None inside nested dicts and lists."""
    out = []
    if obj is None:
        return [path or "<root>"]
    if isinstance(obj, dict):
        for k, v in obj.items():
            out += find_nulls(v, f"{path}.{k}" if path else k)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out += find_nulls(v, f"{path}[{i}]")
    return out


def require_filled(spec):
    """Refuse a spec with null or placeholder values in the blocks a bulk input needs."""
    needed = {
        "structure.spacegroup": spec["structure"]["spacegroup"],
        "structure.cellpar": spec["structure"]["cellpar"],
        "structure.basis": spec["structure"]["basis"],
        "species[*].pseudo": [s["pseudo"] for s in spec["species"]],
        "dft.ecutwfc": spec["dft"]["ecutwfc"],
        "dft.ecutrho": spec["dft"]["ecutrho"],
        "dft.kspacing_bulk": spec["dft"].get("kspacing_bulk"),
    }
    if spec.get("hubbard"):
        needed["hubbard.terms[*].U"] = [t.get("U") for t in spec["hubbard"]["terms"]]

    missing = []
    for name, val in needed.items():
        for p in find_nulls(val):
            missing.append(name if p == "<root>" else f"{name}{p}")
    for key in ("ecutwfc", "ecutrho", "kspacing_bulk"):
        v = spec["dft"].get(key)
        if isinstance(v, str):
            missing.append(f"dft.{key} is text, not a number: {v!r}")
    for i, s in enumerate(spec["species"]):
        if isinstance(s["pseudo"], str) and ("<" in s["pseudo"] or " " in s["pseudo"]):
            missing.append(f"species[{i}].pseudo looks like a placeholder: {s['pseudo']!r}")
    if missing:
        raise SystemExit("spec has unfilled fields, fill them from a cited source:\n  "
                         + "\n  ".join(missing))


def bulk_from_spec(spec):
    """Conventional cell from spacegroup + cellpar + Wyckoff basis."""
    st = spec["structure"]
    symbols = [b["element"] for b in st["basis"]]
    coords = [tuple(float(c) for c in b["coords"]) for b in st["basis"]]
    atoms = crystal(symbols, basis=coords, spacegroup=int(st["spacegroup"]),
                    cellpar=[float(x) for x in st["cellpar"]])
    atoms.set_pbc(True)
    return atoms


def check_magnetism(spec):
    """Per-atom sublattice labels are not implemented here yet; say so."""
    mag = spec.get("magnetism", {}) or {}
    elements = {}
    for s in spec["species"]:
        elements.setdefault(s["element"], []).append(s["label"])
    multi = {el: labs for el, labs in elements.items() if len(labs) > 1}
    if multi and mag.get("ordering", "none") != "none":
        raise SystemExit(
            f"{spec['name']}: element(s) {list(multi)} carry several species labels and "
            f"magnetism.ordering = {mag.get('ordering')!r}. The labelling rule for that "
            "ordering is not written yet (it belongs in the slab builder). Stopping.")


def sha256_of(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("material", help="materials/<name>.yaml")
    p.add_argument("--out-dir", default="outputs/qe/bulk")
    p.add_argument("--calculation", choices=["scf", "vc-relax"], default="vc-relax")
    p.add_argument("--kspacing", type=float, default=None,
                   help="1/Angstrom; overrides dft.kspacing_bulk in the spec")
    p.add_argument("--nspin", type=int, choices=[1, 2], default=None,
                   help="overrides magnetism.nspin in the spec")
    p.add_argument("--cell-dofree", default="all",
                   help="vc-relax: 'all', or e.g. 'ibrav' to keep the lattice type")
    p.add_argument("--press-conv-thr", type=float, default=0.5, help="kbar")
    args = p.parse_args()

    spec = load_material(args.material)
    require_filled(spec)
    check_magnetism(spec)

    atoms = bulk_from_spec(spec)
    kspacing = args.kspacing if args.kspacing is not None else float(spec["dft"]["kspacing_bulk"])
    kpoints = kpoints_from_spacing(atoms, kspacing, slab=False)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    name = spec["name"]
    in_path = out / f"{name}_bulk.in"
    traj_path = out / f"{name}_bulk_start.traj"
    prov_path = out / f"{name}_bulk_provenance.json"

    settings = write_pw_input(atoms, spec, in_path, calculation=args.calculation,
                              prefix=f"{name}_bulk", kpoints=kpoints, nspin=args.nspin,
                              cell_dofree=args.cell_dofree,
                              press_conv_thr=args.press_conv_thr)
    write(str(traj_path), atoms)

    prov = {
        "stage": "bulk_input",
        "material_spec": str(args.material),
        "material_spec_sha256": sha256_of(args.material),
        "structure_source": spec["structure"].get("source"),
        "formula": atoms.get_chemical_formula(),
        "n_atoms": len(atoms),
        "cellpar_start_A_deg": [float(x) for x in atoms.cell.cellpar()],
        "kspacing_invA": kspacing,
        "settings": settings,
        "files": {"input": str(in_path), "start_structure": str(traj_path)},
        "note": "Starting cell is the experimental one in the spec. The relaxed cell is "
                "read from the pw.x output by the slab builder; this spec is not edited.",
    }
    prov_path.write_text(json.dumps(prov, indent=2))

    print(f"[ok] {name}: {len(atoms)} atoms, {atoms.get_chemical_formula()}, "
          f"cell {[round(float(x), 4) for x in atoms.cell.cellpar()[:3]]} A, k-mesh {kpoints}")
    print(f"[ok] wrote {in_path}")
    print(f"[ok] wrote {traj_path}")
    print(f"[ok] wrote {prov_path}")


if __name__ == "__main__":
    main()
