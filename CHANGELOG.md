# Changelog

Format follows Keep a Changelog. Entries say whether a change affects science.

## Unreleased

### Added
- `oxivqe/planner.py`: campaign planner. Fidelity ceiling, shot upper bound and
  cash cost from a dated price snapshot. No effect on existing results.
- `oxivqe/data/`: price snapshot of 3 November 2026 and Garnet retention data of
  30 July 2026.
- `notebooks/IrO2_VQE_Qrisp_Colab6.ipynb`: the VQE and hardware notebook.
- `docs/hardware_ledger.md`: the three hardware and simulator experiments.
- `CITATION.cff`, this changelog.

### Changed
- README retitled OxiVQE. Status table and known gaps added. References to a
  `development` branch and an `outputs/` folder removed.
- `pyproject.toml`: licence corrected to GPL-3.0 to match `LICENSE`, author set,
  quantum packages moved to an optional extra.

### Known issues
- Geometry relaxation runs non-periodic (`scripts/generate_states.py`), which
  produces O-O contacts at the cell edges. No structure on the canonical slab is
  ready for Hamiltonian extraction. Affects science.

## 2026-10-14
- 255bc5d: slab file, slab hash and commit recorded in state metadata.
- 3f262dd: trailing comma removed from `inputs/frozen_optimiser_config.json`.

## 2026-08-17
- e3711f9, 883fa6b, e8b2669: canonical rutile (110) slab, surface-oxygen triage
  gate, H* sites set to 21, 45, 69, 93. Affects science.

## v1.0.0
- First archived release (Zenodo 10.5281/zenodo.19491027).
