# Pipeline rebuild log

Dated entries, newest at the bottom. Decisions are Manisha's; code is written by Claude as paste-in files and committed by Manisha from the GitHub browser editor. Checks run in the manual workflow `material-spec-check.yml`.

## 2026-12-18

- Decided: rebuild the geometry pipeline from a DFT-relaxed bulk, symmetric slab, Quantum ESPRESSO as engine of record. Non-periodic xTB path to be retired once a relaxed slab exists.
- Decided: material specs (`materials/<name>.yaml`) hold everything that is a fact about the oxide; scripts hold nothing material-specific. Pseudopotential manifest folded into the species block.
- Added `scripts/qe_inputs.py` (spec-driven pw.x writer, species labels, optional HUBBARD card), `scripts/make_bulk_input.py`, `materials/iro2.yaml`, `materials/ruo2.yaml`, `materials/fe2o3.yaml`.
- Sources: IrO2 and RuO2 cells from Bolzan et al. 1997 (Acta Cryst. B53, 373; COD 1000058 for RuO2). Fe2O3 cell from Finger and Hazen 1980 (J. Appl. Phys. 51, 5362; COD 9015964). Pseudopotentials SSSP Precision 1.3.0 PBE; cutoffs are the maximum over species present (IrO2 and RuO2 80/640 Ry from O; Fe2O3 90/1080 from Fe).
- Decided: nspin 1 for the first bulk runs (the literature review suggested spin-polarised; revisit after the bulk result).
- Fixed: `optimization_iro2_3.py` keymap dropped initial energy and fmax.
- Workflow: `material-spec-check.yml`, manual, input `materials`. iro2 and ruo2 write inputs; fe2o3 stops at the magnetism check by design (Fe1/Fe2 labelling rule not written).

## 2026-12-21

- Added `scripts/build_symmetric_slab.py`. First run failed: ASE `surface(periodic=True)` is only periodic-valid for an even number of rutile(110) planes (repeat along [110] is two planes, a*sqrt2 = 6.36 A). Fix: build L+1 planes, roll to the canonical both-face cut, trim the bottom plane with its oxygens, scan default 192.
- Decided: symmetric means mirror-symmetric about a central metal plane (odd planes); central trilayer frozen; both faces free; no dipole correction. Thickness test at L = 5, 7, 9.
- Workflow slab step passes: L5 120 atoms, L7 168, L9 216; 24 frozen each; mirror deviation 0.0000 A; Ir plane spacing 3.181 A; k-mesh 3x6x1 at 0.17 1/A.
- Decided: `vacuum_A: 7.5` per side (15 A between images), down from 15.0 per side.
- Parked: pymatgen for the structure layer. Revisit with the hematite termination.
- Pending (Manisha): HPC bulk vc-relax of IrO2; record QE version, module, cores, wall time, final a and c, pressure, BFGS steps here.

### HPC record
- Cluster: Imperial RCS (CX3 phase 2), login node login-bi, PBS Pro, run tree in $EPHEMERAL/iro2_rebuild/, venv ~/venv/irox on SciPy-bundle.
- QE: PWSCF v7.5, module <from bulk.pbs line 8>.
- 2026-12-21 bulk vc-relax IrO2, job 2738xx (second submission; 273814 failed on an unsubstituted module placeholder). select=1:ncpus=16:mpiprocs=16:mem=32gb, -nk 4, walltime requested 2 h, used 466 s. bfgs converged in 5 steps, 6 scf cycles plus final. Final cell a = 4.5243 A (+0.58% vs Bolzan 4.4983), c = 3.1792 A (+0.79% vs 3.1544), V = 65.08 A^3 (+1.95%). Final-basis pressure 1.40 kbar. nspin 1, PBE, 80/640 Ry, 10x10x14 mesh. Fermi energy 15.57 eV. u = 0.3084 (Bolzan 0.3058); Ir-O 1.974 and 2.010 A; rutile symmetry preserved.
- Dry check on the login node before submission: pseudopotentials read, 86 electrons, cutoffs confirmed; "ibrav=0 with symmetry is DISCOURAGED" warning noted, harmless for bulk.
