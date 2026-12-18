# Hardware ledger

Three separate experiments. Their numbers are never quoted as one result.

| | A. Simulator diagnostic | B. Paired energy campaign | C. Direct 14-qubit run |
|---|---|---|---|
| Where | Simulator | IQM Garnet, through IQM Resonance | IQM Garnet |
| When | July 2026 | 30 July 2026 (dated by job id) | 30 July 2026 |
| Circuit | Bare Hartree-Fock preparation, O47, 14 qubits | Frozen pair-Givens state in the seniority-zero mapping, 7 qubits | 14-qubit circuits, about 418 routed CZ |
| Size | 4,096 shots | 5 jobs, 47,616 shots, 9.0 credits, depth scaling included | 190 of 1,119 circuits run, 238 of 500 credits used |
| Outcome | Particle-number post-selection keeps 80.3% of shots and takes the error rate from 20.14% to 0.52% | See below | Maximally mixed output. Halted |

Experiment A is a simulator result. It must not be described as hardware.

## B. Paired energy campaign

Reference energies for the O47 site, in hartree: exact -1950.7775414, pair-Givens
target -1950.7766500, Hartree-Fock -1950.7750511. The paired Hamiltonian is the
seniority-zero restriction of the 14-qubit operator (71 terms). Its ground energy
bounds the pair-Givens energy from below and is not the full ground state.

| Quantity | Value |
|---|---|
| Routed two-qubit gates | 30 to 44 (24 before routing) |
| Raw energy error against exact | +651.5 mHa |
| After pair-number post-selection | +199.8 mHa (451.7 mHa recovered) |
| After readout inversion as well | +186.1 mHa |
| Shots kept by post-selection | 43.4% in the Z setting, 34.0% at worst |
| Energy campaign alone | 27,136 shots, 5.5 credits |

The 186.1 mHa that remains is displacement inside the correct particle-number
sector during a circuit of about 40 CZ. Measurement-side mitigation cannot remove
it. It is the measured case for error correction.

### Depth scaling

The same eight circuits were folded to three times the gate count.

| | Scale 1 | Scale 3 |
|---|---|---|
| Routed two-qubit gates | 30 to 44 | 78 to 92 |
| Post-selected energy error | +199.8 mHa | +636.7 mHa |
| Shots kept, worst setting | 34.0% | 27.0% |

The error ratio is 3.20, where 3.00 would be perfectly linear. A two-point linear
extrapolation to zero noise gives -18.7 mHa against exact. That figure is
exploratory: the extrapolation is not variational and any curvature lands
directly in the result.

Per-circuit retention beside the fidelity ceiling is printed by
`python -m oxivqe.planner --tasks 8 --shots 27136 --routed-cz 30 44 --calibration`.

## C. What the halted run teaches

At 99.5% median two-qubit fidelity, 418 routed CZ gives a fidelity ceiling of
about 0.12. A check that takes a second would have stopped a run that used 238
credits. That check is now the first step of the planner.

## Sources

Numbers for B come from the printed output of
`notebooks/IrO2_VQE_Qrisp_Colab6.ipynb` and from the poster analysis, which
regenerates every number from the raw count checkpoints. Job ids: 019fb209,
019fb232, 019fb233, 019fb254, 019fb259. IQM credits were granted on merit.
