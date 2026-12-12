# Notebooks

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sapphire10-k/IrOx_VQE/blob/main/notebooks/IrO2_VQE_Qrisp_Colab6.ipynb)

`IrO2_VQE_Qrisp_Colab6.ipynb` is the working notebook behind the hardware results in
[`docs/hardware_ledger.md`](../docs/hardware_ledger.md) and the poster "Measuring the Depth Wall,
Then Moving It" (LHC Quantum Computing Workshop, Valencia, September 2026).

It is a record of work as it was done, not yet a packaged module. Turning its
stages into tested modules is part of the roadmap.

## What is in it

| Cells | Stage | Runs on |
|---|---|---|
| Steps 1 to 8 | Hamiltonian loader with the Hartree-Fock gate, hardware-efficient ansatz, VQE with Qrisp on the statevector simulator | Simulator |
| Pair-Givens and ADAPT-style sections | Particle-number-preserving ansatz | Simulator |
| T5 | Shot-noise resolution at the O47 site | Simulator |
| First IQM hardware execution, T6 | Direct 14-qubit attempt and its analysis | IQM Garnet |
| Stages 1 to 3 | Paired (seniority-zero) 7-qubit Hamiltonian, validation gates, measurement plan and credits ledger | Local, free |
| Stages 4a and 4b | Hardware probe, then gated batches | IQM Garnet |
| Stages 5 and 5b | Analysis from checkpointed raw counts, readout mitigation | Local, free |
| Stretch 1 to 4 | Depth scaling at three times the gate count, and a two-point zero-noise extrapolation marked exploratory | IQM Garnet, then local |

## Before you run it

- Hardware cells need an IQM token. The notebook reads it from Colab Secrets, an
  environment variable or a hidden prompt, and never stores it. The runs recorded
  here used IQM Resonance.
- Every hardware cell prints a job ledger and waits for you to type GO. Nothing is
  submitted without that.
- The Hamiltonian file (`qubit_hamiltonian_jw_o47_manual.json`) and the integrals
  file (`fermionic_active_space.npz`) come from the classical stages of this
  repository. They are not stored in Git.
- Outputs of the install, upload and archive cells were removed from this copy.
  All other outputs are as produced on 30 July 2026.

## Known loose ends

- Two cells install CUDA-Q and download a course archive. They are unrelated to
  the campaign and can be skipped.
- Package versions are not pinned inside the notebook.
- The raw count checkpoints are not yet in the repository. Until they are, the
  numbers in `oxivqe/data/calibration_garnet_2026-07-30.json` are transcribed
  from this notebook's printed output.
