[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19491027.svg)](https://zenodo.org/doi/10.5281/zenodo.19491027)
[![CI](https://github.com/sapphire10-k/IrOx_VQE/actions/workflows/python-package-conda.yml/badge.svg)](https://github.com/sapphire10-k/IrOx_VQE/actions/workflows/python-package-conda.yml)

# OxiVQE

OxiVQE is an open-source, reproducible workflow that takes an Iridium Oxide (IrO₂)
electrocatalyst surface with an adsorbate to a qubit Hamiltonian, and carries with it
the record of a real hardware campaign on that Hamiltonian: the notebook, the cost in
credits, and the error that remained. A small planner checks whether a circuit can
survive on a device, and what the run will cost, before any credits are spent.

The classical stages build, analyse and reduce atomistic models of IrO₂ surfaces using
the Atomic Simulation Environment (ASE).

## Status

| Part | State |
|---|---|
| Slab construction, canonical rutile (110) slab, surface-oxygen triage gate | Runs. Gate-checked |
| Geometry relaxation | Runs, but non-periodic. Known defect, see Known gaps |
| Cluster extraction, active space, fermionic and qubit Hamiltonian export, exact diagonalisation | Runs as GitHub Actions workflows |
| VQE and hardware campaign | In `notebooks/`, as run on 30 July 2026. Not yet packaged as modules |
| Campaign planner (`oxivqe/planner.py`) | First version, tested against the recorded campaigns |
| Hematite, as the test of generality | Not started |

Hardware results are in [`docs/hardware_ledger.md`](docs/hardware_ledger.md).

The project is designed to support comparative surface science studies, hypothesis
generation for operando experiments (e.g. AP-XPS / AP-XAS), and model reduction for
hybrid classical–quantum simulation workflows.

While the current focus is IrO₂ and hydrogen adsorption intermediates, the workflow is
deliberately modular and extensible to other materials systems and physics-driven
comparative studies.

---

## Preprint

**A Reproducible Workflow for Extracting Quantum Hamiltonians from Surface-Adsorbate Models**  
M. Malhotra, N. Ramarapu, F. Rinaldi. Preprint, 2026. The manuscript is being rewritten.

Preprint (version 2): <https://www.researchsquare.com/article/rs-9495573/v2>  
Code archive DOI: <https://doi.org/10.5281/zenodo.19491027>

---

## Scientific Scope

The workflow supports:

- Automated generation of IrO₂ slab models and adsorption configurations
- Geometry optimisation using semi-empirical and first-principles backends
- Systematic comparison of surface-bound intermediates across sites and coverages
- Extraction of chemically meaningful active subspaces
- Reduction of *ab initio* Hamiltonians for downstream classical and quantum simulations
- Benchmarking and validation against experimental observables

The pipeline is intended to bridge atomistic simulation, reduced-order modelling,
and emerging quantum algorithms in a single reproducible framework.

---

## Repository Layout

```text
.
├── scripts/      # Slab construction, adsorption-site generation,
│                 # optimisation, Hamiltonian construction, analysis
│
├── inputs/       # Reference structures, slab definitions,
│                 # workflow configuration files
│
├── examples/     # End-to-end example workflows
│
├── notebooks/    # VQE and hardware campaign notebook
│
├── oxivqe/       # Campaign planner and its dated data files
│
├── docs/         # Hardware ledger, integration plans
│
├── tests/        # Automated validation tests
│
└── README.md
```

### Directory Details

#### `scripts/`

Python scripts for:

- Slab construction
- Adsorption-site generation
- Geometry optimisation
- Active-space extraction
- Hamiltonian construction
- Analysis and post-processing

#### `inputs/`

Reference structures, slab definitions, and configuration files used by the workflow.

#### `examples/`

Self-contained example workflows demonstrating full end-to-end execution of the
pipeline for specific surface states and adsorbates.

#### `notebooks/`

The Qrisp VQE notebook and the IQM Garnet campaign, with its printed results.
See [`notebooks/README.md`](notebooks/README.md).

#### `oxivqe/`

The campaign planner. Generated structures and Hamiltonians are not stored in Git.

#### `tests/`

Automated tests executed locally and via GitHub Actions to validate core workflow
components and maintain reproducibility.

---

## Installation

### Requirements

Recommended environment:

- Python 3.10+
- Linux or macOS
- Git
- Bash shell

Core Python packages:

- ase
- numpy
- scipy
- matplotlib
- pandas

Optional external software depending on workflow stage:

- Quantum ESPRESSO
- xTB
- PySCF
- Qrisp
- Qiskit

---

### Clone the Repository

```bash
git clone https://github.com/sapphire10-k/IrOx_VQE
cd IrOx_VQE
```

---

### Create a Local Environment

Using conda:

```bash
conda env create -f environment.yml
```

Or with pip:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e .
```

---

## Running Locally

An end-to-end example of the IrO₂ H* adsorption workflow is provided in:

```text
examples/iro2_h_star_o69/
```

This example executes the full workflow via a shell script that orchestrates
the individual Python stages in the correct order.

### Run the Workflow

```bash
cd examples/iro2_h_star_o69
bash run_all.sh
```

---

## Workflow Orchestration Philosophy

The workflow is intentionally **not** driven by a single monolithic Python script.

Instead, `run_all.sh` acts as a lightweight orchestration layer that:

- Executes each workflow stage explicitly
- Preserves intermediate outputs for inspection and debugging
- Makes execution order transparent and reproducible
- Allows individual stages to be rerun independently
- Enables substitution of methods or backends without modifying core scripts

This design reflects the exploratory and comparative nature of atomistic
surface-science workflows.

Users extending the workflow to new surface states, adsorbates, or materials systems
are encouraged to copy and adapt the example `run_all.sh` scripts rather than invoking
internal scripts individually.

---

## Manual Workflow Design

The repository intentionally preserves a semi-manual workflow structure.

Rather than hiding all execution logic behind opaque automation layers, the project
prioritises:

- Transparency of simulation stages
- Inspectability of intermediate artefacts
- Explicit execution order
- Ease of debugging
- Scientific reproducibility
- Flexible substitution of computational methods

This approach is particularly valuable for:

- Comparative surface studies
- Active-space experimentation
- Benchmark generation
- Exploratory adsorption analysis
- Hybrid classical–quantum workflows

Intermediate files are considered scientifically meaningful outputs rather than
temporary artefacts.

---

## Continuous Integration and Cloud Workflows

The repository runs nine GitHub Actions workflows. Alongside CI (tests on every
push and pull request), the scientific stages themselves run as manually
triggered, reproducible cloud jobs: quantum cluster extraction, fermionic and
qubit Hamiltonian export, exact diagonalisation from an exported Hamiltonian,
xTB orbital analysis on extracted clusters, QE input generation, and the
canonical end-to-end example (`run_all.sh`).

Run tests locally:

```bash
pytest tests/
```

CI validation is intended to ensure workflow stability while preserving the
modular and exploratory nature of the repository.

---

## Run Triage

Every geometry optimisation in this pipeline is characterised by `scripts/triage_runs.py` before its result is allowed anywhere near the ML dataset. The script walks a directory of run folders, parses the artefacts the optimisation stage actually produces (the ASE optimiser text log, the results and metadata JSON files, and the trajectory files), and emits a per job metadata record plus one summary CSV across all jobs. Each record carries the versions in play, the optimiser settings, wall time recovered from the log timestamps, the final force state including which atom carries the worst force, a summary of the constraint mask so that inconsistent fixed layers are visible across the whole batch, and a full account of what the adsorbate did between the first and last frame.

Jobs are sorted into bins by three signals read together: the shape of the force curve over the final optimiser steps, the identity of the worst force atom, and the geometry difference between initial and final frames. A run still descending when it hit the step ceiling is binned RESTART_MORE_STEPS and restarts from its last trajectory frame, never from scratch. A run oscillating without progress is binned RESTART_FIRE, on the reading that a soft adsorbate mode is defeating BFGS and FIRE will handle it better. A hydrogen that settled on a different site than intended is binned RELABEL_SITE: the final site becomes the ML label while the intended site is preserved verbatim in the record, because those sites were chosen deliberately and the intent must never be silently rewritten. A hydrogen that left the surface, or a surface that reconstructed under spiky forces, is binned DISCARD_PHYSICAL. And a worst force living on a deep slab atom that should have been frozen is binned SETUP_ERROR, loudly, since that is a constraint problem no optimiser choice can repair. Electronic convergence warnings from xTB, where output is available to grep, ride alongside whichever bin applies as an SCF_FAIL annotation, because their fix is electronic rather than a different optimiser.

All runs are executed against a single frozen configuration, `inputs/frozen_optimiser_config.json`, which pins the xtb version, GFN level, optimiser, force target, step ceiling, charge and multiplicity handling, and the constraint definition. The triage script hashes this file into every record it writes, so any record can be traced to the exact settings that produced it and scatter from drifting settings cannot recur unnoticed.

The repository stores no outputs in Git, and the triage tool respects that principle: its outputs are written to a path the user supplies outside the repository. Anyone cloning this project regenerates their own dataset, but the instrument that characterises any such dataset, and the frozen settings that produced it, travel with the code. Outputs stay out of the repository; the means of judging them is in it.

## Reproducibility and Development Status

Initial IrO₂ slab construction and baseline relaxation were performed using
Quantum ESPRESSO prior to ASE-based automation and analysis.

The workflow is under active development.

Versioned releases tag reproducible states. Changes are recorded in
[`CHANGELOG.md`](CHANGELOG.md).

---

## Campaign planner

```bash
python -m oxivqe.planner --tasks 8 --shots 27136 --routed-cz 30 44 --logical-cz 24 --calibration
```

prints the cash cost of that workload on each device in the price snapshot, the
fidelity ceiling for the gate count, and the measured retention of every circuit in
the recorded campaign beside its ceiling. Prices are a dated snapshot with source
links, not live data. The ceiling is an upper limit and never a prediction.

---

## Known gaps

These are the open problems, stated plainly.

- Relaxation ignores periodicity, so optimised structures form O-O contacts at the
  cell edges. No structure on the canonical slab is ready for Hamiltonian extraction,
  and the preprint Hamiltonians sit on the earlier geometry.
- The 14-qubit Hamiltonian does not survive on current hardware. Energies exist for
  the 7-qubit paired form only, with 186.1 mHa of error left after mitigation.
- The VQE and hardware stages live in a notebook, not in tested modules.
- Raw count checkpoints of the campaign are not yet in the repository.
- The planner's routed gate counts are typed in, not computed from the device layout.
- Zero-noise extrapolation was run once and is exploratory. It is not yet connected to Mitiq.
- No second material. Hematite is planned.

---

## Citation

If you use this workflow, please cite:

```bibtex
@misc{malhotra2026iro2,
  author       = {Malhotra, M. and Ramarapu, N. and Rinaldi, F.},
  title        = {A Reproducible Workflow for Extracting Quantum Hamiltonians from Surface-Adsorbate Models},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.19491027},
  url          = {https://doi.org/10.5281/zenodo.19491027}
}
```


---

## License

GPL-3.0. See [LICENSE](LICENSE).

---

## Acknowledgements

This work integrates concepts from:

- Surface science and heterogeneous catalysis
- Electronic-structure theory
- Reduced-order modelling
- Quantum simulation workflows
- Reproducible computational science
