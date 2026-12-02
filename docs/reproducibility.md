# Reproducibility guide

## Verified environment

The release checks were executed through Remote Desktop Commander on Windows 11 using:

- Python 3.10.7
- NumPy 2.2.6
- SciPy 1.15.3, including the HiGHS LP solver
- Tectonic 0.17.0 for the manuscript
- PyMuPDF 1.28.2 for PDF rasterization and inspection

Core dependencies are pinned in requirements.txt. Python assertions must remain enabled; the test runner rejects -O. BLAS and OpenMP thread counts are fixed to one by the audit runner to make these small matrix tests predictable.

## Core commands

From a clean checkout or source archive:

    python -m pip install -r requirements.txt
    python tests/run_core_tests.py
    python scripts/check_artifacts.py
    python src/moment_certificate.py

The last command reconstructs the exact rational certificate and writes data/moment_certificate.json. It does not invoke a numerical optimizer.

For a generated environment/test record:

    python scripts/run_audit.py --output audit/test-run.txt

The release procedure also exports the staged Git tree, excluding ignored local files and downloaded papers, and runs the suite in that fresh directory. Its output is recorded in audit/test-run.txt. GitHub Actions runs the same core tests and JSON validation on push.

## What is checked

Exact arithmetic checks include integer graph-basis factorizations for all 64 labelled four-qubit graphs and all 16 resets; 960 rational graph witnesses; finite-group examples in d=3 and d=4; rational W-class active-set block identities for n=2,3,4; Schur/Vandermonde coefficient identities; the GHZ downward-flow obstruction; and the 17/10 polynomial certificate.

Floating-point checks compare independent partial traces, reference-entangled symmetric outputs, arbitrary reference-state bases, Pauli spin-flip identities, the magic-basis Werner–Holevo identity, parity-sector Kraus blocks and moments, joint parity-reference outputs, and LP primal/dual normalization. Their tolerances are specified in the test files.

These tests detect implementation and algebra errors on the stated cases. The universal mathematical statements rest on the written analytic proofs; no Lean or other proof-assistant certification is claimed.

## Build and render the manuscript

Install Tectonic separately and run:

    python scripts/build_paper.py --tectonic tectonic

To render every page for visual review:

    python -m pip install -r requirements-paper.txt
    python scripts/build_paper.py --tectonic tectonic --render

By default the PDF is paper/main.pdf and rendered page images are under tmp/pdf-review/. The checked-in audit/pdf-review.json records final page metrics and the visual-review scope.

## Historical exploratory searches

Historical records are anchored to commit 583682b and described individually in data/README.md. Large searches are not part of the default test suite. They can take minutes or longer and do not establish a theorem.

Representative commands (consult each script's --help for seeds and output behavior):

    python src/random_sweep.py --samples 50000
    python src/random_sweep_proper_subsets.py --samples 50000
    python src/marginal_hamiltonian_sweep.py --samples 10000
    python src/dual_witness_stress.py --samples 3000
    python src/search_general_weights.py --starts 64 --maxiter 80 --seed 20261223

The 30,000-trial marginal-Hamiltonian raw output no longer exists; its summary is not a reproducible raw dataset. The enhanced 10,000-trial script records multiple diagnostics. The triple-layer scheduler was corrected in v0.2.0, so reproducing its old sampler requires the historical commit. Do not combine the 30,000 and 10,000 records as independent samples.
