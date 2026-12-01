# Reproducibility guide

## Environment

- Windows 11
- Python 3.11
- NumPy 2.2.6
- SciPy with HiGHS LP solver
- Core dependency file: requirements.txt

## Core regression suite

From the repository root:

    python tests/run_core_tests.py

Expected final line:

    ALL CORE TESTS PASSED

A recorded successful run is included in audit/test-run.txt. The 14-test suite includes direct comparison of all 16 marginal-reset superoperators against explicit partial traces, target-spectrum checks, complementary Schmidt-spectrum checks, primal/dual LP consistency, the local-swap Walsh transform, the disjoint-support theorem, the k=1 / k=15 endpoint inequalities, and fully separable-state cases.

## Main numerical experiments

- src/random_sweep.py --samples 50000
  Random pure states and arbitrary weights on all 15 nonempty subsets.
- src/random_sweep_proper_subsets.py --samples 50000
  Random pure states and weights on masks 1 through 14.
- src/marginal_hamiltonian_sweep.py --samples 30000
  Direct sampling of the equivalent marginal-Hamiltonian operator inequality.
- src/dual_witness_stress.py --samples 3000
  Direct feasibility stress test of the 16-variable witness LP.
- src/search_general_weights.py --starts 32 --maxiter 60 --seed 20261220
  Alternating fixed-projector max-min LP and top-eigenvector update; heuristic, not a proof.
- src/ideal_cut_sweep.py --samples 1000
  Diagnostic audit of the stronger downward-flow sufficient condition.

All scripts use fixed seeds. Results are written to data/ and console logs were retained under tmp/ locally. These are exploratory numerical results, not proofs.

## Exact mathematical content

The equivalences and theorem proofs are in paper/manuscript.md and docs/. The source code implements finite-dimensional LPs using floating-point HiGHS; no floating-point solver output is presented as an exact rational proof.
