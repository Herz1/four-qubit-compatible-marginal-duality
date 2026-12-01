# Four-qubit compatible-marginal spin alignment: exact duality and partial results

**Status:** public research note in progress. The full arbitrary-weight n=4 conjecture is not solved here.

This repository studies the compatible-marginal refinement of spin-alignment majorization for four qubits with maximally mixed reference Q=I/2. The weight vector ranges over all 16 subsets of [4].

## Main mathematical result in this note

For fixed global state rho, rank-k projector P, and subset I, define
d_I = tr(P_I rho_I), where P_I is the partial trace of P over I^c.

The original inequality for every weight vector mu is equivalent to the feasibility of a 16-variable LP:
- 0 <= z_x <= 1;
- sum_x z_x = k;
- sum over x with I contained in the zero positions of x, z_x >= d_I for every nonempty I.

This is an exact minimax / hypersimplex reformulation, not a relaxation. Its LP dual yields an equivalent operator inequality:
K_k(M_y(rho)) <= k + C(y),
where
M_y(rho) = sum_A y_A (rho_{A^c} tensor I_A),
C(y) = sum_J (sum_{A superset J} y_A - 1)_+,
for all y_A >= 0 and all k=1,...,15.

See paper/manuscript.md and docs/dual-game.md.

## Proved partial cases

1. The k=1 and k=15 Ky Fan inequalities hold in every dimension, for arbitrary weights and mixed global states.
2. Full majorization holds when the weight support consists of pairwise disjoint nonempty subsets.

These results do not settle overlapping arbitrary weights.

## Computational audit

The repository includes reproducible finite searches:
- 50,000 random full nonempty-subset weight/state cases;
- 50,000 random proper-nonempty-subset cases;
- 30,000 marginal-Hamiltonian samples;
- 3,000 direct dual-witness LP instances;
- 480 alternating LP/eigenvector seesaw starts;
- 2,000 direct states plus 200 seesaw starts for the permutation-invariant triple-layer scalar inequality.

No counterexample to the target conjecture was found. These are floating-point numerical experiments, not proofs.

## Prior-art boundary

The repository explicitly accounts for:
- Song–Chen's counterexample to the unrestricted strong conjecture and their three-qubit compatible-marginal result;
- Zhang's June 2026 n=4 uniform-weight note;
- Alhejji's two-summand LP theorem and the later counterexample to a naive three-or-more-summand extension;
- Steve11ex's public working note on the all-subset three-qubit case, the uniform n=4 pair layer, and the permutation-invariant n=4 triple-layer reduction.

The full non-permutation-invariant 16-weight n=4 problem remains open in this project. No novelty or peer-review claim is made for the previously established cases. See docs/literature-review.md and docs/prior-art-audit.md.

## Reproduce

Requirements: Python 3.11+, NumPy, SciPy.

    python -m pip install -r requirements.txt
    python tests/run_core_tests.py

The recorded successful run is audit/test-run.txt (14 tests). Additional experiments and fixed seeds are documented in docs/reproducibility.md.

## Repository and manuscript

Public repository: https://github.com/Herz1/four-qubit-compatible-marginal-duality

Main research note: paper/manuscript.md

This is a work in progress, not a complete proof of the general conjecture and not a refereed publication.
3. Full majorization for fully separable global states; pure product inputs have exactly the aligned target spectrum.
