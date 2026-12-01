# Compatible-marginal majorization at four qubits: arbitrary subset weights

Status: research in progress. This project is independent of the previous Markov-ring spectral-boundary project.

## Target

Investigate Song–Chen Conjecture 2 at n=4 and maximally mixed reference Q=I/2, with an arbitrary probability vector mu on all 16 subsets of [4].

For a four-qubit state rho, let rho_I=Tr_{I^c}(rho). Define
H_mu(rho)=sum_{I subset [4]} mu_I rho_I tensor (I/2)^{tensor I^c},
T_mu=sum_{I subset [4]} mu_I |0><0|^{tensor I} tensor (I/2)^{tensor I^c}.
The tensor factors are placed in their original qubit positions. The target is
lambda(H_mu(rho)) majorized by lambda(T_mu), for every rho and every mu in the 15-simplex.

Song–Chen prove the n=3 maximally mixed-reference case for weights supported on two-element subsets. A June 2026 research note claims the n=4 uniform-weight case for all subsets using an exact rational 17-vertex enumeration, and reduces arbitrary weights to a finite LP whose remaining analytic step is a minimum over three matching-groupings. The note explicitly says the general-weight case remains open.

## Novelty boundaries

- The unrestricted strong spin-alignment conjecture is false; do not claim it.
- Do not claim Song–Chen's n=3 two-body result.
- Do not claim the n=4 uniform-weight result in the June 2026 note.
- The target is the full 16-weight n=4 problem, not merely the six two-body weights.
- The July 2026 Alhejji–Kelson-Packer paper rules out a naive extension of the two-summand theorem to three or more summands. The matching structure and compatibility constraints must be used.

## Work plan

1. Reconstruct the exact all-subset problem and the LP theorem, including source conventions.
2. Independently reproduce the uniform-weight 17-vertex enumeration in rational arithmetic.
3. Reconstruct the three matching-groupings and verify the LP upper bound and target exactness.
4. Prove the minimum-over-matchings inequality for all pure four-qubit states and all 16 weights, or find a counterexample with an exact certificate.
5. Investigate the 2026 qubit-marginal / fermionic representability characterization as a route to exact compatibility constraints.
6. If the full problem remains open, prove the strongest nontrivial new partial theorem and state the obstruction precisely.
7. Produce a paper, source code, data, tests, reproducibility instructions, and a new public GitHub repository.

## Verification policy

All exact claims must be reproducible with rational arithmetic. Floating-point/SDP results are leads only unless accompanied by a rational primal/dual certificate. The final manuscript distinguishes proved statements, computational evidence, and open gaps. External peer review is not implied.


## Exact dual reformulation

For fixed pure state rho, rank-k projector P, and nonempty subset I, define d_I=tr(P_I rho_I), where P_I is the partial trace of P over I^c. The arbitrary-weight majorization inequality is equivalent to finding z in [0,1]^16 with sum_x z_x=k and
sum_{x: I subset Z(x)} z_x >= d_I for every nonempty I.

This is a 16-variable LP, not a relaxation. A feasible z is a dual certificate valid simultaneously for all 16 weights. The remaining research problem is to prove this LP is feasible for every pure rho, every rank-k projector P, and every k, or find a certified infeasible instance.


## Equivalent operator inequality

The exact cover dual further reduces the universal claim to one operator bound. For y_A>=0 define
M_y(rho)=sum_A y_A (rho_{A^c} tensor I_A),
P(y)=sum_J (sum_{A superset J} y_A - 1)_+.
Then the conjecture is equivalent to
K_k(M_y(rho)) <= k + P(y)
for every pure four-qubit rho, every y>=0, and every 1<=k<=15. A violation yields a top-k projector P and, by LP duality, a concrete counterexample weight vector. See docs/marginal-hamiltonian-reduction.md.


## Current results (2026-12-02)

The project has a research-note draft at paper/manuscript.md. The full arbitrary-weight conjecture remains open here; the draft does not claim a breakthrough or a complete proof.

Proved partial cases:
- K_1 and K_15 inequalities in every dimension, for arbitrary weights and mixed global states.
- Full majorization when the weight support consists of pairwise disjoint nonempty subsets.

Exact reformulations:
- The 16-variable fractional-cover witness LP in docs/dual-game.md.
- The equivalent marginal-Hamiltonian Ky Fan inequality in docs/marginal-hamiltonian-reduction.md.
- A local-swap / Boolean-lattice representation in docs/mobius-swap-connection.md.

Verified computational audit:
- 50,000 random full nonempty-subset cases: maximum positive Ky Fan gap 1.31e-15.
- 50,000 random proper-nonempty-subset cases: maximum positive gap 6.49e-16.
- 30,000 marginal-Hamiltonian samples: maximum positive numerical residual 2.84e-14.
- 3,000 direct dual-witness LP instances: no infeasible sample.
- 480 alternating LP/eigenvector seesaw starts across all Ky Fan indices: largest signed gap 2.55e-15 (heuristic only).
- 12 core regression tests pass; see audit/test-run.txt.

These are numerical checks, not proofs. The raw Möbius coefficients can be negative or exceed one, and a naive downward-flow construction is not universal. The exact minimum-over-three-matchings grouping from the June 2026 note has not been reconstructed with confidence.

## Reproduce

From this directory on Windows:

    python tests/run_core_tests.py

Core dependencies: NumPy and SciPy. The scripts use fixed random seeds and write their summaries under data/ and tmp/.

## Publication status

This public repository is a work-in-progress research note: https://github.com/Herz1/four-qubit-compatible-marginal-duality. The manuscript is not refereed, and the main conjecture remains unresolved.


## Additional prior-art audit

A further public AI-assisted working note by Steve11ex proves the all-subset three-qubit case and the n=4 uniform pair layer for arbitrary Q, and reduces the permutation-invariant n=4 case to tr(W-I)_+<=3 with partial bounds. See docs/prior-art-audit.md. The present project targets the remaining non-permutation-invariant 16-weight n=4 problem; it does not claim those earlier results.
