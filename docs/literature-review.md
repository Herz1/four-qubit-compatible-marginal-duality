# Literature review and novelty ledger

Last checked: 2026-12-01. This is a scoped search, not a claim that every unpublished result has been found.

1. Z. Song and L. Chen, *A counterexample to the strong spin alignment conjecture*, arXiv:2603.25410 (27 Mar 2026), https://arxiv.org/abs/2603.25410.
   - Refutes the unrestricted strong spin-alignment majorization statement with a three-qubit counterexample.
   - Introduces the compatible-marginal refinement (Conjecture 2).
   - Proves n=3 for the maximally mixed reference with weights supported on two-element subsets.

2. M. A. Alhejji, *Refining Ky Fan's majorization relation with linear programming*, arXiv:2410.18254v3 (16 Jun 2025), Annales Henri Poincare (2025), https://arxiv.org/abs/2410.18254.
   - Theorem 3.2 gives a finite LP upper bound for the Ky Fan sum of two Hermitian summands using their spectral flags and alignment terms.

3. Y. Zhang, *Song–Chen Conjecture 2 at n=4: a proof for uniform weights* (20 Jun 2026), https://yuxuanzhang1995.github.io/agentic-research/songchen-n4/.
   - Claims a proof of the n=4, Q=I/2 uniform-weight case over all subsets, using an exact rational enumeration of 17 vertices.
   - Reduces the arbitrary-weight case to a finite LP and states that the remaining step is a minimum over three matching-groupings.
   - Reports about 120k structured nonuniform configurations and differential-evolution searches with no violation; labels this evidence, not proof.
   - AI-agent-produced and not refereed. Its uniform result is prior art and is not claimed as new here.

4. M. A. Alhejji and C. Kelson-Packer, *A majorization relation for a sum of two tensor products of positive semidefinite operators*, arXiv:2607.07913v1 (10 Jul 2026), https://arxiv.org/abs/2607.07913.
   - Extends two-product majorization to tensor products with an arbitrary number of factors.
   - Gives a counterexample to the naive extension from two summands to three or more summands with at least three tensor factors.

5. M. A. Alhejji and E. Knill, *Towards a resolution of the spin alignment problem*, arXiv:2307.06894v3 (5 Mar 2024), https://arxiv.org/abs/2307.06894.
   - Establishes related alignment-order results and restricted cases, including classical tuples and support-size-two cases under stated assumptions.

6. D. A. Mazziotti, *Solution of the Qubit Marginal Problem from Fermionic Representability*, arXiv:2611.18503v1 (13 Nov 2026), https://arxiv.org/abs/2611.18503.
   - Shows that compatible p-qubit marginals are an exposed face of fermionic N-representable p-RDMs under a one-fermion/two-orbital encoding.
   - This is not a solution of the spin-alignment inequality; it is a potentially useful exact representability / SDP toolkit.

## Citation audit and scope

The June note's problem statement says mu is a weight on subsets; the n=3 result it cites is only for weights supported on two-subsets. Its n=4 uniform result is over all subsets. The current project targets all 16 weights.

The June note cites its LP bound as [2, Thm. 3.2], while its reference [2] is Alhejji–Knill (2024). The explicit LP Theorem 3.2 is in Alhejji (2025), *Refining Ky Fan's Majorization Relation with Linear Programming*. This appears to be a citation mismatch in the note; this project uses the 2025 primary source for the LP theorem and the 2024 paper for its stated restricted alignment results.

No claim is made that the arbitrary-weight n=4 conjecture has been solved. A correct proof or certified counterexample beyond the known uniform case is required for a substantive success.


7. Steve11ex, *Compatible-marginal spin alignment on three qubits and the uniform pair layer on four qubits*, public working note and Lean 4 artifacts (accessed 2 Dec 2026), https://github.com/Steve11ex/compatible-spin-alignment.
   - Theorem 1 claims all subset distributions for n=3 and arbitrary single-qubit Q.
   - Theorem 2 claims the n=4 uniform two-body-pair distribution for arbitrary Q.
   - For permutation-invariant four-qubit subset distributions, reduces the remaining assertion to tr(W-I)_+<=3 for the three-body marginal sum W; proves the bound for biseparable states and for pure states with sum of squared one-qubit Bloch lengths <=4/5.
   - The repository explicitly states that the master theorems are written in the paper but not yet end-to-end Lean proofs. Its Lean audit covers 33 proved supporting declarations with zero sorry and only standard axioms.
   - AI-assisted, unrefereed working note. These results are prior art and are not claimed here.

## Updated novelty boundary

The present target remains the full non-permutation-invariant 16-weight n=4, Q=I/2 conjecture. In particular, do not claim the all-weight n=3 result, the uniform n=4 pair layer for arbitrary Q, or the permutation-invariant n=4 reduction/partial bounds as new. The 16-variable fractional-cover LP and the marginal-Hamiltonian reformulation are presented as independent exact reformulations, not as a proof of the full conjecture.
