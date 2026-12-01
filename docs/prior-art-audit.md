# Prior-art audit: Steve11ex/compatible-spin-alignment

Checked 2 December 2026. Public repository:
https://github.com/Steve11ex/compatible-spin-alignment

Paper title: *Compatible-marginal spin alignment on three qubits and the uniform pair layer on four qubits*.

## Claims in the public working note

- Theorem 1: all subset distributions on three qubits, arbitrary single-qubit reference Q.
- Theorem 2: four qubits, uniform measure on the six two-element subsets, arbitrary Q. The aligned spectrum is stated explicitly.
- For permutation-invariant subset distributions on four qubits, the remaining assertion is reduced to the scalar positive-part trace inequality tr(W-I)_+ <= 3 for the three-body marginal sum W.
- The note proves this scalar bound for biseparable states and for pure states satisfying sum_i ||r_i||^2 <= 4/5, where r_i are the one-qubit Bloch vectors.
- The public README states that the two master theorems are written in the paper but are not yet end-to-end Lean proofs. It reports 33 supporting Lean theorem declarations audited with zero sorry and only the standard Lean axioms.

## Relevance to the present project

These results are prior art and are not claimed here:
1. arbitrary-weight n=3 compatible-marginal majorization;
2. uniform two-body n=4 compatible-marginal majorization for arbitrary Q;
3. the permutation-invariant n=4 reduction to tr(W-I)_+ <= 3 and the stated partial bounds.

The remaining target in this project is the full non-permutation-invariant 16-weight n=4, Q=I/2 conjecture. The exact 16-variable fractional-cover LP and marginal-Hamiltonian operator reformulation in this project are alternative formulations; they are not claimed to solve the conjecture.

## Formalization caveat

The public repository's own README and lean/README.md explicitly distinguish:
- supporting lemmas proved end-to-end in Lean;
- the master three-qubit and uniform four-qubit statements, which are represented as Prop definitions but not proved end-to-end in Lean;
- the written mathematical proofs in paper/main.tex.

Do not describe the two master theorems as fully Lean-verified. The audit log covers 33 proved supporting declarations.

## Citation

Steve11ex, *Compatible-marginal spin alignment on three qubits and the uniform pair layer on four qubits*, public working note and Lean 4 artifacts, https://github.com/Steve11ex/compatible-spin-alignment (accessed 2 December 2026). The note is AI-assisted and unrefereed according to its own README.
