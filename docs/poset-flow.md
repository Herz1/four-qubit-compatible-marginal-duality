# Exact failure of a downward-flow witness repair

For a rank-k projector P and four-qubit state rho, let h(A)=tr(P_{A^c} rho_{A^c}). The witness problem asks for capped nonnegative z with total mass k and sum_{J subset A} z_J >= h(A).

The Boolean Möbius inverse m satisfies equality on every principal down-set. An earlier attempted construction repaired its negative entries by moving nonnegative mass from a set to smaller sets. This is not universally possible.

## Exact physical obstruction

Take rho=P equal to the four-qubit GHZ projector and k=1. Then h(empty)=h([4])=1, and h(A)=1/2 otherwise. The Möbius coefficients by set size are

| Set size | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| m(J) | 1 | -1/2 | 1/2 | -1/2 | 1 |

The upper ideal consisting of all sets of size at least three has mass -1. A move to a smaller set can only decrease the mass of an upper ideal. Therefore no such moves can make every entry nonnegative.

Nevertheless z_empty=1 and all other z=0 is an exact feasible witness. The failed repair algorithm is stronger than the actual witness requirement.

## Corrected order-theoretic statement

Principal down-set inequalities do not imply all down-set inequalities on a Boolean poset. They cannot be substituted for the full collection of order inequalities in a Strassen-type coupling criterion. The earlier note's implication was false.

See Appendix B of the paper and tests/test_exact_obstructions.py. The exact Fraction calculation replaces reliance on floating-point flow infeasibility.
