# Precise target and current scope

For n qudits and flat reference, define R_I(rho)=rho_I tensor I_{I^c}/d^(n-|I|), H_mu(rho)=sum_I mu_I R_I(rho), and T_mu=H_mu(|0^n><0^n|). Tensor factors retain their original site positions. The target is H_mu(rho) ≺ T_mu for every global density matrix and every nonnegative weight family.

Song–Chen Conjecture 2 also permits arbitrary common reference states. The unrestricted target remains unresolved in this repository.

## Exact elementary reductions

1. Pure inputs suffice for a universal proof, by Ky Fan convexity.
2. The empty-subset term is the same scalar identity on both sides.
3. In a universal proof the full-subset term can be removed and restored: K_k(H+f rho) ≤ K_k(H)+f, while adding f|0^n><0^n| increases every nonzero target prefix by exactly f. A fixed-weight numerical gap must still include this term.
4. Complementary reductions of a pure state have the same nonzero Schmidt spectrum.
5. The aligned diagonal entry at bitstring x is sum_{I subset Z(x)} mu_I 2^-(n-|I|), where Z(x) denotes its zero positions.
6. Endpoint inequalities k=1 and k=d^n-1 are elementary. They do not imply the interior prefixes.

## Current analytic scope

The paper proves arbitrary-subset flat alignment for graph-diagonal inputs in every integer dimension. Its weighted one-erasure results concern the W class, symmetric-subspace states, and specified four-qubit families, including number-conserving states and the A1 ≤ 17/10 pure-state region. A separate corollary covers all uniform subset layers on symmetric qubits.

One-erasure means retaining every site except one. Arbitrary one-erasure weights are not arbitrary weights on all subsets.

Earlier matching-grouping LP reconstructions were exploratory guesses about another note's conventions. They are not established reductions or prerequisites of the present proofs. The exact capped-witness/minimax equivalence is recorded in Appendix A, explicitly as standard duality.
