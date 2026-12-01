# Exact marginal-Hamiltonian reformulation

For y_A>=0, define the unnormalized marginal Hamiltonian
M_y(rho)=sum_{A subset [4]} y_A (rho_{A^c} tensor I_A),
and the Boolean-lattice penalty
P(y)=sum_{J subset [4]} (sum_{A superset J} y_A - 1)_+.

The fractional-cover dual objective is
sum_A y_A tr(P (rho_{A^c} tensor I_A)) - P(y)
= tr(P M_y(rho))-P(y).

Maximizing over all rank-k projectors P gives the Ky Fan k-sum K_k(M_y(rho)). Therefore the full arbitrary-weight conjecture is equivalent to the operator inequality
K_k(M_y(rho)) <= k + P(y)
for every pure four-qubit rho, every y in R_+^16, and every 1<=k<=15.

This equivalence is exact:
- If the operator inequality holds, the fractional-cover dual has value at most k, hence a feasible z exists for every P and the original majorization holds for every weight vector.
- If it fails at (rho,y,k), choose P to be a top-k spectral projector of M_y(rho). The cover dual exceeds k, so the dual witness LP is infeasible and strong LP duality produces a weight vector violating majorization.

The key advantage is that the difficult quantifier over 16 weights has been replaced by a single Ky Fan inequality for a positive linear combination of the 16 unnormalized marginals. The right-hand penalty is explicit and purely combinatorial. This is the main analytic target of the project.
