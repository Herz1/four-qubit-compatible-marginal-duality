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

This is a standard positive-part/minimax reformulation of majorization. It retains the universal quantifier over all nonnegative y and does not resolve the difficult spectral inequality. The explicit penalty is useful computationally; the current paper's main results are the separately proved structured-state theorems.
