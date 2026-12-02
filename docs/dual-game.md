# Zero-sum game formulation and LP dual

Fix a pure four-qubit state rho, a rank-k projector P, and a nonempty subset I of [4]. Let
R_I(rho)=rho_I tensor (I/2)^{tensor I^c},
c_I=tr(P R_I(rho)).

For each computational-basis k-subset S subset {0,1}^4, define
b_{S,I}=sum_{x in S} 2^{-(4-|I|)} 1_{I subset Z(x)},
where Z(x) is the set of zero positions of x. Then
tr(P H_mu(rho))-K_k(T_mu)
=min_{|S|=k} sum_{I neq empty} mu_I (c_I-b_{S,I}).

The full arbitrary-weight assertion for this fixed (rho,P,k) is therefore the finite zero-sum game
max_{mu in Delta_15} min_{|S|=k} sum_I mu_I(c_I-b_{S,I}) <= 0.

By von Neumann minimax, this equals
min_{q in Delta_{binom(16,k)}} max_{I neq empty} sum_{|S|=k} q_S(c_I-b_{S,I}).

Thus a dual certificate is a probability distribution q over k-element computational-basis subsets such that
sum_S q_S b_{S,I} >= c_I
for every nonempty I.

This is an exact reformulation, not a relaxation. The primal LP uses 15 weight variables and one value variable; the dual uses a distribution over computational-basis k-subsets. A universal proof could come from constructing q(rho,P,k) with a transparent three-matching structure. The finite LP can also produce candidate dual supports for symbolic analysis.


## Reduced 16-variable dual witness

A distribution q over k-element basis subsets S is equivalent, for the linear constraints above, to its inclusion marginals
z_x=Pr(x in S), with 0<=z_x<=1 and sum_x z_x=k. The hypersimplex theorem says every such z is realized by some distribution q.

Since
b_{S,I}=sum_{x in S} 2^{-(4-|I|)} 1_{I subset Z(x)},
the dual constraints reduce exactly to
sum_{x: I subset Z(x)} z_x >= 2^(4-|I|) c_I
= tr(P_I rho_I)
for every nonempty I. The empty-set constraint is the equality sum_x z_x=k.

Thus, for fixed (rho,P,k), the full arbitrary-weight inequality is equivalent to feasibility of a 16-variable LP:
0<=z_x<=1, sum_x z_x=k, and
sum_{x: I subset Z(x)} z_x >= tr(P_I rho_I) for all nonempty I.

A feasible z is an explicit dual certificate covering every weight vector mu simultaneously. If the LP is infeasible, its dual produces a weight vector mu and hence a candidate counterexample. This is a particularly useful exact bridge between quantum marginal overlaps and a Boolean-lattice fractional covering problem.


## Fractional-cover dual

Write h(A)=d_{A^c} and M_{A,J}=1_{J subset A}. The existence of a dual witness with total mass k is equivalent to the minimum-cover LP
tau(h)=min { sum_J z_J : Mz>=h, 0<=z_J<=1}
having value exactly k. The full-set constraint h([4])=tr(P)=k forces tau(h)>=k.

The LP dual is
tau(h)=max { sum_A y_A h(A)-sum_J u_J :
 y_A,u_J>=0, sum_{A superset J} y_A-u_J<=1 for every J }.

Eliminating u gives the compact piecewise-linear expression
tau(h)=max_{y>=0} [ sum_A y_A h(A) - sum_J (sum_{A superset J}y_A-1)_+ ].

Thus the full conjecture for fixed (rho,P,k) is equivalent to tau(h)=k. A value greater than k gives a dual obstruction; equality gives a fractional-cover certificate. The implementation is in src/cover_dual.py.

## Margin units and current status

The implemented weight game uses the 15 nonempty retained subsets. To compare its value with a maximum-minimum witness slack, multiply each subset slack by 2^(|I|-4); the normalized margin is the negative game value. Raw and normalized margins have the same feasibility sign but need not have equal magnitudes. The empty subset gives a permanently zero slack and is excluded from this diagnostic minimum, while total mass remains fixed at k.

The LP equivalence is standard finite minimax and hypersimplex duality. It is not an independent resolution of the conjecture. See Appendix A of the current paper for the complete converse and normalization.
