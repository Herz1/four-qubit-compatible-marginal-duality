# Möbius transform, partial swaps, and the matching obstruction

Let
h(A)=tr(P_{A^c} rho_{A^c}), for A subset [4],
where P_I and rho_I are the reductions to I. The dual witness asks for z_J in [0,1] such that
g(A)=sum_{J subset A} z_J >= h(A), with g([4])=k.

The unique z that would give equality g=h is the Möbius transform
m_J=sum_{A subset J} (-1)^(|J|-|A|) h(A).
If every m_J were in [0,1], the dual witness would be immediate. In general the Möbius coefficients need not be nonnegative, so one must construct a completely monotone majorant g>=h rather than use h itself.

There is a useful operator identity. Let F_i be the swap operator between two copies of qubit i, and F_I=product_{i in I}F_i. Then
h(A)=tr[(P tensor rho) F_{A^c}],
because tr[(X tensor Y)F]=tr(XY). Consequently
m_J=tr[(P tensor rho) F_{J^c} product_{i in J}(I-F_i)]
    =tr[(P tensor rho) F product_{i in J}(F_i-I)],
where F=F_1F_2F_3F_4 is the global swap.

This expresses the Möbius coefficients as partial-swap correlations. The six coefficients with |J|=2 are naturally paired by complementation; the three complementary pairings are exactly the three perfect matchings of K4. This is a plausible structural source of the three-matching phenomenon, but it is not yet a proof of the June note's grouping rule.

The next analytic task is to characterize which negative Möbius coefficients can occur for a pure four-qubit rho and a rank-k projector P, and whether a correction to the zeta majorant can always be chosen with 0<=z_J<=1 and total mass k.


## Joint swap-outcome measure

The commuting local swaps admit joint spectral projectors
Pi_K=product_{i in K}(I-F_i)/2 product_{i notin K}(I+F_i)/2,
indexed by K subset [4]. Define
p_K=tr[(P tensor rho) Pi_K].
Then p_K>=0 and sum_K p_K=k. The overlap moments are their Walsh transform:
d_I=sum_K p_K (-1)^{|I intersect K|},
and conversely
p_K=2^(-4) sum_I (-1)^{|I intersect K|} d_I.

The Möbius coefficients are therefore
m_J=2^{|J|} sum_{K superset J} (-1)^{|K|-|J|} p_K.

This isolates the compatibility information in a nonnegative 16-point measure p_K of total mass k (a probability distribution only after division by k). The remaining challenge is to transform p into a capped fractional cover z (0<=z_J<=1, sum z=k) whose zeta transform dominates the parity moments h(A). The three perfect matchings of the six two-element sets are natural candidates for the required redistribution of the six order-two sectors.
