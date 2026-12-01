# Boolean-lattice redistribution and a possible matching proof

Let m_J be the Möbius coefficients of h(A)=d_{A^c}. Any dual witness z satisfies
sum_{J subset A} z_J >= sum_{J subset A} m_J
for every A, together with 0<=z_J<=1 and sum z=k.

A basic operation preserves all these inequalities: move an amount delta>=0 from a set K to a strict subset J subset K. For any A, either both J,K are subsets of A (the cumulative sum is unchanged), neither is (unchanged), or J is a subset of A but K is not (the cumulative sum increases by delta). It can never decrease.

Thus a sufficient construction is a downward redistribution of Möbius mass on the Boolean lattice that removes negative coefficients and caps every final coefficient at one, while preserving total mass k. If the initial m is nonnegative, the cumulative-dominance condition is the finite-poset stochastic order, and Strassen's theorem gives a coupling interpretation of such downward transport. With signed m, the same cumulative inequalities remain the exact LP constraints, but the transport interpretation needs additional care.

The six two-element subsets form the middle layer B_4^(2). Their complementary pairs are the three perfect matchings of K4. A plausible route is that one of these matchings gives a feasible allocation of the excess/deficit mass through the adjacent layers (singletons, triples, and the full set), while respecting the unit capacities z_J<=1.

This is a proof strategy, not yet a theorem. The missing step is a sharp capacity-feasibility criterion in terms of the partial-swap distribution p_K.
