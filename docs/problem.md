# Precise problem statement

Let H=(C^2)^{tensor 4}. For a density operator rho on H and any subset I of [4], let rho_I=Tr_{I^c}(rho). Let mu=(mu_I)_{I subset [4]} be a probability vector on all 16 subsets.

Define
H_mu(rho)=sum_I mu_I rho_I tensor (I_2/2)^{tensor I^c},
T_mu=sum_I mu_I (|0><0|)^{tensor I} tensor (I_2/2)^{tensor I^c},
with tensor factors placed in their original qubit positions.

The target is lambda(H_mu(rho)) majorized by lambda(T_mu), for every rho and every mu. Equivalently, for k=1,...,15,
K_k(H_mu(rho))<=K_k(T_mu), where K_k is the sum of the k largest eigenvalues.

## Exact reductions

1. It suffices to consider pure rho: H_mu is linear in rho, each K_k is convex, and T_mu is independent of rho.
2. The empty-subset term is mu_empty I/16 on both sides and can be removed without changing any Ky Fan gap.
3. The full-subset term mu_[4] rho on the left and mu_[4]|0000><0000| on the right must be retained.
4. For pure rho, rho_I and rho_Ic have identical nonzero Schmidt spectra.
5. For bitstring x in {0,1}^4, let Z(x) be its zero positions. The target diagonal entry is exactly
   t_x(mu)=sum_{I subset Z(x)} mu_I 2^{-(4-|I|)}.

## Working reconstruction of the three matching groupings

Let the three perfect matchings of K4 be
M1={(12),(34)}, M2={(13),(24)}, M3={(14),(23)}.
For each M={(a,b),(c,d)}, a working reconstruction is to let A_M consist of the four subsets that are unions of matched edges: empty, {a,b}, {c,d}, and [4]. Let B_M=H_mu(rho)-A_M, containing the other twelve terms. Apply Alhejji's 2025 Theorem 3.2 LP bound to s_k(A_M+B_M).

The candidate reduction is
min_M u_k(A_M,B_M)<=K_k(T_mu)
for every pure rho, every 16-weight mu, and every k. This grouping reconstruction is inferred from the note's “three matching-groupings” wording and must be checked against source conventions; do not call it established until independently verified.

## Genuine obstacle

Majorization is not additive. A fixed grouping may overshoot even though the minimum over the three groupings stays below target. The universal minimum-over-matchings inequality is the remaining proof obligation.
