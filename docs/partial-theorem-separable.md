# Full majorization for fully separable global states

## Theorem

For any n-qubit fully separable state rho and any probability distribution mu on subsets of [n], the compatible-marginal majorization inequality holds:
lambda(H_mu(rho)) is majorized by lambda(T_mu).

In fact, for a pure product input, H_mu(rho) is unitarily equivalent to T_mu.

## Proof

First suppose rho=|phi_1><phi_1| tensor ... tensor |phi_n><phi_n|. For each site i choose a unitary U_i such that U_i|0>=|phi_i>, and let U=U_1 tensor ... tensor U_n.

For every subset I,
rho_I tensor (I/2)^{tensor I^c}
= U [ (|0><0|)^{tensor I} tensor (I/2)^{tensor I^c} ] U^*,
because U acts on the complement of I by conjugating the identity, which leaves it unchanged. Summing with weights mu gives
H_mu(rho)=U T_mu U^*.
Thus the spectra are exactly equal for pure product inputs.

Now let rho be fully separable:
rho=sum_alpha p_alpha rho_alpha,
where each rho_alpha is a pure product state. By linearity,
H_mu(rho)=sum_alpha p_alpha U_alpha T_mu U_alpha^*.
Every summand is unitarily equivalent to T_mu. Convexity of every Ky Fan sum gives
K_k(H_mu(rho)) <= sum_alpha p_alpha K_k(T_mu)=K_k(T_mu)
for every k. This proves the majorization relation.

This is a simple local-unitary covariance argument. It is included as a useful boundary case, not claimed as a new resolution of the conjecture.
