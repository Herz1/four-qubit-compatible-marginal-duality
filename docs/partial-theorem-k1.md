# Universal Ky Fan k=1 theorem

For any n-qubit pure state rho and any probability distribution mu on subsets I of [n], define
H_mu(rho)=sum_I mu_I rho_I tensor I_{I^c}/2^(n-|I|),
and let T_mu be the corresponding product-input target.

For every I,
||rho_I tensor I_{I^c}/2^(n-|I|)||_infinity
=||rho_I||_infinity/2^(n-|I|)
<=2^(-(n-|I|)),
because rho_I is a density matrix. By the triangle inequality,
lambda_max(H_mu(rho))<=sum_I mu_I 2^(-(n-|I|)).

The all-zero computational-basis diagonal entry of T_mu is exactly
sum_I mu_I 2^(-(n-|I|)). Hence
lambda_max(H_mu(rho))<=lambda_max(T_mu).

Therefore K_1(H_mu(rho))<=K_1(T_mu) for every n, every pure input, and every subset-weight distribution mu. The same proof works for mixed rho.

This settles the first Ky Fan inequality in all dimensions. The unresolved difficulty begins at k>=2, where a single common eigenvector no longer controls the sum of the top eigenvalues.


## Universal Ky Fan k=d-1 theorem

Let d=2^n. Every summand in H_mu(rho) is positive semidefinite, and the empty-set summand is exactly mu_empty I_d/d. Hence
H_mu(rho) >= mu_empty I_d/d,
so lambda_min(H_mu(rho)) >= mu_empty/d.

The target T_mu is diagonal in the computational basis. Its diagonal entry at the all-ones string is exactly mu_empty/d, because no nonempty subset is contained in its zero set. Every other target diagonal entry is at least mu_empty/d. Thus
lambda_min(T_mu)=mu_empty/d.

Since both H_mu and T_mu have trace one,
K_{d-1}(H_mu)=1-lambda_min(H_mu)
<=1-lambda_min(T_mu)=K_{d-1}(T_mu).

Therefore the first and last nontrivial Ky Fan inequalities, k=1 and k=d-1, hold in every dimension, for arbitrary weights and arbitrary (including mixed) global states. The full k=d inequality is equality of traces.
