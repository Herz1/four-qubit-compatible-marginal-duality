# Four-qubit permutation-invariant triple layer

This is a special subproblem identified in the public Steve11ex working note. It is prior art, not a new claim of this project.

Let
W(rho)=sum_{i=1}^4 rho_[4]\\{i} tensor I_i,
where the three-body reduced state is tensored with the unnormalized identity on the omitted qubit. Then tr(W)=8.

For the aligned product input, W_* has spectrum
4, 1, 1, 1, 1, 0,...,0
with 11 zeros. Its Ky Fan excess over the identity is
max_k (K_k(W_*)-k)=3.
For any positive semidefinite W,
tr(W-I)_+ = max_k (K_k(W)-k).
Therefore the uniform three-body layer majorization problem is equivalent to
tr(W(rho)-I)_+ <= 3.

The Steve11ex note proves this inequality for biseparable states and for pure states whose one-qubit Bloch vectors satisfy sum_i ||r_i||^2 <= 4/5. It leaves the general pure-state case as an open scalar inequality.

## Independent numerical audit

The local script src/symmetric_triple_layer_sweep.py:
- sampled 2,000 states (Haar, real-Haar, GHZ, W, product, and unequal-GHZ);
- ran 200 alternating state/projector seesaw starts;
- maximized tr(W-I)_+ by alternating the positive spectral projector of W-I with the top eigenvector of the adjoint marginal map.

The best value was exactly 3.0 to floating-point precision, attained at a product state after the seesaw. No violation was found. This is exploratory evidence only and does not prove the trace inequality.

The stronger candidate operator bound W <= I+3|psi><psi| is a separate conjectural strengthening and is not assumed by the manuscript.
