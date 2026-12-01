# Compatible-Marginal Spin Alignment for Four Qubits
## Exact finite-dimensional dual formulations and partial theorems

**Research note — 2 December 2026**

**Status.** The full arbitrary-weight compatible-marginal majorization conjecture is not solved in this note. The rigorous contributions are exact LP/duality reformulations, two universal endpoint theorems, and a disjoint-support theorem. Numerical experiments are exploratory evidence only.

---

## Abstract

We study the compatible-marginal refinement of the spin-alignment majorization conjecture for four qubits with maximally mixed reference state. For a global state rho and a probability distribution mu on the subsets of [4], the conjecture compares the spectrum of the weighted sum of compatible reduced states, each tensored with maximally mixed noise on the complement, against the aligned product-state target.

We derive an exact 16-variable fractional-cover formulation for each fixed global state, rank-k projector, and Ky Fan index. Its LP dual yields an equivalent operator inequality for an unnormalized marginal Hamiltonian:
K_k(M_y(rho)) <= k + C(y).
We also prove the k=1 and k=15 Ky Fan inequalities in every dimension, and prove the full majorization relation whenever the weight support consists of pairwise disjoint subsets. A local-swap representation identifies the relevant Möbius coefficients and exposes why a naive downward-flow proof is insufficient. Reproducible random searches found no violation in 50,000 full-subset weight/state samples, 50,000 proper-subset samples, 30,000 marginal-Hamiltonian samples, and 3,000 direct dual-witness LP instances. These computations do not establish the conjecture.

## 1. Introduction

The strong spin-alignment majorization conjecture was refuted by Song and Chen using incompatible two-body marginals. They proposed a compatibility-constrained variant in which all reduced states must arise from a single global state. Their work proves the maximally mixed-reference three-qubit case for weights supported on two-body subsets.

The four-qubit problem is a natural next case. A June 2026 research note by Zhang claims the uniform-weight four-qubit case and reduces arbitrary weights to a finite LP, with a remaining minimum-over-three-matchings step. That note is AI-assisted and not refereed; its uniform-weight result is treated here as prior art, not as a new result.

A further public AI-assisted working note by Steve11ex proves the all-subset three-qubit case and the uniform two-body-pair layer on four qubits for arbitrary Q. It also reduces the permutation-invariant four-qubit problem to a three-body positive-part trace inequality, with partial bounds for biseparable states and a restricted pure-state region. Its own README distinguishes the written master-theorem proofs from the 33 supporting Lean declarations that are audited end-to-end. These are prior results and are not claimed here.

The purpose of this note is narrower than claiming a solution. We give an exact reformulation that makes the quantifiers over all 16 weights explicit, establish rigorous partial cases, and record a reproducible computational audit.

## 2. Problem and notation

Let H=(C^2)^{tensor 4}. For a density operator rho on H and a subset I of [4], write rho_I=Tr_{I^c}(rho). For each I define
R_I(rho)=rho_I tensor (I_2/2)^{tensor I^c}.

Let mu be a probability vector on all 16 subsets of [4]. Define
H_mu(rho)=sum_I mu_I R_I(rho),
and
T_mu=sum_I mu_I (|0><0|)^{tensor I} tensor (I_2/2)^{tensor I^c},
with tensor factors returned to their original qubit positions.

The compatible-marginal conjecture at n=4 and Q=I/2 is
lambda(H_mu(rho)) majorized by lambda(T_mu)
for every global state rho and every probability vector mu.

For a Hermitian matrix X, let K_k(X) denote the sum of its k largest eigenvalues. Since both operators have trace one, majorization is equivalent to
K_k(H_mu(rho)) <= K_k(T_mu), for k=1,...,15.

The empty-set term is mu_empty I_16/16 on both sides and can be removed from any Ky Fan gap. The full-set term mu_[4] rho on the left and mu_[4]|0000><0000| on the right must be retained. Since each K_k is convex and H_mu is linear in rho, it suffices to verify the conjecture on pure global states: any mixed-state gap is bounded by the convex average of the pure-state gaps in a decomposition of rho.

For a computational-basis string x in {0,1}^4, let Z(x) be the set of zero positions. The target is diagonal, with exact diagonal entry
t_x(mu)=sum_{I subset Z(x)} mu_I 2^{-(4-|I|)}.

## 3. Exact dual formulation

Fix a global state rho, a rank-k orthogonal projector P, and a nonempty subset I. Define
c_I=tr(P R_I(rho))
and
d_I=tr(P_I rho_I),
where P_I=Tr_{I^c}(P). Then
c_I=2^{-(4-|I|)}d_I.

For a k-element subset S of the 16 computational-basis strings, define
b_{S,I}=sum_{x in S} 2^{-(4-|I|)} 1_{I subset Z(x)}.

Because T_mu is diagonal,
K_k(T_mu)=max_{|S|=k} sum_I mu_I b_{S,I}.
Consequently,
tr(P H_mu(rho))-K_k(T_mu)
=min_{|S|=k} sum_I mu_I(c_I-b_{S,I}).

The universal-in-mu inequality for this fixed pair (rho,P) is therefore the finite zero-sum game
max_{mu in Delta_15} min_{|S|=k} sum_I mu_I(c_I-b_{S,I}) <= 0.

By finite minimax duality, this is equivalent to the existence of a probability distribution q on k-element subsets S such that
sum_S q_S b_{S,I} >= c_I
for every nonempty I.

Let
z_x=Pr_{S~q}(x in S).
Then 0<=z_x<=1, sum_x z_x=k, and
sum_{x:I subset Z(x)} z_x >= d_I
for every nonempty I.

Conversely, every vector z in [0,1]^16 with sum k is the vector of inclusion marginals of a distribution on k-element subsets: this is the hypersimplex representation. Thus the following is an exact equivalence, not a relaxation.

**Theorem 3.1 (16-variable witness criterion).**
For fixed rho, P, and k, the inequality
tr(P H_mu(rho)) <= K_k(T_mu) for every probability vector mu
holds if and only if the LP
- 0 <= z_x <= 1 for all x;
- sum_x z_x=k;
- sum_{x:I subset Z(x)} z_x >= tr(P_I rho_I) for every nonempty I
is feasible.

Since the Ky Fan variational principle takes the maximum over rank-k projectors P, feasibility for every P is equivalent to the full majorization inequality for this rho and all mu.

### 3.1 Fractional-cover form

Set h(A)=d_{A^c} and let M_{A,J}=1_{J subset A} be the Boolean-lattice zeta matrix. The witness criterion becomes
M z >= h, 0<=z<=1, sum z=k.

The minimum-cover LP is
tau(h)=min { sum_J z_J : Mz>=h, 0<=z_J<=1 }.
The constraint at A=[4] is sum z >= h([4])=d_empty=k, so tau(h)>=k. A witness exists precisely when tau(h)=k.

Its LP dual is
tau(h)=max_{y>=0,u>=0} { h dot y - sum_J u_J : M^T y-u <= 1 }.
Eliminating u gives
tau(h)=max_{y>=0} [sum_A y_A h(A) - sum_J (sum_{A superset J} y_A - 1)_+].

### 3.2 Equivalent marginal-Hamiltonian inequality

For y_A>=0, define the unnormalized marginal Hamiltonian
M_y(rho)=sum_{A subset [4]} y_A (rho_{A^c} tensor I_A),
and the combinatorial penalty
C(y)=sum_{J subset [4]} (sum_{A superset J} y_A - 1)_+.

Since
d_{A^c}=2^{|A|} tr(P (rho_{A^c} tensor I_A/2^{|A|})),
the dual objective is
tr(P M_y(rho))-C(y).
Maximizing over rank-k projectors P yields the Ky Fan sum of M_y.

**Theorem 3.2 (operator reformulation).**
For a fixed four-qubit state rho, the compatible-marginal majorization inequality for every 16-component weight vector mu is equivalent to
K_k(M_y(rho)) <= k + C(y)
for every y>=0 and every k=1,...,15.

A violation of this operator inequality gives, by strong LP duality, a weight vector mu violating the original majorization statement. Conversely, a proof of this operator inequality proves the full arbitrary-weight statement.

This equivalence converts a universal family of weight vectors into a single Ky Fan inequality with an explicit Boolean-lattice penalty.

## 4. Rigorous partial theorems

### 4.1 The first Ky Fan inequality in every dimension

The following argument works for n qubits with maximally mixed reference I/2, any probability measure mu on subsets, and any global state rho.

For every subset I,
||rho_I tensor I_{I^c}/2^{n-|I|}||_infinity
=||rho_I||_infinity/2^{n-|I|}
<=2^{-(n-|I|)}.
By the triangle inequality,
lambda_max(H_mu(rho)) <= sum_I mu_I 2^{-(n-|I|)}.

The all-zero diagonal entry of the aligned target is exactly the right-hand side. Hence
K_1(H_mu(rho)) <= K_1(T_mu).

### 4.2 The (d-1)-st Ky Fan inequality in every dimension

Let d=2^n. The empty-set term in H_mu is mu_empty I_d/d, and all other summands are positive semidefinite. Therefore
lambda_min(H_mu(rho)) >= mu_empty/d.

The target diagonal entry at the all-ones string is exactly mu_empty/d; every other target diagonal entry is at least this value. Thus
lambda_min(T_mu)=mu_empty/d.

Since both operators have trace one,
K_{d-1}(H_mu(rho))=1-lambda_min(H_mu(rho))
<=1-lambda_min(T_mu)=K_{d-1}(T_mu).

So the two endpoint Ky Fan inequalities, k=1 and k=d-1, hold in all dimensions and for arbitrary global states. The k=d inequality is equality of traces.

### 4.3 Pairwise disjoint support

**Theorem 4.1 (disjoint-support weights).**
Let I_1,...,I_m be pairwise disjoint nonempty subsets of [n], and let w_j>=0 with sum one. Then the full majorization relation holds when mu is supported on these subsets.

**Proof.**
For each j, diagonalize the reduced state:
rho_{I_j}=sum_a p_{j,a}|v_{j,a}><v_{j,a}|.
The operators rho_{I_j} tensor I_{I_j^c}/2^{n-|I_j|} act on disjoint blocks and commute.

For each tuple a=(a_1,...,a_m), define
T_a=sum_j w_j |v_{j,a_j}><v_{j,a_j}| tensor I_{I_j^c}/2^{n-|I_j|},
and p_a=product_j p_{j,a_j}.
Expanding the product distributions gives
H_mu(rho)=sum_a p_a T_a.

Because the supports I_j are disjoint, there is a product of block unitaries mapping each |v_{j,a_j}> to |0>^{tensor |I_j|}. Hence every T_a is unitarily equivalent to the aligned target T_mu. By convexity of every Ky Fan sum,
K_k(H_mu(rho)) <= sum_a p_a K_k(T_a)=K_k(T_mu)
for every k. QED.

This theorem includes single-support weights and arbitrary mixtures of pairwise disjoint blocks. It does not cover overlapping subsets.

### 4.4 Fully separable global states

For a pure product input rho=|phi_1><phi_1| tensor ... tensor |phi_n><phi_n|, choose local unitaries U_i mapping |0> to |phi_i>, and let U be their tensor product. For every subset I, the reduced term rho_I tensor I_{I^c}/2^{n-|I|} is the conjugate by U of the aligned term. Hence H_mu(rho)=U T_mu U^*, so the spectra are exactly equal.

For a fully separable mixed state rho=sum_a p_a rho_a, with each rho_a a pure product state, linearity gives H_mu(rho)=sum_a p_a U_a T_mu U_a^*. Convexity of every Ky Fan sum then yields the full majorization relation. This local-unitary covariance boundary case is included for completeness and is not claimed as a new resolution of the conjecture.

## 5. Local swaps and the Möbius transform

Let F_i swap the i-th qubit between two copies of the four-qubit Hilbert space, and let F_I be the product of F_i over i in I. The partial-swap identity gives
d_I=tr[(P tensor rho) F_I].
For h(A)=d_{A^c}, the Möbius coefficients are
m_J=sum_{A subset J} (-1)^{|J|-|A|} h(A)
=tr[(P tensor rho) F_{J^c} product_{i in J}(I-F_i)].

The joint local-swap projectors
Pi_K=product_{i in K}(I-F_i)/2 product_{i notin K}(I+F_i)/2
give a nonnegative 16-point distribution
p_K=tr[(P tensor rho) Pi_K],
with sum p_K=k. Its Walsh transform gives the overlap moments d_I.

The raw Möbius coefficients are not themselves a feasible witness in general: numerical samples include negative coefficients and coefficients greater than one. A naive strategy of moving all signed Möbius mass downward along Boolean-lattice cover edges also fails for some instances, even when the exact fractional-cover LP remains feasible. Therefore the poset-flow construction is recorded as an unsuccessful sufficient-condition attempt, not a proof.

## 6. Computational audit

All experiments below are reproducible from the scripts and fixed seeds in src/. They are finite numerical searches and are not proofs.

| Experiment | Cases | Result |
|---|---:|---:|
| Full nonempty subset weights, random pure states | 50,000 | largest positive Ky Fan gap 1.31e-15 |
| Proper nonempty subsets only | 50,000 | largest positive gap 6.49e-16 |
| Marginal-Hamiltonian operator inequality | 30,000 | largest positive numerical residual 2.84e-14 |
| Direct 16-variable dual-witness LP | 3,000 | no infeasible instance; minimum reported margin -0.0 |
| Alternating max-min LP / eigenvector seesaw | 480 starts across all 15 Ky Fan indices | largest signed gap 2.55e-15; heuristic only |
| Fractional-cover primal/dual checks | 60 | tau(h)-k within 3.6e-15; the LP dual optimizer was supported on the full-set constraint in these samples |
| Boolean-lattice ideal / flow audit | 1,000 | one failure of the downward-flow sufficient condition; exact cover LP still feasible in that case |
| Permutation-invariant triple-layer scalar inequality | 2,000 direct states + 200 seesaw starts | best value 3.0, attained at a product state; no violation found |

The random ensembles included Haar-random pure states, GHZ states, W states, product states, real random states, random rank-k projectors, projectors containing the state, and projectors orthogonal to the state where possible. Weight ensembles included dense and sparse Dirichlet distributions, random supports, and the full 16-simplex.

The largest residuals in these experiments are at floating-point precision. No candidate counterexample was found. This does not exclude a counterexample in the continuous state/weight space.

The permutation-invariant triple-layer test addresses the separate reduction tr(W-I)_+<=3 from the Steve11ex working note. Its alternating search maximizes the positive-part trace by alternating a spectral projector with the top eigenvector of the adjoint marginal map. The best value was 3.0 at a product state. This is only a numerical check of that known scalar subproblem.

### 6.1 Implementation validation

The core regression suite currently contains 14 tests. It checks:
- all 16 reset superoperators against direct partial-trace reconstruction;
- trace, positivity, Hermiticity, and target diagonal formulas;
- equality of complementary marginal spectra for pure states;
- the finite LP against a coarse simplex-grid lower bound;
- primal/dual equality for the zero-sum game;
- the exact dual witness criterion;
- the Boolean-lattice cover primal/dual;
- the local-swap Walsh transform;
- the disjoint-support theorem numerically;
- the universal k=1 and k=15 endpoint inequalities;\n- exact spectral equality for pure product inputs and majorization for fully separable mixtures.

The suite passes on the local Windows machine with NumPy 2.2.6 and SciPy's HiGHS LP solver. See audit/test-run.txt.

## 7. What remains open

The unresolved core is the feasibility of the 16-variable dual witness LP for every compatible pair (rho,P) and every rank k. Equivalently, one must prove
K_k(M_y(rho)) <= k+C(y)
for every nonnegative y.

The raw Möbius transform is not a witness, and a simple downward transport of its signed coefficients is insufficient. The three perfect matchings of the six two-element subsets remain a plausible structural ingredient, but the exact grouping convention in the June 2026 note has not been reconstructed with sufficient confidence. Several candidate partitions were tested and are not treated as the source's theorem. The permutation-invariant n=4 reduction to tr(W-I)_+<=3 in the Steve11ex working note is a distinct, narrower subproblem; the present all-16-weight formulation does not resolve it. A tempting stronger operator domination W<=I+3rho is false: the four-qubit GHZ state gives an exact counterexample, while still satisfying tr(W-I)_+=2. See docs/stronger-operator-bound-counterexample.md.

The earlier alternating seesaw code had implementation errors and its outputs are explicitly discarded. The direct spectral sweeps and the dual-witness LP stress test do not depend on those discarded seesaw results.

No full proof, certified counterexample, or peer-reviewed publication claim is made here.

## References

1. Z. Song and L. Chen, A counterexample to the strong spin alignment conjecture, arXiv:2603.25410 (2026). https://arxiv.org/abs/2603.25410
2. M. A. Alhejji, Refining Ky Fan's majorization relation with linear programming, arXiv:2410.18254v3 (2025), Annales Henri Poincare. https://arxiv.org/abs/2410.18254
3. Y. Zhang, Song–Chen Conjecture 2 at n=4 — the uniform case (20 June 2026). https://yuxuanzhang1995.github.io/agentic-research/songchen-n4/
4. M. A. Alhejji and C. Kelson-Packer, A majorization relation for a sum of two tensor products of positive semidefinite operators, arXiv:2607.07913 (2026). https://arxiv.org/abs/2607.07913
5. D. A. Mazziotti, Solution of the Qubit Marginal Problem from Fermionic Representability, arXiv:2611.18503 (2026). https://arxiv.org/abs/2611.18503
6. Steve11ex, Compatible-marginal spin alignment on three qubits and the uniform pair layer on four qubits, public working note and Lean 4 artifacts (accessed 2 Dec 2026). https://github.com/Steve11ex/compatible-spin-alignment

---

**Reproducibility:** run python tests/run_core_tests.py from the project root. Required packages are NumPy and SciPy. Canonical literature URLs and integrity hashes for the locally inspected source copies are listed in sources/README.md and sources/source_integrity.json. Third-party source PDFs are not redistributed in this repository.
