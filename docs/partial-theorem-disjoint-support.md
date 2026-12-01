# Partial theorem: disjoint-support weights

## Statement

Let I_1,...,I_m be pairwise disjoint nonempty subsets of [4], and let w_j>=0 with sum_j w_j=1. For any four-qubit density matrix rho, define
H=sum_j w_j rho_{I_j} tensor (I/2)^{tensor I_j^c},
T=sum_j w_j |0><0|^{tensor I_j} tensor (I/2)^{tensor I_j^c}.
Then lambda(H) is majorized by lambda(T).

This is a proved partial case of the full 16-weight problem. It is not claimed as a new general theorem in the literature; the proof is included because it isolates a clean compatible-marginal class.

## Proof

Because the supports I_j are pairwise disjoint, the operators rho_{I_j} tensor I_{I_j^c} act on disjoint tensor factors and commute. Choose an eigen-decomposition
rho_{I_j}=sum_{a_j} p_{j,a_j} |v_{j,a_j}><v_{j,a_j}|,
where p_{j,a_j}>=0 and sum_{a_j}p_{j,a_j}=1.

For each joint tuple a=(a_1,...,a_m), define
T_a=sum_j w_j |v_{j,a_j}><v_{j,a_j}| tensor (I/2)^{tensor I_j^c},
and p_a=product_j p_{j,a_j}.

Expanding the product distributions gives
H=sum_a p_a T_a.

For each fixed tuple a, choose a unitary U_{j,a_j} on subsystem I_j that maps |v_{j,a_j}> to |0>^{tensor |I_j|}. Since the I_j are disjoint, the tensor product of these block unitaries (and identity on unused qubits) maps T_a to T. Hence every T_a has exactly the same spectrum as T.

By convexity of every Ky Fan sum,
K_k(H)<=sum_a p_a K_k(T_a)=K_k(T)
for every k. This proves the claimed majorization.

The empty-subset term may be added separately because it is a scalar multiple of I/16 on both sides.
