# A rejected stronger operator bound: exact GHZ counterexample

A tempting strengthening of the four-qubit triple-layer inequality is
W(psi) <= I + 3|psi><psi|,
where
W(psi)=sum_{i=1}^4 rho_[4]\\{i} tensor I_i.

This stronger operator inequality is false.

Take the four-qubit GHZ state
|GHZ>=(|0000>+|1111>)/sqrt(2).
Each three-qubit marginal is
rho_[4]\\{i}=(|000><000|+|111><111|)/2.
Consequently W is diagonal in the computational basis, with eigenvalues:
- 2 on |0000> and |1111>;
- 1/2 on the eight strings of Hamming weight 1 or 3;
- 0 on the six strings of Hamming weight 2.

On the orthogonal GHZ vector
|GHZ_->=(|0000>-|1111>)/sqrt(2),
the operator W-I-3|GHZ><GHZ| has eigenvalue 1. Thus
lambda_max(W-I-3|GHZ><GHZ|)=1>0.

This is not a counterexample to the actual positive-part trace inequality:
tr(W-I)_+= (2-1)+(2-1)=2 <=3.
It only rules out the stronger rank-one operator domination. The file data/stronger_operator_bound_counterexample.json records the numerical eigenspectrum; the derivation above is exact.
