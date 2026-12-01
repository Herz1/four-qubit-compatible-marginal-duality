"""Exact primal/dual LP for the all-subset weight game at fixed (rho,P,k)."""
from itertools import combinations
import numpy as np
from scipy.optimize import linprog

def solve_weight_game(c,B,k):
    """Return max_mu min_S mu.(c-b_S) and a matching dual distribution q.

    c: length-m vector c_I=tr(P R_I(rho)).
    B: d x m matrix whose column I is the target diagonal vector t_x(I).
    k: Ky Fan index, 1<=k<d.
    """
    d,m=B.shape
    subsets=list(combinations(range(d),k))
    S=np.zeros((len(subsets),d),float)
    for j,ix in enumerate(subsets):S[j,list(ix)]=1.
    G=c[None,:]-S@B
    # Primal: maximize t subject to t <= G_S dot mu for every S.
    A_pr=np.c_[-G,np.ones(len(subsets))]
    c_pr=np.r_[np.zeros(m),-1.]
    eq_pr=np.r_[np.ones(m),0.][None,:]
    pr=linprog(c_pr,A_ub=A_pr,b_ub=np.zeros(len(subsets)),
               A_eq=eq_pr,b_eq=[1.],bounds=[(0,None)]*m+[(None,None)],method="highs")
    if not pr.success:raise RuntimeError("primal: "+pr.message)
    # Dual: minimize lambda over q in simplex, lambda >= sum_S q_S G[S,I].
    A_du=np.c_[G.T,-np.ones(m)]
    c_du=np.r_[np.zeros(len(subsets)),1.]
    eq_du=np.r_[np.ones(len(subsets)),0.][None,:]
    du=linprog(c_du,A_ub=A_du,b_ub=np.zeros(m),
               A_eq=eq_du,b_eq=[1.],bounds=[(0,None)]*len(subsets)+[(None,None)],method="highs")
    if not du.success:raise RuntimeError("dual: "+du.message)
    q=du.x[:-1];lam=float(du.x[-1])
    dual_components=q@G
    return {
      "primal_value":float(pr.x[-1]),"dual_value":lam,
      "duality_gap":float(abs(pr.x[-1]-lam)),
      "mu":pr.x[:-1].tolist(),"q":q.tolist(),
      "q_support":[{"basis_indices":list(subsets[i]),"weight":float(q[i])} for i in np.flatnonzero(q>1e-8)],
      "dual_components":dual_components.tolist(),
      "dual_max_component":float(dual_components.max()),
      "q_sum":float(q.sum()),"q_min":float(q.min()),
      "primal_constraint_residual":float(np.max(A_pr@pr.x)),
      "dual_constraint_residual":float(np.max(A_du@du.x)),
      "subsets":[list(x) for x in subsets],
    }
