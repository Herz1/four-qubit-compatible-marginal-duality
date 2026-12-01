"""Small dual feasibility LP for the all-subset majorization game.

For fixed pure rho, rank-k projector P, the universal-in-mu inequality is
equivalent to finding z in [0,1]^16 with sum z=k and
sum_{x: I subset Z(x)} z_x >= tr(P_I rho_I) for every nonempty I.
"""
import numpy as np
from scipy.optimize import linprog

D=16
SUBSETS=np.arange(16)
BASIS=np.arange(16)
A=np.array([[(I & x)==0 for x in BASIS] for I in SUBSETS],dtype=float)

def dual_marginal_values(psi,P,outputs):
    # d_I = tr(P_I rho_I) = 2^(4-|I|) tr(P [rho_I tensor I/2^(4-|I|)]).
    c=np.array([np.real(np.einsum("ab,ba->",P,outputs[I])) for I in SUBSETS])
    sizes=np.array([I.bit_count() for I in SUBSETS])
    d=c*(2.0**(4-sizes))
    d[0]=float(np.real(np.trace(P)))
    return d

def solve_dual_witness(psi,P,outputs,k):
    d=dual_marginal_values(psi,P,outputs)
    # Exclude I=empty from the minimum slack; it is the equality sum(z)=k.
    rows=A[1:]
    rhs=d[1:]
    # maximize t subject to rows @ z - rhs >= t.
    # linprog minimizes -t with -rows @ z + t <= -rhs.
    aub=np.c_[-rows,np.ones(15)]
    obj=np.r_[np.zeros(D),-1.]
    aeq=np.r_[np.ones(D),0.][None,:]
    res=linprog(obj,A_ub=aub,b_ub=-rhs,A_eq=aeq,b_eq=[k],
                bounds=[(0.,1.)]*D+[(None,None)],method="highs")
    if not res.success:raise RuntimeError(res.message)
    z=res.x[:D];t=float(res.x[-1]);slack=rows@z-rhs
    return {"margin":t,"z":z.tolist(),"d":d.tolist(),"slacks":slack.tolist(),
            "min_slack":float(slack.min()),"max_slack":float(slack.max()),
            "sum_z":float(z.sum()),"z_min":float(z.min()),"z_max":float(z.max()),
            "constraint_residual":float(np.max(aub@res.x+rhs)),
            "success":bool(t>=-1e-8)}
