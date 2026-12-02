"""Four-qubit hypersimplex LP, with explicit margin normalization.

z is indexed by the SUBSET OF ONE POSITIONS, encoded as a bit mask. This
differs by bit reversal from the tensor-order integer used by MarginalReset.
The feasible set is invariant under that column permutation.
"""
import numpy as np
from scipy.optimize import linprog

D=16
SUBSETS=np.arange(D)
A=np.array([[(I & J)==0 for J in range(D)] for I in range(D)],dtype=float)
SCALES=np.array([2.0**(I.bit_count()-4) for I in range(D)])

def dual_marginal_values(psi,P,outputs):
    c=np.array([np.real(np.einsum("ab,ba->",P,outputs[I]))
                for I in range(D)])
    d=c/SCALES
    d[0]=float(np.real(np.trace(P)))
    return d

def solve_witness_from_d(d,k,normalized=False):
    """Maximize min slack.

    normalized=False uses A z-d. normalized=True uses
    2^{|I|-4}(A z-d); only the latter optimum is minus the weight-game value.
    Their signs, and therefore feasibility, agree.
    """
    d=np.asarray(d,dtype=float)
    if d.shape!=(D,) or not 0<=k<=D or not np.all(np.isfinite(d)):
        raise ValueError("Expected 16 finite moments and 0 <= k <= 16")
    rows=A[1:]
    weights=SCALES[1:] if normalized else np.ones(D-1)
    aub=np.c_[-rows*weights[:,None],np.ones(D-1)]
    rhs=d[1:]*weights
    obj=np.r_[np.zeros(D),-1.]
    aeq=np.r_[np.ones(D),0.][None,:]
    res=linprog(obj,A_ub=aub,b_ub=-rhs,A_eq=aeq,b_eq=[k],
                bounds=[(0.,1.)]*D+[(None,None)],method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    z=res.x[:D]; t=float(res.x[-1]); slack=rows@z-d[1:]
    return {"margin":t,"margin_units":"normalized" if normalized else "unnormalized",
            "z":z.tolist(),"d":d.tolist(),"slacks":slack.tolist(),
            "normalized_slacks":(slack*SCALES[1:]).tolist(),
            "min_slack":float(slack.min()),"max_slack":float(slack.max()),
            "sum_z":float(z.sum()),"z_min":float(z.min()),"z_max":float(z.max()),
            "constraint_residual":float(np.max(aub@res.x+rhs)),
            "success":bool(t>=-1e-8)}

def solve_dual_witness(psi,P,outputs,k,normalized=False):
    return solve_witness_from_d(dual_marginal_values(psi,P,outputs),k,normalized)
