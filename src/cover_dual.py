"""Primal/dual LP for the Boolean-lattice fractional cover mass."""
import numpy as np
from scipy.optimize import linprog

D=16
M=np.array([[(J&A)==J for J in range(D)] for A in range(D)],dtype=float)
B=M.T

def solve_cover_mass(d):
    """h(A)=d_{complement of A}. Return min mass tau and an LP dual certificate."""
    h=np.array([d[15^A] for A in range(D)],float)
    # Primal: min 1.z, M z >= h, 0<=z<=1.
    pr=linprog(np.ones(D),A_ub=-M,b_ub=-h,bounds=[(0.,1.)]*D,method="highs")
    if not pr.success:raise RuntimeError("cover primal: "+pr.message)
    # Dual: max h.y - 1.u, B y - u <= 1, y,u>=0.
    aub=np.c_[B,-np.eye(D)]
    obj=np.r_[-h,np.ones(D)]
    du=linprog(obj,A_ub=aub,b_ub=np.ones(D),bounds=[(0.,None)]*(2*D),method="highs")
    if not du.success:raise RuntimeError("cover dual: "+du.message)
    y=du.x[:D];u=du.x[D:]
    return {"cover_mass":float(pr.fun),"dual_value":float(-du.fun),
            "duality_gap":float(abs(pr.fun+du.fun)),
            "z":pr.x.tolist(),"y":y.tolist(),"u":u.tolist(),
            "z_sum":float(pr.x.sum()),"h":h.tolist(),
            "dual_constraints":(B@y-u).tolist(),
            "dual_objective":float(h@y-u.sum())}
