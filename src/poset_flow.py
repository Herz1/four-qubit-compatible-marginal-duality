"""Downward-flow formulation of a Boolean-lattice Möbius majorant."""
from itertools import combinations
import numpy as np
from scipy.optimize import linprog

D=16
EDGES=[]
for K in range(D):
 for i in range(4):
  bit=1<<i
  if K&bit:EDGES.append((K,K^bit))

def mobius_from_h(h):
 m=np.zeros(D)
 for J in range(D):
  m[J]=sum(((-1)**((J^A).bit_count()))*h[A] for A in range(D) if (A&J)==A)
 return m

def solve_downward_flow(m):
 m=np.asarray(m,float)
 # Variables: 16 final node masses z, then one nonnegative flow per cover edge K -> K\{i}.
 ne=len(EDGES);nv=D+ne
 Aeq=np.zeros((D,nv));beq=m.copy()
 for J in range(D):Aeq[J,J]=1.
 for e,(K,J) in enumerate(EDGES):
  Aeq[J,D+e]-=1. # inflow to J
  Aeq[K,D+e]+=1. # outflow from K
 bounds=[(0.,1.)]*D+[(0.,None)]*ne
 res=linprog(np.r_[np.zeros(D),np.ones(ne)*1e-9],A_eq=Aeq,b_eq=beq,
             bounds=bounds,method="highs")
 if not res.success:
  return {"success":False,"message":res.message}
 z=res.x[:D];f=res.x[D:]
 flows=[{"from":K,"to":J,"amount":float(f[e])} for e,(K,J) in enumerate(EDGES) if f[e]>1e-9]
 return {"success":True,"z":z.tolist(),"flows":flows,"sum_z":float(z.sum()),
         "rank_flow":[float(sum(f[e] for e,(K,J) in enumerate(EDGES) if K.bit_count()==r)) for r in range(1,5)],
         "max_balance_residual":float(np.max(np.abs(Aeq@res.x-beq)))}
