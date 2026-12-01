import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset

FAMILIES=[[1,2,4,8],[3,12],[1,6,8],[7,8],[15]]

def test_disjoint_support_majorization_numerically():
 rng=np.random.default_rng(404);ch=MarginalReset(4)
 for family in FAMILIES:
  assert all((family[i]&family[j])==0 for i in range(len(family)) for j in range(i))
  for _ in range(4):
   psi=rng.normal(size=16)+1j*rng.normal(size=16);psi/=np.linalg.norm(psi)
   rho=np.outer(psi,psi.conj());w=rng.dirichlet(np.ones(len(family)))
   H=sum(wj*ch.outputs(psi)[mask] for wj,mask in zip(w,family))
   target=sum(wj*ch.targets[:,mask] for wj,mask in zip(w,family))
   gap=np.cumsum(np.linalg.eigvalsh(H)[::-1]-np.sort(target)[::-1])
   assert np.max(gap[:-1])<2e-12
