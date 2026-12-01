import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset

def test_universal_endpoint_kyfan_inequalities_k1_and_k15():
 rng=np.random.default_rng(20261218);ch=MarginalReset(4)
 for _ in range(40):
  psi=rng.normal(size=16)+1j*rng.normal(size=16);psi/=np.linalg.norm(psi)
  mu=rng.dirichlet(np.full(16,.3));outs=ch.outputs(psi)
  H=np.einsum("i,ijk->jk",mu,outs);target=ch.targets@mu
  ev=np.linalg.eigvalsh((H+H.conj().T)/2)
  tv=np.sort(target)
  assert ev[-1]<=tv[-1]+2e-12
  assert ev[1:].sum()<=tv[1:].sum()+2e-12
  assert abs(ev.sum()-tv.sum())<2e-12
