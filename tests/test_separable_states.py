import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset

def product_state(rng):
 factors=[]
 for _ in range(4):
  z=rng.normal(size=2)+1j*rng.normal(size=2);z/=np.linalg.norm(z);factors.append(z)
 psi=factors[0]
 for v in factors[1:]:psi=np.kron(psi,v)
 return psi

def test_product_inputs_have_exactly_aligned_spectrum():
 rng=np.random.default_rng(2221);ch=MarginalReset(4)
 for _ in range(20):
  psi=product_state(rng);mu=rng.dirichlet(np.full(16,.4))
  H=np.einsum("i,ijk->jk",mu,ch.outputs(psi))
  T=np.diag(ch.targets@mu)
  assert np.max(np.abs(np.linalg.eigvalsh(H)-np.linalg.eigvalsh(T)))<3e-12

def test_fully_separable_mixtures_satisfy_majorization():
 rng=np.random.default_rng(2222);ch=MarginalReset(4);maps=ch.maps
 for _ in range(20):
  count=5;weights=rng.dirichlet(np.ones(count));rho=np.zeros((16,16),complex)
  for w in weights:
   psi=product_state(rng);rho+=w*np.outer(psi,psi.conj())
  mu=rng.dirichlet(np.full(16,.5))
  H=np.zeros((16,16),complex)
  for mask in range(16):
   H+=mu[mask]*(maps[mask]@rho.reshape(-1)).reshape(16,16)
  target=ch.targets@mu
  ev=np.linalg.eigvalsh((H+H.conj().T)/2)[::-1]
  tv=np.sort(target)[::-1]
  assert np.max(np.cumsum(ev-tv)[:-1])<3e-12
