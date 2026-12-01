import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset
from dual_witness_lp import dual_marginal_values
from swap_distribution import swap_distribution,swap_moments

def test_joint_swap_distribution_is_nonnegative_and_inverts_moments():
 rng=np.random.default_rng(1919);ch=MarginalReset(4)
 for k in [1,3,8,15]:
  psi=rng.normal(size=16)+1j*rng.normal(size=16);psi/=np.linalg.norm(psi)
  g=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16));u,_=np.linalg.qr(g);P=u[:,:k]@u[:,:k].conj().T
  d=dual_marginal_values(psi,P,ch.outputs(psi));p=swap_distribution(d)
  assert p.min()>-2e-10
  assert abs(p.sum()-k)<2e-9
  assert np.max(np.abs(swap_moments(p)-d))<2e-9
