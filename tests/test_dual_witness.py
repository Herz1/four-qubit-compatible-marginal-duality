import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset
from dual_game import solve_weight_game
from dual_witness_lp import solve_dual_witness

def test_small_dual_witness_matches_full_zero_sum_game():
 rng=np.random.default_rng(1616);ch=MarginalReset(4)
 for k in [1,4,8,12,15]:
  psi=rng.normal(size=16)+1j*rng.normal(size=16);psi/=np.linalg.norm(psi)
  z=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16));u,_=np.linalg.qr(z);P=u[:,:k]@u[:,:k].conj().T
  outputs=ch.outputs(psi)
  c=np.array([np.real(np.einsum("ab,ba->",P,outputs[I])) for I in range(1,16)])
  game=solve_weight_game(c,ch.targets[:,1:],k)
  witness=solve_dual_witness(psi,P,outputs,k)
  assert game["duality_gap"]<3e-7
  assert (witness["margin"]>=-2e-7)==(game["primal_value"]<=2e-7)
  assert abs(witness["sum_z"]-k)<2e-7
  assert witness["z_min"]>-2e-7 and witness["z_max"]<1+2e-7
  assert witness["min_slack"]>=witness["margin"]-2e-7
