import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset
from dual_witness_lp import dual_marginal_values
from cover_dual import solve_cover_mass

def test_boolean_lattice_cover_primal_dual():
 rng=np.random.default_rng(1717);ch=MarginalReset(4);k=6
 psi=rng.normal(size=16)+1j*rng.normal(size=16);psi/=np.linalg.norm(psi)
 z=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16));u,_=np.linalg.qr(z);P=u[:,:k]@u[:,:k].conj().T
 d=dual_marginal_values(psi,P,ch.outputs(psi))
 out=solve_cover_mass(d)
 assert out["duality_gap"]<2e-8
 assert out["cover_mass"]>=k-2e-8
 assert abs(out["z_sum"]-out["cover_mass"])<2e-8
 assert max(out["dual_constraints"])<=1+2e-8
