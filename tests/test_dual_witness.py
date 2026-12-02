import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset
from dual_game import solve_weight_game
from dual_witness_lp import A,SCALES,dual_marginal_values,solve_witness_from_d

def test_normalized_witness_equals_negative_weight_game():
    rng=np.random.default_rng(1616); ch=MarginalReset(4)
    for k in (1,4,8,12,15):
        psi=rng.normal(size=16)+1j*rng.normal(size=16)
        psi/=np.linalg.norm(psi)
        mat=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
        u,_=np.linalg.qr(mat); P=u[:,:k]@u[:,:k].conj().T
        d=dual_marginal_values(psi,P,ch.outputs(psi))
        game=solve_weight_game(d[1:]*SCALES[1:],ch.targets[:,1:],k)
        witness=solve_witness_from_d(d,k,normalized=True)
        assert game["duality_gap"]<3e-8
        assert abs(witness["margin"]+game["primal_value"])<3e-8
        assert abs(witness["sum_z"]-k)<3e-8
        assert min(witness["normalized_slacks"])>=witness["margin"]-3e-8

def test_infeasible_synthetic_moments_detect_sign_and_scaling():
    # Deliberately nonphysical data: the full marginal demands z_empty >= 5/4.
    d=np.zeros(16); d[0]=5; d[15]=1.25
    B=A[1:].T*SCALES[1:]
    game=solve_weight_game(d[1:]*SCALES[1:],B,5)
    normalized=solve_witness_from_d(d,5,normalized=True)
    raw=solve_witness_from_d(d,5,normalized=False)
    assert game["primal_value"]>=0.25-1e-8
    assert abs(normalized["margin"]+game["primal_value"])<1e-8
    assert raw["margin"]<0 and normalized["margin"]<0

def test_subset_mask_and_tensor_basis_conventions():
    ch=MarginalReset(4)
    for x in range(16):
        mask=int(format(x,"04b")[::-1],2)
        assert np.array_equal(ch.targets[x,:],A[:,mask]*SCALES)
