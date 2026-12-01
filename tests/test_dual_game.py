import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from dual_game import solve_weight_game

def test_primal_dual_zero_sum_game_certificate():
 rng=np.random.default_rng(1515)
 d,m,k=8,4,3
 c=rng.normal(size=m);B=rng.random((d,m))
 out=solve_weight_game(c,B,k)
 assert out["duality_gap"]<2e-8
 assert abs(out["q_sum"]-1)<2e-8
 assert out["q_min"]>-2e-8
 assert out["dual_max_component"]<=out["dual_value"]+2e-8
 assert out["primal_constraint_residual"]<2e-8
 assert out["dual_constraint_residual"]<2e-8
