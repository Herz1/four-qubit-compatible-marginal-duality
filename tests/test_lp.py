import sys,itertools
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import topk_lp

def test_lp_matches_simplex_grid_lower_bound():
 rng=np.random.default_rng(990)
 d=16;m=6;k=3
 b=rng.random((d,m));c=rng.normal(size=m)
 cm=np.tile((c/k)[None,:],(d,1))
 gap,mu=topk_lp(cm,b,k)
 assert abs(mu.sum()-1)<1e-9 and mu.min()>-1e-9
 best=-1e9
 for cuts in itertools.product(range(11),repeat=m-1):
  if sum(cuts)>10:continue
  weights=np.array(list(cuts)+[10-sum(cuts)],float)/10
  value=float(c@weights-np.sort(b@weights)[-k:].sum())
  best=max(best,value)
 assert gap>=best-1e-8

if __name__=='__main__':
 test_lp_matches_simplex_grid_lower_bound();print('PASS LP vs simplex grid')
