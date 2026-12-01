import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset

PAIR_MASKS=[3,5,6,9,10,12]

def test_pair_target_formula_for_all_basis_strings():
 ch=MarginalReset(4)
 for x in range(16):
  zeros=[i for i in range(4) if ((x>>(3-i))&1)==0]
  for mask in PAIR_MASKS:
   subset=[i for i in range(4) if mask&(1<<i)]
   expected=.25 if all(i in zeros for i in subset) else 0.
   assert abs(ch.targets[x,mask]-expected)<1e-15

def test_complementary_pair_spectra_for_pure_states():
 rng=np.random.default_rng(114)
 psi=rng.normal(size=16)+1j*rng.normal(size=16);psi/=np.linalg.norm(psi)
 rho=np.outer(psi,psi.conj())
 pairs=[(0b0011,0b1100),(0b0101,0b1010),(0b1001,0b0110)]
 for a,b in pairs:
  ra=(ch:=MarginalReset(4)).outputs(psi)[a]
  rb=ch.outputs(psi)[b]
  ea=np.linalg.eigvalsh(ra);eb=np.linalg.eigvalsh(rb)
  assert np.max(np.abs(ea-eb))<2e-13
