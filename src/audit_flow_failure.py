"""Reproduce the lone downward-flow cut violation and test the exact cover LP."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
from dual_witness_lp import dual_marginal_values,solve_dual_witness
from cover_dual import solve_cover_mass
from poset_flow import mobius_from_h,solve_downward_flow
RNG=np.random.default_rng(20261217);D=16

def state(s):
 if s%4==0:
  z=RNG.normal(size=D)+1j*RNG.normal(size=D);return z/np.linalg.norm(z)
 if s%4==1:
  z=np.zeros(D,complex);z[0]=1/np.sqrt(2);z[15]=np.exp(1j*RNG.uniform(0,2*np.pi))/np.sqrt(2);return z
 if s%4==2:
  z=np.zeros(D,complex)
  for i in [1,2,4,8]:z[i]=.5
  return z
 z=RNG.normal(size=D);return z/np.linalg.norm(z)

def run():
 ch=MarginalReset(4);row=None
 for s in range(166):
  psi=state(s);k=1+s%15
  g=RNG.normal(size=(D,D))+1j*RNG.normal(size=(D,D));u,_=np.linalg.qr(g);P=u[:,:k]@u[:,:k].conj().T
  if s==165:
   outs=ch.outputs(psi);d=dual_marginal_values(psi,P,outs);h=np.array([d[15^A] for A in range(16)]);m=mobius_from_h(h)
   cover=solve_cover_mass(d);wit=solve_dual_witness(psi,P,outs,k);flow=solve_downward_flow(m)
   row={"sample":s,"k":k,"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"P_real":P.real.tolist(),"P_imag":P.imag.tolist(),"d":d.tolist(),"h":h.tolist(),"m":m.tolist(),"cover":cover,"witness":wit,"flow":flow}
   break
 p=Path(__file__).resolve().parents[1]/"data"/"flow_counterexample_audit.json";p.write_text(json.dumps(row,indent=2)+"\n",encoding="utf8")
 print(json.dumps({"flow_success":flow["success"],"cover_mass":cover["cover_mass"],"cover_duality_gap":cover["duality_gap"],"witness_margin":wit["margin"],"witness_min_slack":wit["min_slack"],"witness_success":wit["success"],"m_min":float(m.min()),"m_max":float(m.max())},indent=2))
if __name__=="__main__":run()
