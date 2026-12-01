"""Compare downward-flow certificates with the exact dual witness LP."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
from dual_witness_lp import dual_marginal_values,solve_dual_witness
from poset_flow import mobius_from_h,solve_downward_flow
RNG=np.random.default_rng(20261212)

def run(samples=50):
 ch=MarginalReset(4);rows=[]
 for s in range(samples):
  psi=RNG.normal(size=16)+1j*RNG.normal(size=16);psi/=np.linalg.norm(psi);k=1+s%15
  g=RNG.normal(size=(16,16))+1j*RNG.normal(size=(16,16));u,_=np.linalg.qr(g);P=u[:,:k]@u[:,:k].conj().T
  d=dual_marginal_values(psi,P,ch.outputs(psi));h=np.array([d[15^A] for A in range(16)])
  m=mobius_from_h(h);flow=solve_downward_flow(m);dual=solve_dual_witness(psi,P,ch.outputs(psi),k)
  rows.append({"sample":s,"k":k,"flow_success":flow["success"],"dual_margin":dual["margin"],
               "m_min":float(m.min()),"m_max":float(m.max()),"flow":flow})
 summary={"samples":samples,"flow_success_count":sum(r["flow_success"] for r in rows),
          "dual_feasible_count":sum(r["dual_margin"]>=-1e-8 for r in rows),"records":rows,"seed":20261212}
 root=Path(__file__).resolve().parents[1];(root/"data"/"poset_flow_sweep.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({k:v for k,v in summary.items() if k!="records"},indent=2))
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=50);a=p.parse_args();run(a.samples)
