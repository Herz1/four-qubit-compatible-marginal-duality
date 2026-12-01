"""Sample dual fractional-cover witnesses and identify active subset patterns."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
from dual_witness_lp import dual_marginal_values
from cover_dual import solve_cover_mass
RNG=np.random.default_rng(1818)

def run(samples=60):
 ch=MarginalReset(4);rows=[]
 for s in range(samples):
  psi=RNG.normal(size=16)+1j*RNG.normal(size=16);psi/=np.linalg.norm(psi)
  k=1+s%15;g=RNG.normal(size=(16,16))+1j*RNG.normal(size=(16,16));u,_=np.linalg.qr(g);P=u[:,:k]@u[:,:k].conj().T
  d=dual_marginal_values(psi,P,ch.outputs(psi));out=solve_cover_mass(d)
  y=np.array(out["y"]);uvec=np.array(out["u"])
  rows.append({"sample":s,"k":k,"tau_minus_k":out["cover_mass"]-k,
               "y_support":[i for i,v in enumerate(y) if v>1e-8],
               "y_by_size":[float(y[[i for i in range(16) if i.bit_count()==r]].sum()) for r in range(5)],
               "u_support":[i for i,v in enumerate(uvec) if v>1e-8],
               "y":y.tolist(),"u":uvec.tolist()})
 summary={"samples":samples,"records":rows,"seed":1818}
 p=Path(__file__).resolve().parents[1]/"data"/"cover_dual_samples.json";p.write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({"samples":samples,"max_tau_minus_k":max(r["tau_minus_k"] for r in rows),
                   "min_tau_minus_k":min(r["tau_minus_k"] for r in rows),
                   "avg_y_support":sum(len(r["y_support"]) for r in rows)/samples,
                   "size_sums":[sum(r["y_by_size"][i] for r in rows)/samples for i in range(5)]},indent=2))
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=60);a=p.parse_args();run(a.samples)
