"""Test the stronger candidate operator inequality W <= I + 3|psi><psi|."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
RNG=np.random.default_rng(20261222);D=16;MASKS=[14,13,11,7]
OUT=Path(__file__).resolve().parents[1]/"data"

def state(s):
 if s%5==0:
  z=np.zeros(D,complex);z[0]=1/np.sqrt(2);z[15]=1/np.sqrt(2);return z,"GHZ"
 if s%5==1:
  z=np.zeros(D,complex)
  for i in [1,2,4,8]:z[i]=.5
  return z,"W"
 if s%5==2:
  z=np.zeros(D,complex);z[0]=1;return z,"product"
 if s%5==3:
  z=np.zeros(D,complex);z[0]=np.cos(.31);z[15]=np.sin(.31)*np.exp(1j*.7);return z,"unequal-GHZ"
 z=RNG.normal(size=D)+1j*RNG.normal(size=D);return z/np.linalg.norm(z),"haar"

def run(samples=10000):
 ch=MarginalReset(4);best=(-1e9,None);start=time.time()
 for s in range(samples):
  psi,typ=state(s);outs=ch.outputs(psi)
  W=2*sum(outs[m] for m in MASKS);rho=np.outer(psi,psi.conj())
  Dmat=W-np.eye(D)-3*rho;ev=np.linalg.eigvalsh((Dmat+Dmat.conj().T)/2)
  gap=float(ev[-1])
  if gap>best[0]:best=(gap,{"sample":s,"state_type":typ,"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"eigenvalues_difference":ev.tolist()})
  if gap>1e-8:
   (OUT/"stronger_operator_bound_counterexample.json").write_text(json.dumps(best[1],indent=2)+"\n",encoding="utf8");break
  if (s+1)%2000==0:print(json.dumps({"samples":s+1,"best_gap":best[0],"elapsed_s":round(time.time()-start,2)}),flush=True)
 summary={"samples":s+1,"max_operator_gap":best[0],"best":best[1],"seed":20261222,"elapsed_s":round(time.time()-start,2)}
 (OUT/"stronger_operator_bound_sweep.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({"samples":summary["samples"],"max_operator_gap":summary["max_operator_gap"],"elapsed_s":summary["elapsed_s"]},indent=2),flush=True)
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=10000);a=p.parse_args();run(a.samples)
