"""Large direct feasibility sweep of the 16-variable dual witness LP."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
from dual_witness_lp import solve_dual_witness
RNG=np.random.default_rng(20261219);D=16

def make_state(s):
 if s%6==0:
  z=RNG.normal(size=D)+1j*RNG.normal(size=D);return z/np.linalg.norm(z),"haar"
 if s%6==1:
  z=np.zeros(D,complex);z[0]=1/np.sqrt(2);z[15]=np.exp(1j*RNG.uniform(0,2*np.pi))/np.sqrt(2);return z,"GHZ"
 if s%6==2:
  z=np.zeros(D,complex)
  for i in [1,2,4,8]:z[i]=.5
  return z,"W"
 if s%6==3:
  z=np.zeros(D,complex);z[0]=1;return z,"product"
 if s%6==4:
  z=np.zeros(D,complex);z[0]=np.cos(.37);z[15]=np.sin(.37)*np.exp(1j*.8);return z,"GHZ-unequal"
 z=RNG.normal(size=D);return z/np.linalg.norm(z),"real-haar"

def run(samples=3000):
 ch=MarginalReset(4);worst=(1e9,None);failures=[];margins=[];start=time.time()
 for s in range(samples):
  psi,stype=make_state(s)
  k=1+(s%15)
  if s%3==0:
   # random rank-k subspace
   g=RNG.normal(size=(D,D))+1j*RNG.normal(size=(D,D));u,_=np.linalg.qr(g);P=u[:,:k]@u[:,:k].conj().T
  elif s%3==1:
   # projector containing rho
   g=RNG.normal(size=(D,D))+1j*RNG.normal(size=(D,D));g[:,0]=psi;u,_=np.linalg.qr(g);P=u[:,:k]@u[:,:k].conj().T
  else:
   # projector orthogonal to rho where possible
   g=RNG.normal(size=(D,D))+1j*RNG.normal(size=(D,D));g[:,0]=psi;u,_=np.linalg.qr(g);P=u[:,1:k+1]@u[:,1:k+1].conj().T if k<16 else np.eye(D)
  cert=solve_dual_witness(psi,P,ch.outputs(psi),k);m=cert["margin"];margins.append(m)
  if m<worst[0]:worst=(m,{"sample":s,"state_type":stype,"k":k,"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"P_real":P.real.tolist(),"P_imag":P.imag.tolist(),"certificate":cert})
  if m < -2e-8:
   failures.append(worst[1]);break
  if (s+1)%500==0:print(json.dumps({"samples":s+1,"min_margin":float(min(margins)),"failures":len(failures),"elapsed_s":round(time.time()-start,2)}),flush=True)
 summary={"samples":s+1,"min_margin":float(min(margins)),"max_margin":float(max(margins)),
          "failure_count":len(failures),"worst":worst[1],"seed":20261219,"elapsed_s":round(time.time()-start,2)}
 (Path(__file__).resolve().parents[1]/"data"/"dual_witness_stress.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({k:v for k,v in summary.items() if k!="worst"},indent=2),flush=True)
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=3000);a=p.parse_args();run(a.samples)
