"""Stress-test whether Möbius coefficients themselves form a capped witness."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
from dual_witness_lp import dual_marginal_values
RNG=np.random.default_rng(20261216)

def mobius(h):
 return np.array([sum(((-1)**((J^A).bit_count()))*h[A] for A in range(16) if (A&J)==A) for J in range(16)])

def state(s):
 if s%4==0:
  z=RNG.normal(size=16)+1j*RNG.normal(size=16);return z/np.linalg.norm(z)
 if s%4==1:
  z=np.zeros(16,complex);z[0]=1/np.sqrt(2);z[15]=np.exp(1j*RNG.uniform(0,2*np.pi))/np.sqrt(2);return z
 if s%4==2:
  z=np.zeros(16,complex)
  for i in [1,2,4,8]:z[i]=.5
  return z
 z=RNG.normal(size=16);return z/np.linalg.norm(z)

def run(samples=2000):
 ch=MarginalReset(4);mins=1e9;maxs=-1e9;worstlo=None;worsthi=None;negative=over=0;start=time.time()
 for s in range(samples):
  psi=state(s);k=1+s%15
  g=RNG.normal(size=(16,16))+1j*RNG.normal(size=(16,16));u,_=np.linalg.qr(g);P=u[:,:k]@u[:,:k].conj().T
  d=dual_marginal_values(psi,P,ch.outputs(psi));h=np.array([d[15^A] for A in range(16)]);m=mobius(h)
  lo=float(m.min());hi=float(m.max())
  if lo<mins:mins=lo;worstlo={"sample":s,"k":k,"m":m.tolist(),"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"P_real":P.real.tolist(),"P_imag":P.imag.tolist()}
  if hi>maxs:maxs=hi;worsthi={"sample":s,"k":k,"m":m.tolist(),"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"P_real":P.real.tolist(),"P_imag":P.imag.tolist()}
  negative+=int((m<-1e-8).sum());over+=int((m>1+1e-8).sum())
  if (s+1)%500==0:print(json.dumps({"samples":s+1,"min_m":mins,"max_m":maxs,"negative":negative,"over1":over,"elapsed_s":round(time.time()-start,2)}),flush=True)
 summary={"samples":samples,"min_m":mins,"max_m":maxs,"negative_count":negative,"over1_count":over,"worst_negative":worstlo,"worst_over1":worsthi,"seed":20261216,"elapsed_s":round(time.time()-start,2)}
 (Path(__file__).resolve().parents[1]/"data"/"mobius_capped_witness_sweep.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({k:v for k,v in summary.items() if k not in ["worst_negative","worst_over1"]},indent=2),flush=True)
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=2000);a=p.parse_args();run(a.samples)
