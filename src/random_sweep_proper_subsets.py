"""Random sweep with nonempty proper subsets only (masks 1..14)."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
RNG=np.random.default_rng(20261209);ALLOWED=np.arange(1,15)
OUT=Path(__file__).resolve().parents[1]/"data"

def state(s):
 if s%5==0:
  z=RNG.normal(size=16)+1j*RNG.normal(size=16);return z/np.linalg.norm(z),"haar"
 if s%5==1:
  z=np.zeros(16,complex);z[0]=1/np.sqrt(2);z[15]=np.exp(1j*RNG.uniform(0,2*np.pi))/np.sqrt(2);return z,"GHZ"
 if s%5==2:
  z=np.zeros(16,complex)
  for i in [1,2,4,8]:z[i]=.5
  return z,"W"
 if s%5==3:
  z=RNG.normal(size=16);return z/np.linalg.norm(z),"real-haar"
 t1,t2=RNG.uniform(0,np.pi/2,2);p1,p2=RNG.uniform(0,2*np.pi,2);z=np.zeros(16,complex)
 for x,y,a in [(0,0,np.cos(t1)),(1,1,np.exp(1j*p1)*np.sin(t1))]:
  for u,v,b in [(0,0,np.cos(t2)),(1,1,np.exp(1j*p2)*np.sin(t2))]:
   z[(x<<3)|(y<<2)|(u<<1)|v]=a*b
 return z,"two-Schmidt-pairs"

def run(samples=50000):
 ch=MarginalReset(4);best=(-1,None);start=time.time()
 for s in range(samples):
  psi,stype=state(s);alpha=[.015,.05,.2,1.,5.][s%5]
  mu=RNG.dirichlet(np.full(len(ALLOWED),alpha))
  w=np.zeros(16);w[ALLOWED]=mu
  outs=ch.outputs(psi);h=np.einsum("i,ijk->jk",w,outs);target=ch.targets@w
  ev=np.linalg.eigvalsh(h)[::-1];tv=np.sort(target)[::-1];gaps=np.cumsum(ev-tv);gap=float(gaps[:-1].max())
  if gap>best[0]:best=(gap,{"sample":s,"state_type":stype,"alpha":alpha,"mu":mu.tolist(),"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"gaps":gaps.tolist()})
  if gap>2e-9:
   (OUT/"proper_subset_counterexample.json").write_text(json.dumps(best[1],indent=2)+"\n",encoding="utf8");break
  if (s+1)%5000==0:print(json.dumps({"samples":s+1,"best_gap":best[0],"elapsed_s":round(time.time()-start,2)}),flush=True)
 summary={"samples":s+1,"best_gap":best[0],"best":best[1],"support":"all nonempty proper subsets, masks 1..14","all_ky_fan_indices":True,"seed":20261209,"elapsed_s":round(time.time()-start,2)}
 (OUT/"proper_subset_sweep.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps(summary),flush=True)
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=50000);a=p.parse_args();run(a.samples)
