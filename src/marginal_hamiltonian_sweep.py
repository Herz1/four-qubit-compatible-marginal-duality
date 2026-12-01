"""Direct search of the equivalent marginal-Hamiltonian inequality."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
RNG=np.random.default_rng(20261214);D=16
COVER=np.array([[(J&A)==J for A in range(D)] for J in range(D)],float)

def make_state(s):
 if s%5==0:
  z=RNG.normal(size=D)+1j*RNG.normal(size=D);return z/np.linalg.norm(z),"haar"
 if s%5==1:
  z=np.zeros(D,complex);z[0]=1/np.sqrt(2);z[15]=np.exp(1j*RNG.uniform(0,2*np.pi))/np.sqrt(2);return z,"GHZ"
 if s%5==2:
  z=np.zeros(D,complex)
  for i in [1,2,4,8]:z[i]=.5
  return z,"W"
 if s%5==3:
  z=np.zeros(D,complex);z[0]=1;return z,"product"
 z=RNG.normal(size=D);return z/np.linalg.norm(z),"real-haar"

def evaluate(psi,y,ch):
 outs=ch.outputs(psi)
 M=np.zeros((D,D),complex)
 for A in range(D):
  I=15^A
  M+=y[A]*(2**A.bit_count())*outs[I]
 g=COVER@y;pen=float(np.maximum(g-1,0).sum())
 ev=np.linalg.eigvalsh((M+M.conj().T)/2)[::-1]
 sums=np.cumsum(ev[:15])
 weak=sums-np.arange(1,16)-pen
 v=np.sort(np.maximum(g,1.0))[::-1]
 strong=sums-np.cumsum(v[:15])
 prod=np.sort(g)[::-1]
 product=sums-np.cumsum(prod[:15])
 return M,{"penalty":pen,"g":g.tolist(),"gaps":weak.tolist(),"max_gap":float(weak.max()),
           "strong_gaps":strong.tolist(),"max_strong_gap":float(strong.max()),
           "product_gaps":product.tolist(),"max_product_gap":float(product.max()),
           "worst_k":int(np.argmax(weak)+1),"worst_strong_k":int(np.argmax(strong)+1),
           "worst_product_k":int(np.argmax(product)+1)}

def run(samples=30000):
 ch=MarginalReset(4);best=(-1e99,None);start=time.time()
 for s in range(samples):
  psi,stype=make_state(s)
  alpha=[.02,.1,.5,1.,5.][s%5]
  y=RNG.dirichlet(np.full(D,alpha))*RNG.lognormal(0,1.3)
  M,out=evaluate(psi,y,ch)
  score=max(out["max_gap"],out["max_strong_gap"],out["max_product_gap"])
  if score>best[0]:
   vals,U=np.linalg.eigh(M);k=out["worst_k"];P=U[:,-k:]@U[:,-k:].conj().T
   best=(score,{"sample":s,"state_type":stype,"alpha":alpha,"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"y":y.tolist(),"P":P.real.tolist(),"evaluation":out})
  if max(out["max_gap"],out["max_strong_gap"],out["max_product_gap"])>2e-8:
   (Path(__file__).resolve().parents[1]/"data"/"marginal_hamiltonian_counterexample.json").write_text(json.dumps(best[1],indent=2)+"\n",encoding="utf8");break
  if (s+1)%3000==0:print(json.dumps({"samples":s+1,"best_gap":best[0],"elapsed_s":round(time.time()-start,2)}),flush=True)
 summary={"samples":s+1,"best_gap":best[0],"best":best[1],"seed":20261214,"elapsed_s":round(time.time()-start,2)}
 (Path(__file__).resolve().parents[1]/"data"/"marginal_hamiltonian_sweep.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({"samples":summary["samples"],"best_gap":summary["best_gap"],"best_k":best[1]["evaluation"]["worst_k"],"elapsed_s":summary["elapsed_s"]},indent=2),flush=True)
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=30000);a=p.parse_args();run(a.samples)
