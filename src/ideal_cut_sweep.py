"""Enumerate Boolean-lattice ideals and test the exact downward-flow cut conditions."""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
from dual_witness_lp import dual_marginal_values
from poset_flow import mobius_from_h,solve_downward_flow
RNG=np.random.default_rng(20261217)
D=16

def ideals():
 # Enumerate antichains by testing all subsets of B4; 2^16 candidates is cheap.
 antichains=[]
 for mask in range(1<<D):
  elems=[i for i in range(D) if mask&(1<<i)]
  if all(not ((a&b)==a or (a&b)==b) for ix,a in enumerate(elems) for b in elems[ix+1:]):
   antichains.append(elems)
 upper=[]
 for anti in antichains:
  U=[J for J in range(D) if any((a&J)==a for a in anti)]
  upper.append(U)
 # Deduplicate generated ideals.
 uniq={tuple(U) for U in upper}
 return [list(x) for x in sorted(uniq,key=lambda x:(len(x),x))]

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

def run(samples=1000):
 ch=MarginalReset(4);U=ideals();L=[sorted(set(range(D))-set(u)) for u in U]
 print(json.dumps({"ideal_count":len(U)}),flush=True)
 min_upper=1e9;max_lower=-1e9;badU=None;badL=None;flowfails=0;start=time.time()
 for s in range(samples):
  psi=state(s);k=1+s%15
  g=RNG.normal(size=(D,D))+1j*RNG.normal(size=(D,D));v,_=np.linalg.qr(g);P=v[:,:k]@v[:,:k].conj().T
  d=dual_marginal_values(psi,P,ch.outputs(psi));h=np.array([d[15^A] for A in range(D)]);m=mobius_from_h(h)
  valsU=[float(m[u].sum()) for u in U]
  valsL=[float(m[l].sum()-len(l)) for l in L]
  if min(valsU)<min_upper:min_upper=min(valsU);badU={"sample":s,"k":k,"ideal":U[int(np.argmin(valsU))],"value":min_upper,"m":m.tolist()}
  if max(valsL)>max_lower:max_lower=max(valsL);badL={"sample":s,"k":k,"ideal":L[int(np.argmax(valsL))],"value":max_lower,"m":m.tolist()}
  flow=solve_downward_flow(m)
  if not flow["success"]:flowfails+=1
  if (s+1)%100==0:print(json.dumps({"samples":s+1,"min_upper":min_upper,"max_lower":max_lower,"flowfails":flowfails,"elapsed_s":round(time.time()-start,2)}),flush=True)
 summary={"samples":samples,"ideal_count":len(U),"min_upper_ideal_sum":min_upper,"max_lower_ideal_excess":max_lower,"flow_failures":flowfails,"worst_upper":badU,"worst_lower":badL,"seed":20261217,"elapsed_s":round(time.time()-start,2)}
 (Path(__file__).resolve().parents[1]/"data"/"ideal_cut_sweep.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({k:v for k,v in summary.items() if k not in ["worst_upper","worst_lower"]},indent=2),flush=True)
if __name__=="__main__":
 import argparse
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=1000);a=p.parse_args();run(a.samples)
