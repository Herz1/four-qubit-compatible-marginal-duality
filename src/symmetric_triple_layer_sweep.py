"""Adversarial search for the four-qubit symmetric triple-layer inequality.

W(psi)=sum_{i=1}^4 rho_{[4]\\{i}} tensor I_i.
The open inequality from the compatible-spin-alignment working note is
tr(W(psi)-I)_+ <= 3 for every pure four-qubit state.
"""
import os
os.environ["OMP_NUM_THREADS"]="1";os.environ["OPENBLAS_NUM_THREADS"]="1";os.environ["MKL_NUM_THREADS"]="1"
import argparse,json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset
D=16
MASKS=[14,13,11,7]
RNG=np.random.default_rng(20261221)
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/"data";OUT.mkdir(exist_ok=True)

def random_state():
 z=RNG.normal(size=D)+1j*RNG.normal(size=D)
 return z/np.linalg.norm(z)

def structured_state(s):
 if s%6==0:
  z=np.zeros(D,complex);z[0]=1/np.sqrt(2);z[15]=1/np.sqrt(2);return z,"GHZ"
 if s%6==1:
  z=np.zeros(D,complex)
  for i in [1,2,4,8]:z[i]=.5
  return z,"W"
 if s%6==2:
  z=np.zeros(D,complex);z[0]=1;return z,"product"
 if s%6==3:
  z=np.zeros(D,complex);z[0]=np.cos(.31);z[15]=np.sin(.31)*np.exp(1j*.7);return z,"unequal-GHZ"
 if s%6==4:
  z=random_state();return z,"haar"
 z=RNG.normal(size=D);return z/np.linalg.norm(z),"real-haar"

def build_operator(psi,ch):
 outs=ch.outputs(psi)
 W=2.0*sum(outs[m] for m in MASKS)
 return (W+W.conj().T)/2

def positive_trace(W):
 ev,U=np.linalg.eigh(W)
 active=ev>1.0+1e-11
 return float(np.maximum(ev-1.0,0).sum()),ev,U,active

def seesaw(psi,ch,maxiter=100):
 L=2.0*sum(ch.maps[m] for m in MASKS)
 history=[]
 for it in range(maxiter):
  W=build_operator(psi,ch)
  f,ev,U,active=positive_trace(W)
  P=U[:,active]@U[:,active].conj().T if np.any(active) else np.zeros((D,D),complex)
  A=(L.T@P.reshape(-1)).reshape(D,D)
  A=(A+A.conj().T)/2
  vals,V=np.linalg.eigh(A)
  psi_new=V[:,-1]
  # Align global phase for stable convergence.
  overlap=np.vdot(psi,psi_new)
  if abs(overlap)>0:psi_new*=np.exp(-1j*np.angle(overlap))
  Wnew=build_operator(psi_new,ch)
  fnew=positive_trace(Wnew)[0]
  history.append(fnew)
  if fnew+1e-12<f:
   break
  if np.linalg.norm(psi_new-psi)<1e-10 or abs(fnew-f)<1e-12:
   psi=psi_new;break
  psi=psi_new
 return psi,positive_trace(build_operator(psi,ch))[0],history

def run(samples=2000,starts=200,maxiter=100):
 ch=MarginalReset(4);best=(-1,None);start=time.time();rows=[]
 # First pure random and structured states.
 for s in range(samples):
  if s%3==0:psi,stype=structured_state(s//3)
  else:psi,stype=random_state(),"haar"
  f,ev,U,active=positive_trace(build_operator(psi,ch))
  if f>best[0]:best=(f,{"kind":"direct","sample":s,"state_type":stype,"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"eigenvalues":ev.tolist()})
  if f>3+1e-8:
   (OUT/"triple_layer_counterexample.json").write_text(json.dumps(best[1],indent=2)+"\n",encoding="utf8")
   print(json.dumps({"COUNTEREXAMPLE":True,"value":f,"sample":s}),flush=True);return
  if (s+1)%500==0:print(json.dumps({"direct_samples":s+1,"best":best[0],"elapsed_s":round(time.time()-start,2)}),flush=True)
 # Then seesaw starts.
 for s in range(starts):
  if s%4==0:psi,stype=structured_state(s//4)
  else:psi,stype=random_state(),"haar"
  psi,f,hist=seesaw(psi,ch,maxiter=maxiter)
  if f>best[0]:
   W=build_operator(psi,ch);ev=np.linalg.eigvalsh(W)
   best=(f,{"kind":"seesaw","sample":s,"state_type":stype,"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"eigenvalues":ev.tolist(),"history":hist})
  if f>3+1e-8:
   (OUT/"triple_layer_counterexample.json").write_text(json.dumps(best[1],indent=2)+"\n",encoding="utf8")
   print(json.dumps({"COUNTEREXAMPLE":True,"value":f,"sample":s}),flush=True);return
  if (s+1)%25==0:print(json.dumps({"seesaw_starts":s+1,"best":best[0],"elapsed_s":round(time.time()-start,2)}),flush=True)
 summary={"direct_samples":samples,"seesaw_starts":starts,"maxiter":maxiter,"best_value":best[0],"gap_to_3":best[0]-3,"best":best[1],"seed":20261221,"elapsed_s":round(time.time()-start,2)}
 (OUT/"triple_layer_sweep.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
 print(json.dumps({k:v for k,v in summary.items() if k!="best"},indent=2),flush=True)

if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=2000);p.add_argument("--starts",type=int,default=200);p.add_argument("--maxiter",type=int,default=100);a=p.parse_args();run(a.samples,a.starts,a.maxiter)
