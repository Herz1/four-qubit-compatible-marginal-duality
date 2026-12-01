"""Structured random search over compatible pure four-qubit marginals.

This is exploratory numerical evidence only. It tests every Ky Fan index and
includes all nonempty subsets, in particular the full four-body term.
"""
import os
os.environ["OMP_NUM_THREADS"]="1"
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import json,time
from pathlib import Path
import numpy as np
from search_general_weights import MarginalReset

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"data";OUT.mkdir(exist_ok=True)
RNG=np.random.default_rng(20261203)

def haar_state():
    z=RNG.normal(size=16)+1j*RNG.normal(size=16)
    return z/np.linalg.norm(z)

def ghz_state(phase=0.0):
    x=np.zeros(16,complex);x[0]=1/np.sqrt(2);x[15]=np.exp(1j*phase)/np.sqrt(2);return x

def w_state():
    x=np.zeros(16,complex)
    for i in [1,2,4,8]:x[i]=.5
    return x

def bell_pair_product(theta,phi):
    # |psi> = (cos(theta)|00> + exp(i phi)sin(theta)|11>) tensor |Phi+>
    a=np.cos(theta);b=np.exp(1j*phi)*np.sin(theta)
    x=np.zeros(16,complex)
    # Pairing (0,1)|(2,3), computational order q0 q1 q2 q3
    x[0]=a/np.sqrt(2);x[3]=a/np.sqrt(2)
    x[12]=b/np.sqrt(2);x[15]=b/np.sqrt(2)
    return x

def weights():
    m=15
    alpha=[.015,.05,.2,1.,5.]
    for a in alpha:
        yield RNG.dirichlet(np.full(m,a)),f"dirichlet-{a}"
    # Cardinality-restricted supports, but with arbitrary coefficients.
    for size in [1,2,3,4]:
        ids=np.array([i for i in range(1,16) if i.bit_count()==size])
        for a in [.02,.2,2.]:
            mu=np.zeros(16);mu[ids]=RNG.dirichlet(np.full(len(ids),a))
            yield mu[1:],f"size-{size}-alpha-{a}"
    # Supports chosen uniformly, then sparse or balanced weights.
    for a in [.03,.5,3.]:
        ids=RNG.choice(np.arange(1,16),size=int(RNG.integers(2,16)),replace=False)
        mu=np.zeros(16);mu[ids]=RNG.dirichlet(np.full(len(ids),a))
        yield mu[1:],f"random-support-alpha-{a}"

def run(samples=50000):
    ch=MarginalReset(4);best=(-1,None);tested=0;start=time.time()
    rows=[]
    for s in range(samples):
        mode=s%4
        if mode==0:psi=haar_state(); state_type="haar"
        elif mode==1:psi=ghz_state(RNG.uniform(0,2*np.pi));state_type="ghz"
        elif mode==2:psi=w_state();state_type="W"
        else:psi=bell_pair_product(RNG.uniform(0,np.pi/2),RNG.uniform(0,2*np.pi));state_type="bell-pair-product"
        if s<60:
            # Sweep every weight family once for each structured state type.
            gen=list(weights());mu,weight_type=gen[s%len(gen)]
        else:
            ids=np.arange(1,16)
            a=[.015,.05,.2,1.,5.][(s//4)%5]
            mu=RNG.dirichlet(np.full(15,a));weight_type=f"dirichlet-{a}"
            if s%7==0:
                size=int(RNG.integers(1,5));sub=ids[[i.bit_count()==size for i in ids]]
                mu0=np.zeros(16);mu0[sub]=RNG.dirichlet(np.full(len(sub),a));mu=mu0[1:]
        outs=ch.outputs(psi)
        h=np.einsum("i,ijk->jk",mu,outs[1:])
        target=ch.targets[:,1:]@mu
        ev=np.linalg.eigvalsh(h)[::-1]
        tv=np.sort(target)[::-1]
        gaps=np.cumsum(ev-tv)
        g=float(gaps[:-1].max())
        tested+=1
        if g>best[0]:best=(g,{"sample":s,"state_type":state_type,"weight_type":weight_type,"mu":mu.tolist(),"psi_real":psi.real.tolist(),"psi_imag":psi.imag.tolist(),"gaps":gaps.tolist()})
        if g>2e-9:
            (OUT/"random_counterexample_candidate.json").write_text(json.dumps(best[1],indent=2)+"\n",encoding="utf8")
            break
        if (s+1)%5000==0:
            rows.append({"samples":s+1,"best_gap":best[0],"elapsed_s":round(time.time()-start,3)})
            print(json.dumps(rows[-1]),flush=True)
    summary={"samples":tested,"best_gap":best[0],"best":best[1],"check":"all Ky Fan indices; 15 nonempty subsets including full set","seed":20261203,"elapsed_s":round(time.time()-start,3)}
    (OUT/"random_sweep_summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
    print(json.dumps(summary),flush=True)

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--samples",type=int,default=50000);a=p.parse_args()
    run(a.samples)
