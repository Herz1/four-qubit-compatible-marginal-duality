"""Adversarial search for n=4 compatible-marginal spin alignment.

This is exploratory only. It includes all 15 nonempty subsets, including the
full four-body marginal. The empty-subset term is a scalar identity shared by
both sides and can be removed without affecting any Ky Fan gap.
"""
import os
os.environ["OMP_NUM_THREADS"]="1"
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import argparse, json, time, math
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"data"; OUT.mkdir(exist_ok=True)
RNG=np.random.default_rng(20261202)

def emit(event, **kw):
    row={"event":event,"elapsed_s":round(time.time()-T0,3),**kw}
    print(json.dumps(row),flush=True)
    with (OUT/"search_log.jsonl").open("a",encoding="utf8") as f:
        f.write(json.dumps(row)+"\n")

class MarginalReset:
    """Superoperators rho -> Tr_{I^c}(rho) tensor (I/2)^{I^c}."""
    def __init__(self,n=4):
        self.n=n; self.d=1<<n
        d=self.d; self.maps=[]; self.targets=[]
        for mask in range(1<<n):
            keep=[i for i in range(n) if mask&(1<<i)]
            reset=[i for i in range(n) if not mask&(1<<i)]
            order=keep+reset; inv=np.argsort(order)
            perm=order+[i+n for i in order]
            invperm=list(inv)+[i+n for i in inv]
            dk=1<<len(keep); dr=1<<len(reset)
            qdiag=np.full(dr,1/dr)
            tensor=np.zeros((d,d,d,d),float)
            for x in range(d):
                for y in range(d):
                    rho=np.zeros((d,d),float); rho[x,y]=1
                    v=rho.reshape([2]*(2*n)).transpose(perm).reshape(dk,dr,dk,dr)
                    partial=np.einsum("abcb->ac",v)
                    embedded=np.einsum("ac,bd->abcd",partial,np.diag(qdiag))
                    out=embedded.reshape([2]*(2*n)).transpose(invperm).reshape(d,d)
                    tensor[:,:,x,y]=out
            s=tensor.reshape(d*d,d*d)
            self.maps.append(s)
            self.targets.append(s[:,0].reshape(d,d).diagonal())
        self.maps=np.asarray(self.maps)
        self.targets=np.real(np.asarray(self.targets).T)
        assert np.allclose(self.maps[-1],np.eye(d*d))
        assert np.allclose(self.targets.sum(axis=0),1)

    def outputs(self,psi):
        rho=np.outer(psi,psi.conj())
        return (self.maps@rho.reshape(-1)).reshape((-1,self.d,self.d))

_SUBSET_CACHE={}
def topk_lp(cmat,bmat,k):
    # Exact max_mu min_{|S|=k} mu.(c-b_S) LP.
    d,m=bmat.shape
    subsets=list(combinations(range(d),k))
    S=np.zeros((len(subsets),d),float)
    for j,ix in enumerate(subsets):S[j,list(ix)]=1.
    c=cmat[:k].sum(axis=0)
    G=c[None,:]-S@bmat
    aub=np.c_[-G,np.ones(len(subsets))]
    obj=np.r_[np.zeros(m),-1.]
    eq=np.r_[np.ones(m),0.][None,:]
    res=linprog(obj,A_ub=aub,b_ub=np.zeros(len(subsets)),
                A_eq=eq,b_eq=[1.],bounds=[(0.,None)]*m+[(None,None)],method="highs")
    if not res.success:raise RuntimeError(res.message)
    return float(res.x[-1]),res.x[:m]

def run(starts=48,maxiter=100,seed=20261202):
    global RNG
    RNG=np.random.default_rng(seed)
    ch=MarginalReset(4);d=16
    allowed=np.arange(1,16)  # all nonempty subsets, including the full set
    b=ch.targets[:,allowed]
    total=0;best_global=(-1,None)
    for k in range(1,d):
        best=-1.0; bestrow=None
        for s in range(starts):
            # Crucial: initialize the Ky Fan projector independently, not as
            # the top-k space of an already chosen (rho,mu) pair.
            z=RNG.normal(size=(d,d))+1j*RNG.normal(size=(d,d))
            qmat,_=np.linalg.qr(z)
            basis=qmat[:,:k]
            project=basis@basis.conj().T
            vec=RNG.normal(size=d)+1j*RNG.normal(size=d);vec/=np.linalg.norm(vec)
            mu=np.zeros(16);mu[allowed]=RNG.dirichlet(np.ones(len(allowed)))
            last=None
            for it in range(maxiter):
                outs=ch.outputs(vec)
                c=np.array([float(np.real(np.einsum("ab,ba->",project,outs[m]))) for m in allowed])
                cm=np.tile((c/k)[None,:],(d,1))
                lp_gap,mu=topk_lp(cm,b,k)
                mu_full=np.zeros(1<<4);mu_full[allowed]=mu
                maps=np.einsum("i,ijk->jk",mu_full,ch.maps)
                av=(maps.T@project.reshape(-1)).reshape(d,d)
                av=(av+av.conj().T)/2
                ew,uv=np.linalg.eigh(av);vec=uv[:,-1]
                outs=ch.outputs(vec)
                h=np.einsum("i,ijk->jk",mu_full,outs)
                ev,u=np.linalg.eigh(h);basis=u[:,-k:];project=basis@basis.conj().T
                actual=float(ev[-k:].sum()-np.sort(ch.targets@mu_full)[-k:].sum())
                if last is not None and abs(actual-last)<1e-12:break
                last=actual
            total+=1
            row={"k":k,"gap":actual,"lp_gap_at_final_projector":lp_gap,"mu":mu.tolist(),
                 "psi_real":vec.real.tolist(),"psi_imag":vec.imag.tolist(),"iterations":it+1}
            if actual>best:best=actual;bestrow=row
            if actual>best_global[0]:best_global=(actual,row)
            if actual>1e-8:
                (OUT/"counterexample_candidate.json").write_text(json.dumps(row,indent=2)+"\n",encoding="utf8")
                emit("candidate",**row,total_starts=total)
                return
        emit("k_complete",k=k,starts=starts,best_gap=best,record=bestrow,total_starts=total)
    (OUT/"search_summary.json").write_text(json.dumps({"starts_per_k":starts,"maxiter":maxiter,"seed":seed,"total_starts":total,"best":best_global[1]},indent=2)+"\n",encoding="utf8")
    emit("complete",total_starts=total,best=best_global[1])

if __name__=="__main__":
    T0=time.time()
    p=argparse.ArgumentParser()
    p.add_argument("--starts",type=int,default=12)
    p.add_argument("--maxiter",type=int,default=100)
    p.add_argument("--seed",type=int,default=20261202)
    a=p.parse_args()
    emit("start",n=4,q="I/2",subsets="all nonempty incl full",starts=a.starts,maxiter=a.maxiter,seed=a.seed,numpy=np.__version__)
    run(a.starts,a.maxiter,a.seed)
