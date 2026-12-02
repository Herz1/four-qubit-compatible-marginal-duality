import sys
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from structured_states import erasure_sum,assert_majorized

def test_w_active_block_identity_exact_rational():
    # Independent direct partial trace versus the proof's block identity.
    for n in (2,3,4):
        vals=np.arange(1,n+2,dtype=np.int64); N=int(vals@vals)
        dim=1<<n
        one=[1<<(n-1-i) for i in range(n)]
        edges=list(combinations(range(n),2))
        order=[0]+one+[one[i]+one[j] for i,j in edges]
        v=np.zeros(dim,dtype=np.int64); v[0]=vals[0]
        v[one]=vals[1:]
        rho=np.array([[F(int(x*y),N) for y in v] for x in v],dtype=object)
        for mask in range(1,1<<n):
            active=[i for i in range(n) if mask&(1<<i)]
            out=np.full((dim,dim),F(0),dtype=object)
            for i in active:
                bit=one[i]
                for x in range(dim):
                    for y in range(dim):
                        if bool(x&bit)==bool(y&bit):
                            out[x,y]+=rho[x&~bit,y&~bit]+rho[x|bit,y|bit]
            Om=np.diag([0]+[int(i in active) for i in range(n)])
            L=np.zeros((len(edges),n),dtype=np.int64)
            for row,(i,j) in enumerate(edges):
                L[row,i]=vals[j+1]; L[row,j]=vals[i+1]
            E=np.c_[np.zeros(len(edges),dtype=np.int64),L]
            p=np.outer(vals,vals); D=np.diag(np.r_[0,vals[1:]**2])
            P0=np.diag([1]+[0]*n); q=int(sum(vals[i+1]**2 for i in active))
            A0=len(active)*p-Om@p-p@Om+2*Om@D+int(vals[0]**2)*Om+q*P0
            cross=vals[0]*Om@E.T
            raw=np.block([[A0,cross],[cross.T,E@Om@E.T]])
            exact=np.array([[F(int(x),N) for x in row] for row in raw],dtype=object)
            assert np.array_equal(out[np.ix_(order,order)],exact),(n,mask)
            other=[i for i in range(dim) if i not in order]
            assert all(out[i,j]==0 for i in other for j in range(dim))
            R=Om@E.T@E@Om
            passive=(np.eye(n+1,dtype=int)-Om)@vals
            B0=N*Om+np.outer(passive,passive)+q*P0
            assert np.array_equal(A0+R,(len(active)-1)*p+B0)
            assert np.trace(B0)==N*(len(active)+1)

def test_weighted_w_class_arbitrary_reference_bases():
    rng=np.random.default_rng(2026120202)
    for n in (2,3,4,5):
        for trial in range(5):
            a=rng.normal(size=n+1)+1j*rng.normal(size=n+1)
            a/=np.linalg.norm(a)
            psi=np.zeros(1<<n,complex); psi[0]=a[0]
            for i in range(n):psi[1<<(n-1-i)]=a[i+1]
            weights=rng.random(n); weights[trial%n]=0
            refs=[]; highs=[]; lows=[]
            for _ in range(n):
                mat=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
                U,_=np.linalg.qr(mat); low=float(rng.random()/2)
                refs.append(U@np.diag([1-low,low])@U.conj().T)
                highs.append(1-low); lows.append(low)
            out=erasure_sum(psi,(2,)*n,weights,references=refs)
            target=[float(weights@np.array(highs))]+list(weights*np.array(lows))
            assert_majorized(out,target)

def test_w_subspace_with_entangled_reference():
    rng=np.random.default_rng(2026120203); n=4; r=3
    coefficients=rng.normal(size=(r,n+1))+1j*rng.normal(size=(r,n+1))
    state=np.zeros((r,1<<n),complex); state[:,0]=coefficients[:,0]
    for i in range(n):state[:,1<<(n-1-i)]=coefficients[:,i+1]
    psi=state.ravel();psi/=np.linalg.norm(psi)
    w=np.array([.1,.2,.3,.4])
    assert_majorized(erasure_sum(psi,(r,2,2,2,2),w,first_site=1),[w.sum()]+list(w))
