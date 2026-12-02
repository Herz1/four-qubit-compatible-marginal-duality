import sys
from pathlib import Path
from itertools import combinations
from math import comb
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from structured_states import symmetric_basis,erasure_sum,reset_one,assert_majorized

def test_symmetric_inputs_all_dimensions_with_reference():
    rng=np.random.default_rng(2026120204)
    for n,q,r in ((2,3,2),(3,3,2),(4,2,3),(5,2,2)):
        S=symmetric_basis(n,q)
        for trial in range(4):
            coeff=rng.normal(size=(r,S.shape[1]))+1j*rng.normal(size=(r,S.shape[1]))
            psi=(coeff@S.T).ravel();psi/=np.linalg.norm(psi)
            w=rng.random(n);w[trial%n]=0
            out=erasure_sum(psi,(r,)+(q,)*n,w,first_site=1)
            target=[float(w.sum())]+[float(x) for x in w for _ in range(q-1)]
            assert_majorized(out,target)

def test_symmetric_kraus_gram_standard_branch_contraction():
    rng=np.random.default_rng(2026120205)
    for n,q in ((3,2),(3,3),(4,2)):
        S=symmetric_basis(n,q); c=rng.normal(size=S.shape[1])+1j*rng.normal(size=S.shape[1])
        psi=S@c;psi/=np.linalg.norm(psi)
        vectors=[]
        for site in range(n):
            for a in range(q):
                for b in range(q):
                    X=np.zeros((q,q),complex);X[a,b]=1
                    tens=np.tensordot(X,psi.reshape((q,)*n),axes=(1,site))
                    vectors.append(np.moveaxis(tens,0,site).reshape(-1))
        V=np.stack(vectors,axis=1);G=V.conj().T@V; size=q*q
        D=G[:size,:size];C=G[:size,size:2*size]
        assert np.max(np.abs(C-C.conj().T))<1e-12
        assert np.max(np.abs(G-(np.kron(np.eye(n),D-C)+np.kron(np.ones((n,n)),C))))<1e-12
        T=D-C
        assert np.linalg.eigvalsh(T)[0]>-1e-12
        assert np.linalg.eigvalsh(T)[-1]<1+1e-12
        assert abs(np.trace(T)-(q-1))<1e-12
        assert_majorized(D+(n-1)*C,[n]+[1]*(q-1))

def test_uniform_qubit_layers_with_entangled_reference():
    rng=np.random.default_rng(2026120206)
    for n in (3,4,5):
        r=2;S=symmetric_basis(n,2)
        c=rng.normal(size=(r,n+1))+1j*rng.normal(size=(r,n+1))
        psi=(c@S.T).ravel();psi/=np.linalg.norm(psi)
        rho=np.outer(psi,psi.conj());dims=(r,)+(2,)*n
        for k in range(n+1):
            H=np.zeros_like(rho)
            for keep in combinations(range(n),k):
                term=rho.copy()
                for i in range(n):
                    if i not in keep:term=reset_one(term,dims,i+1)
                H+=term
            target=[comb(n-x.bit_count(),k) if n-x.bit_count()>=k else 0 for x in range(1<<n)]
            assert_majorized(H,target,tolerance=2e-9)
