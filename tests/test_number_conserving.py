import sys
from pathlib import Path
from itertools import combinations
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from structured_states import erasure_sum,assert_majorized

EDGES=list(combinations(range(4),2))
MATCHINGS=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))

def vector(a):
    psi=np.zeros(16,complex)
    for edge,value in a.items():
        psi[sum(1<<(3-i) for i in edge)]=value
    return psi

def test_two_excitation_pauli_blocks_and_matching_bounds():
    rng=np.random.default_rng(2026120207)
    cases=[np.eye(6,dtype=complex)[j] for j in range(6)]
    cases += [np.ones(6)/np.sqrt(6),np.array([1,0,0,0,0,1])/np.sqrt(2)]
    cases += [rng.normal(size=6)+1j*rng.normal(size=6) for _ in range(24)]
    for c in cases:
        c=c/np.linalg.norm(c);a=dict(zip(EDGES,c));psi=vector(a)
        rho=np.outer(psi,psi.conj())
        B=erasure_sum(psi,(2,)*4,np.ones(4))-2*rho
        A=np.zeros((4,4),complex);Ac=np.zeros_like(A)
        for (i,j),v in a.items():
            A[i,j]=A[j,i]=v
            comp=tuple(x for x in range(4) if x not in (i,j))
            Ac[i,j]=Ac[j,i]=a[comp]
        singles=[1<<(3-i) for i in range(4)]
        triples=[15^(1<<(3-i)) for i in range(4)]
        assert np.max(np.abs(B[np.ix_(singles,singles)]-A@A.conj().T))<2e-12
        assert np.max(np.abs(B[np.ix_(triples,triples)]-Ac@Ac.conj().T))<2e-12
        pairs=[sum(1<<(3-i) for i in e) for e in EDGES]
        q=np.array([sum(abs(a[e])**2 for e in match) for match in MATCHINGS])
        expected=np.sort(np.r_[2*q,np.zeros(3)])
        assert np.max(np.abs(np.linalg.eigvalsh(B[np.ix_(pairs,pairs)])-expected))<2e-12
        for M in (A,Ac):
            norm2=np.linalg.norm(M,2)**2
            assert norm2<=1.5+2e-12
            assert all(norm2<=2-x+2e-12 for x in q)
        assert np.maximum(np.linalg.eigvalsh(B)-1,0).sum()<=1+3e-12

def test_number_conserving_weighted_arbitrary_reference_states():
    rng=np.random.default_rng(2026120208)
    for excitation in range(5):
        ix=[i for i in range(16) if i.bit_count()==excitation]
        for trial in range(5):
            psi=np.zeros(16,complex)
            psi[ix]=rng.normal(size=len(ix))+1j*rng.normal(size=len(ix))
            psi/=np.linalg.norm(psi)
            w=rng.random(4);w[trial%4]=0
            refs=[];alpha=[];beta=[]
            for _ in range(4):
                Z=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
                Q=Z@Z.conj().T;Q/=np.trace(Q)
                b,a=np.linalg.eigvalsh(Q);refs.append(Q);alpha.append(a);beta.append(b)
            target=[float(w@alpha)]+list(w*np.array(beta))
            assert_majorized(erasure_sum(psi,(2,)*4,w,references=refs),target)
