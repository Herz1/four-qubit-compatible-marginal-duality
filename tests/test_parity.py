"""Independent parity-block and reference-assisted output checks."""
import sys
from pathlib import Path
from itertools import combinations
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from structured_states import erasure_sum,assert_majorized
PAIRS=((0,15),(12,3),(10,5),(9,6))
EVEN=[i for i in range(16) if i.bit_count()%2==0]
ODD=[1<<(3-i) for i in range(4)]+[15^(1<<(3-i)) for i in range(4)]

def test_parity_blocks_spin_flip_and_branch_bounds():
    rng=np.random.default_rng(2026120209)
    coefficients=[np.ones(8),np.eye(8)[0],np.eye(8)[0]+np.eye(8)[-1]]
    coefficients += [rng.normal(size=8)+1j*rng.normal(size=8) for _ in range(32)]
    for coeff in coefficients:
        psi=np.zeros(16,complex);psi[EVEN]=coeff;psi/=np.linalg.norm(psi)
        rho=np.outer(psi,psi.conj());W=erasure_sum(psi,(2,)*4,np.ones(4));B=W-2*rho
        A=np.zeros((4,4),complex);C=np.zeros_like(A)
        for i,j in combinations(range(4),2):
            index=(1<<(3-i))+(1<<(3-j))
            A[i,j]=A[j,i]=psi[index];C[i,j]=C[j,i]=psi[15^index]
        T=np.block([[psi[0]*np.eye(4),A],[C,psi[15]*np.eye(4)]])
        Bo=B[np.ix_(ODD,ODD)];Be=B[np.ix_(EVEN,EVEN)]
        assert np.max(np.abs(Bo-T@T.conj().T))<3e-12
        q=np.array([abs(psi[x])**2+abs(psi[y])**2 for x,y in PAIRS])
        delta=np.array([abs(psi[x])**2-abs(psi[y])**2 for x,y in PAIRS])
        a=4*float(delta@delta);tau=abs(np.dot(psi,psi[::-1]))**2
        assert np.max(np.abs(np.linalg.eigvalsh(Be)-np.sort(np.r_[2*q,np.zeros(4)])))<3e-12
        assert np.linalg.eigvalsh(B)[-1]<=2+3e-12
        assert abs(np.trace(Bo@Bo).real-(4+a+2*tau-4*float(q@q)))<4e-12
        assert tau<=4*float(q@q)-a+4e-12
        assert np.maximum(np.linalg.eigvalsh(Bo)-1,0).sum()<=2*(1-q.max())+4e-12
        if q.max()<=0.5+1e-12 and a>=4/3:
            assert np.linalg.eigvalsh(Bo)[-2:].sum()<=3+4e-12
        assert_majorized(W,[4,1,1,1,1])

def test_parity_reference_assistance_weights_and_heterogeneous_states():
    rng=np.random.default_rng(2026120210)
    for trial in range(5):
        r=2
        state=np.zeros((r,16),complex)
        state[:,EVEN]=rng.normal(size=(r,8))+1j*rng.normal(size=(r,8))
        state/=np.linalg.norm(state)
        even=state.ravel();odd=state[:,[i^8 for i in range(16)]].ravel()
        w=rng.random(4);w[trial%4]=0
        refs=[];alpha=[];beta=[]
        for _ in range(4):
            Z=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
            Q=Z@Z.conj().T;Q/=np.trace(Q)
            b,a=np.linalg.eigvalsh(Q);refs.append(Q);alpha.append(a);beta.append(b)
        target=[float(w@alpha)]+list(w*np.array(beta))
        outputs=[erasure_sum(v,(r,2,2,2,2),w,first_site=1,references=refs)
                 for v in (even,odd)]
        for out in outputs+[0.4*outputs[0]+0.6*outputs[1]]:
            assert_majorized(out,target,tolerance=3e-10)
