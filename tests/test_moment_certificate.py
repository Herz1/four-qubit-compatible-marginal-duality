import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from moment_certificate import verify_certificate
from structured_states import erasure_sum,reset_one

def test_rational_scalar_certificate():
    assert verify_certificate()["status"]=="verified exact identities"

def test_spin_flip_compression_and_purity_identities():
    rng=np.random.default_rng(2026120207)
    Y=np.array([[0,-1j],[1j,0]])
    flip=Y
    for _ in range(3):flip=np.kron(flip,Y)
    for trial in range(12):
        psi=rng.normal(size=16)+1j*rng.normal(size=16);psi/=np.linalg.norm(psi)
        rho=np.outer(psi,psi.conj());W=erasure_sum(psi,(2,)*4,np.ones(4))
        a=0.
        for i in range(4):
            keep=[j for j in range(4) if j!=i]
            p=psi.reshape((2,)*4).transpose([i]+keep).reshape(2,8)
            red=p@p.conj().T;a+=2*np.trace(red@red).real-1
        tilde=flip@psi.conj();tau=abs(np.vdot(psi,tilde))**2
        assert np.linalg.norm((W-2*rho)@tilde)<2e-12
        assert abs(np.trace(W@W).real-(8+3*a+2*tau))<2e-11
        assert a<=4*(1-tau)+2e-12
        u=a/(4*(1-tau));L=1+u+np.sqrt((1-u)**2+a)
        assert np.linalg.eigvalsh(W)[-1]>=L-2e-12

def test_qubit_pair_magic_basis_map_identity():
    I=np.eye(2);X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1])
    s=np.sqrt(2)
    U=np.array([[1,1j,0,0],[0,0,1j,1],[0,0,1j,-1],[1,-1j,0,0]],complex)/s
    paulis=[np.kron(A,I) for A in (X,Y,Z)]+[np.kron(I,A) for A in (X,Y,Z)]
    basis=[U.conj().T@A@U for A in paulis]
    for i in range(4):
        for j in range(4):
            E=np.zeros((4,4),complex);E[i,j]=1
            out=sum(A@E@A for A in basis)/2
            assert np.max(np.abs(out-(np.trace(E)*np.eye(4)-E.T)))<2e-12
