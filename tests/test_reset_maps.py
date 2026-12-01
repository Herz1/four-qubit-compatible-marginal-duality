import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from search_general_weights import MarginalReset

def direct_reset(rho,n,mask):
    d=1<<n
    keep=[i for i in range(n) if mask&(1<<i)]
    reset=[i for i in range(n) if not mask&(1<<i)]
    order=keep+reset
    perm=order+[i+n for i in order]
    inv=np.argsort(order)
    invperm=list(inv)+[i+n for i in inv]
    dk=1<<len(keep); dr=1<<len(reset)
    v=rho.reshape([2]*(2*n)).transpose(perm).reshape(dk,dr,dk,dr)
    red=np.einsum("abcb->ac",v)
    embedded=np.einsum("ac,bd->abcd",red,np.eye(dr)/dr)
    return embedded.reshape([2]*(2*n)).transpose(invperm).reshape(d,d)

def test_all_16_reset_maps_against_direct_contraction():
    rng=np.random.default_rng(71)
    n=4;d=1<<n
    ch=MarginalReset(n)
    psi=rng.normal(size=d)+1j*rng.normal(size=d)
    psi/=np.linalg.norm(psi)
    rho=np.outer(psi,psi.conj())
    for mask in range(1<<n):
        via_map=(ch.maps[mask]@rho.reshape(-1)).reshape(d,d)
        direct=direct_reset(rho,n,mask)
        assert np.max(np.abs(via_map-direct))<2e-14
        assert np.max(np.abs(via_map-via_map.conj().T))<2e-14
        assert abs(np.trace(via_map)-1)<2e-14
        assert np.linalg.eigvalsh(via_map).min()>-2e-14

def test_empty_and_full_masks():
    ch=MarginalReset(4);d=16
    assert np.max(np.abs(ch.maps[15]-np.eye(d*d)))==0
    assert np.max(np.abs(ch.targets[:,0]-np.full(d,1/d)))<1e-15
    expected=np.zeros(d);expected[0]=1
    assert np.max(np.abs(ch.targets[:,15]-expected))<1e-15

def test_targets_are_probability_vectors():
    ch=MarginalReset(4)
    assert np.max(np.abs(ch.targets.sum(axis=0)-1))<1e-15
    assert ch.targets.min()>=0
