"""Small, direct density-matrix operations for independent theorem checks."""
from itertools import combinations, product
import numpy as np

def reset_one(rho, dims, site, reference=None):
    dims=tuple(dims); n=len(dims); q=dims[site]
    reference=np.eye(q) if reference is None else np.asarray(reference)
    keep=[i for i in range(n) if i!=site]; order=keep+[site]
    inverse=np.argsort(order); dk=int(np.prod([dims[i] for i in keep]))
    tensor=rho.reshape(dims+dims).transpose(order+[n+i for i in order])
    partial=np.einsum("abcb->ac",tensor.reshape(dk,q,dk,q))
    embedded=np.einsum("ac,bd->abcd",partial,reference)
    shape=tuple(dims[i] for i in order)
    return embedded.reshape(shape+shape).transpose(
        list(inverse)+[n+i for i in inverse]).reshape(rho.shape)

def erasure_sum(psi, dims, weights, first_site=0, references=None):
    rho=np.outer(psi,psi.conj()); out=np.zeros_like(rho)
    for i,w in enumerate(weights):
        Q=None if references is None else references[i]
        out+=w*reset_one(rho,dims,first_site+i,Q)
    return (out+out.conj().T)/2

def symmetric_basis(n,q):
    xs=list(product(range(q),repeat=n)); groups={}
    for j,x in enumerate(xs):
        count=tuple(x.count(a) for a in range(q))
        groups.setdefault(count,[]).append(j)
    S=np.zeros((q**n,len(groups)))
    for col,key in enumerate(sorted(groups)):
        ix=groups[key]; S[ix,col]=1/np.sqrt(len(ix))
    return S

def assert_majorized(matrix,target,tolerance=2e-10):
    eigen=np.linalg.eigvalsh(matrix)[::-1]
    target=np.r_[np.asarray(target,float),np.zeros(len(eigen)-len(target))]
    target=np.sort(target)[::-1]
    if abs(eigen.sum()-target.sum())>tolerance:
        raise AssertionError("Trace mismatch")
    gap=np.cumsum(eigen)-np.cumsum(target)
    if gap.max()>tolerance:
        raise AssertionError((float(gap.max()),int(np.argmax(gap)+1)))
