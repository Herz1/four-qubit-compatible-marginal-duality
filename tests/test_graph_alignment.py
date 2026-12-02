"""Exact tests of graph factorization, with no eigenvalue tolerance."""
import sys
from pathlib import Path
from fractions import Fraction
from itertools import combinations,product
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from graph_alignment import labels,image_on_retained,graph_label_reset,witness_slacks

def graph_from_code(n,code):
    gamma=[[0]*n for _ in range(n)]
    for bit,(i,j) in enumerate(combinations(range(n),2)):
        gamma[i][j]=gamma[j][i]=(code>>bit)&1
    return gamma

def test_all_64_four_qubit_graphs_and_16_resets_exactly():
    n=4; D=16; xs=labels(n)
    for code in range(64):
        gamma=graph_from_code(n,code)
        signs=np.array([(-1)**sum(gamma[i][j]*x[i]*x[j]
                           for i in range(n) for j in range(i+1,n))
                        for x in xs],dtype=np.int64)
        S=np.array([[signs[a]*(-1)**sum(x[i]*z[i] for i in range(n))
                     for z in xs] for a,x in enumerate(xs)],dtype=np.int64)
        index={x:j for j,x in enumerate(xs)}
        assert np.array_equal(S.T@S,D*np.eye(D,dtype=np.int64))
        for mask in range(16):
            keep=tuple(i for i in range(n) if mask&(1<<i))
            erased=tuple(i for i in range(n) if i not in keep)
            # R_keep = N / (D * 2^|erased|), by direct partial trace.
            N=np.zeros((D,D),dtype=np.int64)
            for a,x in enumerate(xs):
                for b,y in enumerate(xs):
                    if any(x[i]!=y[i] for i in erased):
                        continue
                    for e in product(range(2),repeat=len(erased)):
                        xx=list(x); yy=list(y)
                        for i,t in zip(erased,e):xx[i]=yy[i]=t
                        N[a,b]+=signs[index[tuple(xx)]]*signs[index[tuple(yy)]]
            B=set(image_on_retained(gamma,keep))
            diag=np.array([D*D//len(B) if tuple(x[i] for i in keep) in B else 0
                           for x in xs],dtype=np.int64)
            assert np.array_equal(S.T@N@S,np.diag(diag)),(code,mask)

def test_exact_sorting_witness_all_four_qubit_graphs_and_ranks():
    rng=np.random.default_rng(2026120201)
    for code in range(64):
        gamma=graph_from_code(4,code)
        p=[Fraction(1,16)]*16 if code%3==0 else [Fraction(int(i==0)) for i in range(16)]
        for k in range(1,16):
            counts=np.zeros(16,dtype=int)
            for _ in range(7):
                counts[rng.choice(16,k,replace=False)]+=1
            v=[Fraction(int(a),7) for a in counts]
            z,slacks=witness_slacks(v,p,gamma)
            assert sum(z)==k and min(z)>=0 and max(z)<=1
            assert min(slacks)>=0,(code,k,slacks)

def test_composite_dimension_uses_group_image_not_field_rank():
    gamma=[[0,2],[2,0]]; p=[Fraction(int(i==0)) for i in range(16)]
    r=graph_label_reset(p,gamma,(1,),q=4)
    assert r==[Fraction(1,8) if x[1]%2==0 else Fraction(0) for x in labels(2,4)]
    v=[Fraction(i,15) for i in range(16)]
    z,slacks=witness_slacks(v,p,gamma,q=4)
    assert sum(z)==8 and min(slacks)>=0

def test_qutrit_mixed_graph_diagonal_exact_witness():
    gamma=[[0,1,2],[1,0,1],[2,1,0]]
    p=[Fraction(i+1,378) for i in range(27)]
    v=[Fraction(i%5,4) for i in range(27)]
    z,slacks=witness_slacks(v,p,gamma,q=3)
    assert sum(z)==sum(v) and min(slacks)>=0
