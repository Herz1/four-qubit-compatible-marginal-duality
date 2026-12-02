"""Exact checks of the Schur coefficient formula, not a substitute for its proof."""
from math import comb
from fractions import Fraction

def choose(n,k):
    return comb(n,k) if 0 <= k <= n else 0

def test_exact_schur_layer_coefficients_and_multiplicities():
    for n in range(1,13):
        for k in range(n+1):
            physical=[choose(n-h,k) for h in range(n+1) for _ in range(comb(n,h))]
            schur=[]
            for r in range(n//2+1):
                N=n-2*r
                multiplicity=choose(n,r)-choose(n,r-1)
                entries=[]
                for ell in range(N+1):
                    value=sum(choose(r,k-s)*choose(N-ell,s) for s in range(N+1))
                    assert value==choose(n-r-ell,k)
                    entries.append(value)
                block_trace=sum(choose(r,k-s)*choose(N+1,s+1) for s in range(N+1))
                assert sum(entries)==block_trace
                schur.extend(entries*multiplicity)
                for s in range(N+1):
                    normalized=[Fraction(choose(N-ell,s),choose(N+1,s+1))
                                for ell in range(N+1)]
                    assert sum(normalized)==1
                    assert all(x>=y for x,y in zip(normalized,normalized[1:]))
            assert sorted(schur)==sorted(physical)
            assert sum(schur)==comb(n,k)*2**(n-k)
