"""Exact finite-group graph-label resets and constructive alignment witnesses.

Labels use the usual tensor order: coordinate zero is the most significant.
All probability arithmetic uses Fraction. The mathematical proof, valid for
every n and every integer local dimension q >= 2, is in paper/main.tex.
"""
from fractions import Fraction
from itertools import product

def labels(n, q=2):
    return list(product(range(q), repeat=n))

def image_on_retained(gamma, keep, q=2):
    n=len(gamma); keep=tuple(keep)
    erased=tuple(i for i in range(n) if i not in keep)
    return sorted({
        tuple(sum(gamma[i][j]*a[t] for t,j in enumerate(erased)) % q
              for i in keep)
        for a in product(range(q), repeat=len(erased))
    })

def graph_label_reset(probabilities, gamma, keep, q=2):
    """Distribution of R_keep(rho) in one common graph basis."""
    n=len(gamma); xs=labels(n,q); keep=tuple(keep)
    if len(probabilities)!=len(xs) or q<2:
        raise ValueError("Invalid dimension")
    p=[Fraction(x) for x in probabilities]
    if any(x<0 for x in p) or sum(p)!=1:
        raise ValueError("Expected a probability distribution")
    image=image_on_retained(gamma,keep,q)
    marginal={t:Fraction(0) for t in product(range(q),repeat=len(keep))}
    for x,px in zip(xs,p):
        marginal[tuple(x[i] for i in keep)]+=px
    sigma={t:Fraction(0) for t in marginal}
    for t,pt in marginal.items():
        for b in image:
            sigma[tuple((a+c)%q for a,c in zip(t,b))]+=pt/len(image)
    return [sigma[tuple(x[i] for i in keep)]/q**(n-len(keep)) for x in xs]

def coordinate_compress(values, n, q=2):
    """Sort each coordinate fiber once; preserves the multiset and total mass."""
    xs=labels(n,q)
    if len(values)!=len(xs):
        raise ValueError("Wrong number of entries")
    v=list(values); index={x:j for j,x in enumerate(xs)}
    for i in range(n):
        for rest in product(range(q),repeat=n-1):
            fiber=[index[rest[:i]+(a,)+rest[i:]] for a in range(q)]
            for j,value in zip(fiber,sorted((v[j] for j in fiber),reverse=True)):
                v[j]=value
    return v

def witness_slacks(values, probabilities, gamma, q=2):
    """Exact unnormalized witness slacks, indexed by retained subset masks."""
    n=len(gamma); xs=labels(n,q)
    v=[Fraction(x) for x in values]
    if any(x<0 or x>1 for x in v):
        raise ValueError("Witness diagonal must be in [0,1]")
    z=coordinate_compress(v,n,q); slacks=[]
    for mask in range(1<<n):
        keep=tuple(i for i in range(n) if mask&(1<<i))
        reset=graph_label_reset(probabilities,gamma,keep,q)
        d=q**(n-len(keep))*sum(a*b for a,b in zip(v,reset))
        capacity=sum(z[j] for j,x in enumerate(xs)
                     if all(x[i]==0 for i in keep))
        slacks.append(capacity-d)
    return z,slacks
