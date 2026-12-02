"""Exact Fraction verification of the a <= 17/10 scalar certificate."""
from fractions import Fraction as F
from math import comb
import json
from pathlib import Path

def add(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    return c
def scale(a,s):return [x*s for x in a]
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def shift_one(a):
    b=[F(0)]*len(a)
    for i,x in enumerate(a):
        for j in range(i+1):b[j]+=x*comb(i,j)
    return b
def value(a,x):return sum(c*x**i for i,c in enumerate(a))

def verify_certificate():
    R=[[F(152,11),-F(2),F(2)],[F(62,5),F(0),F(3,2)],
       [F(112,9),F(2,3),F(4,3)]]
    d0=[-F(17,10),F(2),F(1)]
    scales=[1100,100,900]
    expected=[[37,-910,10250,11000,2200],[14,80,1275,900,150],
              [763,3070,12970,7800,1200]]
    discriminants=[-526100,-59960,-27778980]
    rows=[]
    for j,(r,mult,want) in enumerate(zip(R,scales,expected)):
        numerator=add(mul(d0,add(r,[-F(151,10)])),[F(0),F(17,10)])
        coeff=shift_one(scale(numerator,mult))
        if coeff!=list(map(F,want)):raise ArithmeticError(("polynomial",j,coeff))
        c,b,a=coeff[0],coeff[1],coeff[2]-coeff[3]/10
        discr=b*b-4*a*c
        if not (a>0 and discr==discriminants[j] and discr<0):
            raise ArithmeticError(("discriminant",j))
        rows.append({"k":j+2,"scaled_polynomial_coefficients":[str(x) for x in coeff],
                     "positive_quadratic_coefficients":[str(c),str(b),str(a)],
                     "discriminant":str(discr)})
    low=[[F(42,11),-F(21,5),F(1,5)],
         [F(12,5),-F(11,5),-F(3,10)],
         [F(22,9),-F(23,15),-F(7,15)]]
    minima=[F(1101,5500),F(177,1000),F(3089,4500)]
    for p,minimum in zip(low,minima):
        if value(p,F(9,10))!=minimum or minimum<=0:
            raise ArithmeticError("Low-interval residual")
        if max(p[1],p[1]+2*p[2]*F(9,10))>=0:
            raise ArithmeticError("Residual monotonicity")
    x=F(9,10);r=x+2-F(17,10)/x
    if r*r-(x+2)/3!=F(451,8100):
        raise ArithmeticError("High-interval monotonicity base")
    # Exact finite check of the square-root lower bound identity.
    lhs=add([F(6),F(3)],scale(mul([F(12,5),F(3,5)],[F(12,5),F(3,5)]),-1))
    rhs=scale(mul([F(1),-F(1)],[F(2),F(3)]),F(3,25))
    if lhs!=rhs:raise ArithmeticError("Square-root bound")
    return {"threshold":"17/10","split":"9/10","arithmetic":"fractions.Fraction",
            "low_interval_margins":[str(x) for x in minima],
            "high_interval_polynomials":rows,"status":"verified exact identities"}

if __name__=="__main__":
    result=verify_certificate()
    root=Path(__file__).resolve().parents[1]
    (root/"data/moment_certificate.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(json.dumps(result,indent=2))
