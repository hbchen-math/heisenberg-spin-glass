"""Exact substitutions in the quadratic comparison. Python 3.9 or later."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions.")
rows = [
    (98,1135,306,160,344,147,3319),
    (140,1286,342,178,389,163,4275),
    (185,1418,371,194,427,177,5212),
    (215,1495,388,203,449,184,5803),
    (260,1600,410,215,479,194,6661),
    (300,1683,430,227,508,203,7382),
    (360,1796,452,238,536,212,8425),
]
limit = F(1,5)
assert F("1.733")**2 > 3
for n,x,p,r,s,u,m in rows:
    gap,H = F(n,10**6),F(m,10**6)
    x,p,r,s,u = [F(q,10000) for q in (x,p,r,s,u)]
    assert 0 < x < limit
    assert limit**3 > 8*gap*(F("1.733")+5*limit/2)
    assert min(p,r,s,u)>0 and r+s <= x and p+u<=1 and 2*limit*(p+u)<1
    B,C = u*r/2,p*s/2
    K,J = u*u*r/6,p*p*s/6
    d = p-p*p/2
    P,Q = (1-p)*B-K,(1-p)*C+J
    D = d*(F(1,2)-d)
    A = (1-2*d)*P+2*d*Q
    L2 = p**4/2+max(F(0),p*p/2-A)**2
    c = p*(C-B)-K-J-(1-p)*(B*r+C*s)/3+(K*r-J*s)/4-P**2-Q**2
    assert D>0 and (2*D*x)**2>L2
    assert D*x*x+c-gap>0 and (D*x*x+c-gap)**2>L2*x*x
    assert gap+x*x/4<H
    print("Gap <=",gap,"scaled overlap <",x,"entropy <",H)
print("All seven rows verified.")
