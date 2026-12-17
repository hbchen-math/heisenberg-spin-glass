"""Reproduce the two limiting sphere roots and the difference in stationary values.
These are the iterated large-source and large-b limits in O109.
"""
from math import sqrt, log
p = 1 / 50
def response(c, v):
    return p * max(-5, 10 - 3/c) + (1-p) * (
        v/4 + 3*(sqrt(4+(c*v)**2) - 2)/(4*c))
def primitive(c, v):
    r = sqrt(4 + (c*v)**2)
    axis3 = -5*c if c <= .2 else -1+10*(c-.2)-3*log(5*c)
    return p*axis3+(1-p)*(v*c/4+.75*(r-2*log((2+r)/4)))-c*c/2
def root(lo,hi,v):
    assert response(lo,v)>lo and response(hi,v)<hi
    for _ in range(60):
        mid = (lo+hi)/2
        if response(mid,v)>mid:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2
def values(v):
    lo, hi = root(.17,.19,v), root(.29,.34,v)
    return lo, hi, (primitive(hi,v)-primitive(lo,v))/3
if __name__ == '__main__':
    print("v          c_low        c_high       F_high-F_low")
    for v in (1.,1.005,1.01,1.015,1.02):
        print(f"{v:.6f}   %.9f  %.9f  %+.9f"%values(v))
    a,b=1.,1.02
    for _ in range(45):
        v=(a+b)/2
        if values(v)[2]>0: b=v
        else: a=v
    print("A crossing of the two limiting stationary values near v =",round(v,9))
