#!/usr/bin/env python3
"""Certificates for the pressure extension to beta = 7.04.
Requires verify_transition.py, verify_rotation_spectrum.py, verify_scalar_susceptibility.py,
verify_scalar_fock.py, verify_scalar_fock.cpp and their prerequisites. Keep them together. Run without -O.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, factorial as fac
import sys

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import verify_rotation_spectrum as spectrum
import verify_transition as tr
import verify_scalar_susceptibility as su

def curvature():
    # At each box replace the lower bound on .326 times the squared norm
    # by the same lower bound using .3227.
    P=tr.P
    original=tr.common
    def common(a,b,c,d):
        aa=max(c,min(d,P//2))
        return original(a,b,c,d)[:-1]+(3227*(aa**2+(P-aa)**2)//(10000*P),)
    tr.common=common
    for fn in (tr.small,tr.large):
        tr.verify(fn,False)
    tr.common=original
    r=1/F('1.76')**2
    b=F('.272')
    assert 25*(r-b)**2>(F('.3227')-b)*(1+b)
    assert -50*(r-b)+1-F('.3227')+2*b<0


D = spectrum.D
spectrum.Zstar=460*D//1000
spectrum.Bstar=200*D//1000
spectrum.Qstar=1975*D//1000
original_modes = spectrum.modes


def checked_modes(x, g):
    """Check every returned mode using its defining quadratic or the elementary cap."""
    result = original_modes(x, g)
    assert len(result) == 9 and all(r >= 0 for r in result)
    assert all(a >= b for a, b in zip(result, result[1:]))
    for n, r in enumerate(result, 1):
        if r*10000*n >= 1592*D:
            continue
        assert g*r <= D**2
        assert spectrum.tL*n*n*r*D**3 >= x*(D**2-g*r)**2
    return result


def verify():
    spectrum.constants()
    spectrum.scalar_inequalities()
    spectrum.modes = checked_modes
    boxes = [((7*D//4, 0, 0, 0), (176*D//100, D, D, D), 0)]
    counts = [0]*5
    depth = 0
    while boxes:
        lo, hi, j = boxes.pop()
        a = (lo[0],) + tuple(max(lo[1:i+1]) for i in (1, 2, 3))
        b = (hi[0],) + tuple(min(hi[i:]) for i in (1, 2, 3))
        if any(l > h for l, h in zip(a, b)):
            continue
        code = spectrum.cell(a, b)
        if code >= 0:
            counts[code] += 1
            depth = max(depth, j)
            continue
        weights = (27, 20, 20, 20)
        i = max(range(4), key=lambda i: weights[i]*(b[i]-a[i]))
        m = (a[i]+b[i])//2
        assert j < 65 and a[i] < m < b[i],(j,a,b,code,counts)
        boxes.append((a, b[:i]+(m,)+b[i+1:], j+1))
        boxes.append((a[:i]+(m,)+a[i+1:], b, j+1))
    print("Terminal boxes by test", counts, "maximal depth", depth)

    assert (counts,depth)==([346,393,0,465,0],28)
    print("Verified spectral bounds throughout 7/4 <= g <= 1.76.")


def closing():
    # v = g z / sqrt(3.098). Upper bounds at the right endpoint,
    # lower bounds at the left. Both sides divided by lambda z^2/4.
    L=F(3098,1000)
    T=F(1975,1000)
    W=F(200,1000)
    margin=F(1)
    def root(x):
        return F(isqrt(10**16*x.numerator//x.denominator)+1,10**8)
    assert F(1633,1000)**2>F(8,3)
    for j in range(460):
        a,b=F(j,1000),F(j+1,1000)
        base=F(406,1000)*T
        cubic=F(91,100)
        if a>W:
            u=1-(W/a)**2
            if u>=F(49,100):
                cubic=min(cubic,F(218,1000)*u*root(u)+F(3,10)*u*W/a+
                          F(91,100)*(1-u)*root(1+2*u))
        cost=base+L*T*b*cubic/12+L*L*T*b*b*F(184,100)/96
        w=L*b*F(1633,2000)
        assert w<2
        tail=sum(w**k/fac(k) for k in range(5,11))+w**11/fac(11)/(1-w/12)
        cost+=F(46,100)*tail/(L*b*b/4)
        q=L*a*a/4
        margin=min(margin,1+q/2+q*q/6-cost)
    assert margin>F(18137,10**6)
    print("Lower bound on normalized margin",margin*10**6//1,"/ 1000000")


def upper():
    with su.tempfile.TemporaryDirectory() as tmp:
        exe=su.Path(tmp)/"checker"
        su.compile_checker(exe)
        g=F("1.76")
        mass=g*F("1.023")
        amps,freqs=su.trial(1760)
        q,eq=su.input_polynomial(mass,amps,freqs)
        t,et=su.mark(exe,mass,amps,freqs)
        residual=[v-g*g*w for v,w in zip(q,t)]
        e=eq+g*g*et
        d=su.mean(residual)-e
        R=su.norm(residual,True)+e
        print("in millionths, lower mean, upper projected norm",
              d*10**6//1,-((-R*10**6)//1))
        assert d>F(5043,10**6) and R<F(683,10**6)
        assert d>5*R

if __name__=="__main__":
    curvature()
    closing()
    verify()
    upper()
    print("All checks passed")
