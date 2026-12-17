#!/usr/bin/env python3
"""Rational verification for P066.

Run python3 verify_extension.py with assertions enabled in the directory
of the dependencies listed below. The checking of the Fock-space
approximations has the same requirements as verify_scalar_fock.py.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import verify_rotation_spectrum as sp
import verify_scalar_susceptibility as su

g0, g1 = F(7, 4), F(71, 40)
lam_lo, lam_hi = g0**2, F("3.151")
assert lam_lo < g1**2 <= lam_hi


def exp_upper(x):
    assert 0 <= x <= 5
    return sum(x**i/factorial(i) for i in range(12)) + x**12/(factorial(12)*(1-x/13))


def scalar_bounds():
    rows = [
        (".16", ".1489", ".0558", ".0277", ".0542"),
        (".0542", ".1254", ".0441", ".0214", ".0375"),
        (".0375", ".1212", ".0421", ".0204", ".0348"),
    ]
    for row in rows:
        d, *v, h = map(F, row)
        x = 8*g1**2*(F(".52")**2+d)
        assert x*g1 < 2*F("39.47")
        for i, w in enumerate(v, 1):
            assert g1*w < 1 and F("39.47")*i*i*w >= x*(1-g1*w)**2
        assert 2*sum(w*w for w in v) + 2*(x/F("39.47"))**2/81 <= h
    assert F(".52")+2*sum(v)+2*x*(F(1,24)-sum(1/(F("39.48")*i*i) for i in range(1,4))) < 1
    for d, h in [(F(1,3), F(".31")), (F(".31"), F(".30"))]:
        v = lam_hi*d
        assert (1-3*h)**2*(1+v)**5*exp_upper(v) < 1
    M = F(".675")
    for l in [lam_lo, lam_hi]:
        assert l*(F(".596")*(M*M-F(".09"))-F(".056")*(1+l*M**3)) > 1-M
    print("Scalar physical bounds verified")


def susceptibility():
    r, b = F(1,1)/lam_hi, F(".272")
    assert 36*(r-b)**2 > (F(".326")-b)*(1+b)
    assert -72*(r-b)+1-F(".326")+2*b < 0
    grid = [1750,1759,1766,1770,1773,1774,1775]
    lower = [21502,14882,9692,6711,4468,3719,2969]
    upper = [406,412,417,419,422,422,423]
    inter = [18963,11577,3802,2147,239,240]

    def center(exe,i,k):
        g = F(k,1000)
        amps,freqs = su.trial(k+2)
        mass = F("1.027")*g
        q,eq = su.input_polynomial(mass,amps,freqs)
        t,et = su.mark(exe,mass,amps,freqs)
        residual = [v-g*g*w for v,w in zip(q,t)]
        e = eq+g*g*et
        d = su.mean(residual)-e
        R = su.norm(residual,True)+e
        assert et < F(5,10**7) and eq < F(1,10**38)
        assert d*10**6 > lower[i] and R*10**6 < upper[i]
        margin = lower[i]-6*upper[i]
        assert margin > 0
        print("Fock node",k,lower[i],upper[i],"margin",margin,flush=True)
        return g,q,eq,margin

    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"checker"
        su.compile_checker(exe)
        data = [center(exe,i,k) for i,k in enumerate(grid)]
    for i, ((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
        diff = su.norm([x-y for x,y in zip(q,r)])+eq+er
        K = h*h*F("6.75")*diff**2+(h-g)**2+(h*h-g*g)*diff
        assert 7*K*10**6 < inter[i] < u+v
    print("Uniform susceptibility verified")


def gap():
    x = F(".0302")
    a = x/(1+x)
    R = 5*(1+2*x+F(".60")*x*x)/(1+x)
    W = 1/(1/a-R/3)
    B = a+W*W*(R-5)/3
    V = 10*B**4/(9-60*W*W)
    assert 0 < W < F(".031") and V > 0
    assert (B*B+3*V)*F("1.027")**2 < x*x
    assert x**3/2 < F(".0000138")
    print("Scalar value gap verified")


def spectral():
    D = sp.D
    sp.constants()
    sp.scalar_inequalities()
    original = sp.modes
    params = sp.Zstar, sp.Qstar, sp.Bstar

    def checked_modes(x,g):
        result = original(x,g)
        assert len(result) == 9 and all(r >= 0 for r in result)
        assert all(a >= b for a,b in zip(result,result[1:]))
        for n,r in enumerate(result,1):
            if r*10000*n >= 1592*D:
                continue
            assert g*r <= D**2
            assert sp.tL*n*n*r*D**3 >= x*(D**2-g*r)**2
        return result

    sp.Qstar, sp.Bstar = 3*D, 195*D//1000
    sp.modes = checked_modes
    assert D%1000 == 0
    boxes = [((7*D//4,0,0,0),(71*D//40,D,D,D),0)]
    counts = [0]*5
    depth = 0
    try:
        while boxes:
            lo,hi,j = boxes.pop()
            a = (lo[0],)+tuple(max(lo[1:i+1]) for i in (1,2,3))
            b = (hi[0],)+tuple(min(hi[i:]) for i in (1,2,3))
            if any(l > h for l,h in zip(a,b)):
                continue
            sp.Zstar = (430 if sum(b[1:]) >= 1620*D//1000 else 460)*D//1000
            code = sp.cell(a,b)
            if code >= 0:
                counts[code] += 1
                depth = max(depth,j)
                continue
            weights = (27,20,20,20)
            i = max(range(4),key=lambda i: weights[i]*(b[i]-a[i]))
            m = (a[i]+b[i])//2
            assert j < 60 and a[i] < m < b[i]
            boxes.append((a,b[:i]+(m,)+b[i+1:],j+1))
            boxes.append((a[:i]+(m,)+a[i+1:],b,j+1))
    finally:
        sp.modes = original
        sp.Zstar, sp.Qstar, sp.Bstar = params
    print("Spectral boxes by test",counts,"maximal depth",depth)


def m_bound(M):
    # M is a lower endpoint. Only the positive part of M-m is used.
    def feasible(m):
        return 1-M >= min(F(".596")*M*m*l-F(".056")*l*(1+l*M*m*m)
                          for l in (lam_lo,lam_hi))
    if feasible(M):
        return M
    if not feasible(0):
        return -1
    hi,lo = 10000,0
    while hi > lo+1:
        a = (hi+lo)//2
        if feasible(F(a,10000)):
            lo = a
        else:
            hi = a
    return F(hi,10000)


def cubic(z):
    def sqrtu(v):
        return F(1+isqrt(int(v*10**16)),10**8)
    b = F(".195")
    u = 1-(b/z)**2
    if u < F(".49"):
        return F(".91")
    return min(F(".91"),F(".218")*u*sqrtu(u)+F(".30")*u*b/z+
               F(".91")*(1-u)*sqrtu(1+2*u))


def angular_interval(a,b):
    L = lam_hi
    w = F("1.633")*L*b/2
    q1,q0 = L*b*b/4,lam_lo*a*a/4
    assert q1 < F(".2") and w < 12
    c1 = F(".379")*L+L*L*b*cubic(a)/12+F("1.84")*L**3*b*b/96
    tail = sum(w**k/factorial(k) for k in range(5,11))+w**11/(factorial(11)*(1-w/12))
    c0 = F(".027")*L+F(".46")/q1*tail-1-q0/2-q0*q0/6
    return q0,q1,c0,c1


def contours():
    zs = [angular_interval(F(j,1000),F(j+1,1000)) for j in range(15,460)]
    ms = [0]+list(range(590,660))+list(range(660,750,5))+list(range(750,1001,25))
    smallest = F(100)
    for i,j in zip(ms,ms[1:]):
        M,N = F(i,1000), F(j,1000)
        m = m_bound(M)
        if m < 0:
            continue
        for k,(t,u,c0,c1) in enumerate(zs,15):
            cap = min(m,F(".54")) if k >= 430 else m
            cost = F(".63")*max(0,M-cap)**2
            d = c0+c1*N
            loss = cost-max(u*d/(1+t), F(".8")*t*d)
            assert loss > F(".000024"), (i,j,k,loss)
            smallest = min(smallest,loss)
    print("Lower bound on loss in units 1e-9",int(10**9*smallest))


def transfer():
    L,z,Q = lam_hi,F(".015"),F("1.925")
    q1 = L*z*z/4
    def upper(Y):
        w = F("1.633")*L*z/2
        value = F(".379")*Y+F(".027")*L+F(".91")*L*Y*z/12+F("1.84")*L*L*Y*z*z/96
        return value+F(".46")*w**5/(30*L*z*z*(1-w/6))
    assert upper(L) < F("1.30")
    budget = F(".000014")
    assert budget+F(".30")*q1 < F(".63")*F(".011")**2
    m = Q/L-F(".011")
    assert 1-Q/L < F(".596")*Q*m-F(".056")*L*(1+Q*m*m)
    assert upper(Q) < F(".83")
    z = F(".011")
    assert budget < min(F(".63")*F(".005")**2, F(".17")*lam_lo*z*z/4)
    p = L*z/2
    w = F("1.633")*p
    c = F(".379")*Q+F(".027")*L+F(".91")*L*Q*z/8+F("1.84")*L*L*Q*z*z/48
    c += F(".46")*F("1.633")**5*L*p**3/(48*(1-w/5))
    assert c/(1-w*w/(2*(1-w/3))) < F(".823")
    assert 3*(Q/lam_lo+F(".005")+z) < F("1.95")
    I = F(".00845")
    assert 8*F("1.95")*budget < lam_lo*I*I
    assert 1-L*L*I/2 > (L+F(".823"))/(L+1)
    print("Angular response and path transfer verified")


if __name__ == "__main__":
    scalar_bounds()
    gap()
    spectral()
    contours()
    transfer()
    susceptibility()
    print("All checks passed for 7/4 <= g <= 71/40.")
