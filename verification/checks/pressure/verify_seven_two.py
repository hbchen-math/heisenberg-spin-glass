#!/usr/bin/env python3
"""Rational checks for P178.

Run python3 verify_seven_two.py in the directory of the four dependencies.
The Fock approximation has the same requirements as verify_scalar_fock.py.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import verify_stationary_spectrum as sp
import verify_scalar_susceptibility as su

g0, g1 = F(71, 40), F(9, 5)
lam_lo, lam_hi = F("3.15"), F("3.24")
assert lam_lo <= g0**2 < g1**2 == lam_hi


def sqrtu(v):
    return F(1+isqrt(int(v*10**16)),10**8)


def exp_upper(x):
    assert 0 <= x <= 5
    return sum(x**i/factorial(i) for i in range(12)) + x**12/(factorial(12)*(1-x/13))


def scalar_bounds():
    for d, h in [(F(1,3), F(".31")), (F(".31"), F(".30"))]:
        v = lam_hi*d
        assert (1-3*h)**2*(1+v)**5*exp_upper(v) < 1
    M = F(".517")
    d = F(".16")
    for _ in range(7):
        x = 8*g1**2*(M*M+d)
        assert x*g1 < 2*F("39.47")
        v = []
        for i in range(1,4):
            lo, hi = 0, 500000
            def valid(j):
                w = F(j,10**6)
                return F("39.47")*i*i*w >= x*(1-g1*w)**2
            while hi > lo+1:
                j = (lo+hi)//2
                if valid(j):
                    hi = j
                else:
                    lo = j
            assert valid(hi) and not valid(lo)
            v.append(F(hi,10**6))
        h = 2*sum(w*w for w in v) + 2*(x/F("39.47"))**2/81
        d = F(-((-h*10**6)//1),10**6)
        assert h <= d <= F(".16")
    mass = M+2*sum(v)+2*x*(F(1,24)-sum(1/(F("39.48")*i*i) for i in range(1,4)))
    assert mass < 1
    print("Final row, in millionths", *[int(10**6*w) for w in v+[d]],
          "mass RHS below", int(10**6*mass)+1)
    coeff = [(F(".364")*(2*j+1)-F("1.30"))/factorial(2*j+1)
             for j in range(5)]
    coeff[0] += 1
    assert coeff[1] < 0 < min(coeff[2:])
    for i in range(1000):
        assert sum(c*F(i+(j==1),100)**j for j,c in enumerate(coeff)) > 0
    assert sum(c*10**j for j,c in enumerate(coeff[:3])) > 0
    assert coeff[1]+20*coeff[2] > 0
    assert F("1.30")*M-F(".364") > F(".305")
    print("Scalar physical bounds verified")


def susceptibility():
    r,b = 1/lam_hi, F(".272")
    assert 25*(r-b)**2 > (F(".292")-b)*(1+b)
    assert -50*(r-b)+1-F(".292")+2*b < 0
    grid = [1775,1784,1791,1795,1798,1799,1800]
    lower = [19090,12408,7171,4163,1900,1144,387]
    upper = [62,53,49,48,48,48,48]
    inter = [16927,10333,3393,1916,214,214]

    def center(exe,i,k):
        g = F(k,1000)
        goal = [26535563132927,8875202019839,92278989698249,237340298669671]
        pars = [a-b+c for a,b,c in zip(sum(su.trial(k),[]),sum(su.trial(1800),[]),goal)]
        amps,freqs = pars[:2],pars[2:]
        mass = F("1.034")*g
        q,eq = su.input_polynomial(mass,amps,freqs)
        t,et = su.mark(exe,mass,amps,freqs)
        residual = [v-g*g*w for v,w in zip(q,t)]
        e = eq+g*g*et
        d = su.mean(residual)-e
        R = su.norm(residual,True)+e
        assert et < F(6,10**7) and eq < F(1,10**38)
        assert d*10**6 > lower[i] and R*10**6 < upper[i]
        margin = lower[i]-5*upper[i]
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
        assert 6*K*10**6 < inter[i] < u+v
    print("Uniform susceptibility verified")


def gap():
    x = F(".038")
    a = x/(1+x)
    R = 5*(1+2*x+F(".60")*x*x)/(1+x)
    W = 1/(1/a-R/3)
    B = a+W*W*(R-5)/3
    V = 10*B**4/(9-60*W*W)
    eta = F("1.034")
    assert 0 < W < F(".04") and V > 0
    assert B*eta < x
    assert (B*B+V)/x-x/eta**2 < -F(".000035")
    assert (B*B+3*V)/(x*x)-1/eta**2 < F(".00188")
    assert F(".00188")**2 < 4*F(".08")*F(".000035")
    assert F(".00188") < F(".16")*(F(".10")-x)
    assert (1+x)**2*F("1.06") < 3
    assert 3*F(".80")-3*F(".80")**2*x > F("2.20")
    assert x**3/2*(1-F("1.65")*x) < F(".0000258")
    print("Scalar value gap verified")


def spectral():
    D = sp.D
    sp.constants()
    sp.scalar_inequalities()
    params = sp.Zstar, sp.Qstar, sp.Bstar
    sp.Zstar, sp.Qstar, sp.Bstar = 460*D//1000, 2100*D//1000, 190*D//1000
    assert D%1000 == 0
    boxes = [((71*D//40,0,0,0),(9*D//5,D,D,D),0)]
    counts = [0]*5
    depth = 0
    try:
        while boxes:
            lo,hi,j = boxes.pop()
            a = (lo[0],)+tuple(max(lo[1:i+1]) for i in (1,2,3))
            b = (hi[0],)+tuple(min(hi[i:]) for i in (1,2,3))
            if any(l > h for l,h in zip(a,b)):
                continue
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
        sp.Zstar, sp.Qstar, sp.Bstar = params
    print("Spectral boxes by test",counts,"maximal depth",depth)


def contours():
    L, Y = lam_hi, F("2.10")
    assert F(".035")+F(".145")*Y/L < F(".375")**2
    assert F("1.633")**2 > F(8,3)
    smallest = 1
    for j in range(20,460):
        a,b = F(j,1000), F(j+1,1000)
        s = min(1,F(".190")/a)
        r = sqrtu(1-s*s)
        h3,h4 = F(".91"), F("1.84")
        if s*s <= F(4,5):
            h3 = min(h3, F(".218")*r**3+F(".300")*r*r*s+
                     F(".735")*r*s*s+F(".910")*s**3)
        if s*s <= F(1,2):
            h4 = min(h4, F(".343")*r**4+F(".524")*r**3*s+
                     F("1.266")*r*r*s*s+F("7.360")*r*s**3+F("1.840")*s**4)
        p = L*b/2
        t = lam_lo*a*a/4
        w = F("1.633")*p
        assert w < 12 and L*b*b/4 < F(".2")
        tail = sum((F(".375") if k <= 6 else F(".46"))*w**k/factorial(k)
                   for k in range(5,11)) + F(".46")*w**11/(factorial(11)*(1-w/12))
        P = F(".406")*Y+h3*Y*p/6+h4*Y*p*p/24+L*tail/(p*p)
        loss = F(".8")*t*(1+t/2+t*t/6-P)
        assert loss > F(".000026"), (j,loss)
        smallest = min(smallest,loss)
    print("Lower bound on loss in units 1e-9",int(10**9*smallest))


def transfer():
    L,z,Q = lam_hi,F(".020"),F("1.93")
    q1 = L*z*z/4
    budget = F(".000026")
    kappa = 3*lam_lo/4*(1-F(".292")*L)
    def upper(Y):
        w = F("1.633")*L*z/2
        value = F(".406")*Y+F(".91")*L*Y*z/12+F("1.84")*L*L*Y*z*z/96
        return value+F(".46")*w**5/(30*L*z*z*(1-w/6))
    def cap(G):
        return F("1.034")*g1+L*(sqrtu(G/kappa)+sqrtu(G/F(".63")))
    assert upper(L) < F("1.34")
    assert cap(budget+F(".34")*q1) < F("2.02")
    assert upper(F("2.02")) < F(".84")
    assert cap(budget) < Q
    assert upper(Q) < F(".80")
    z = F(".013")
    assert budget < min(kappa*F(".0143")**2,F(".63")*F(".00643")**2,
                        F(".20")*lam_lo*z*z/4)
    p = L*z/2
    w = F("1.633")*p
    c = F(".406")*Q+F(".91")*L*Q*z/8+F("1.84")*L*L*Q*z*z/48
    c += F(".46")*F("1.633")**5*L*p**3/(48*(1-w/5))
    assert c/(1-w*w/(2*(1-w/3))) < F(".795")
    d,b,K = F(".922"), F(".61"), F("1.27")
    assert (1-d)**2*(1+L*d/3)**3*exp_upper(L*d) < 1
    assert 2/(1-d) > 2*L
    assert F("1.034")/g0+F(".0143")+sqrtu(F(2,3))*z < b
    assert b*d+F("1.5")*(b*b+(d-b)**2) < K
    assert 1-sqrtu(8*K*budget*L**3)/2 > (L+F(".795"))/(L+1)
    print("Angular response and path transfer verified")


if __name__ == "__main__":
    scalar_bounds()
    gap()
    spectral()
    contours()
    transfer()
    susceptibility()
    print("All checks passed for 71/40 <= g <= 9/5.")

