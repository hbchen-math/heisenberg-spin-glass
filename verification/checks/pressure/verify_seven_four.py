"""Exact comparisons for P171.

Run with Python 3.10 or later and assertions enabled. The four dependencies
of the seven-two checker are needed. Temporary build files are isolated.
"""
from fractions import Fraction as F
from math import factorial, isqrt, comb
from pathlib import Path
import os
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"
sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import verify_stationary_spectrum as sp
import verify_scalar_susceptibility as su

g0, g1 = F(9,5), F(37,20)
lo, L = g0**2, g1**2
alpha, gap = F("1.05"), F(".000098")


def sqrtu(x):
    return F(1+isqrt(int(x*10**16)), 10**8)


def angular():
    # Polynomial coefficients of 4x + f(1-x-y) + f(y-x)
    # where f(u) dominates u 2^(-u) on [0,1].
    h = F(".693")
    assert h < 2*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(3))
    p = {(1,0):F(4)}
    for a,b,c in [(1,-1,-1), (0,-1,1)]:
        for k in range(1,8):
            ck = (-h)**(k-1)/factorial(k-1)
            for i in range(k+1):
                for j in range(k+1-i):
                    coeff = (comb(k,i)*comb(k-i,j)
                             * a**(k-i-j)*b**i*c**j)
                    p[i,j] = p.get((i,j),0)+ck*coeff
    def monomial(i,j):
        return F(8, (i+1)*(i+j+2)*2**(i+j+2))
    hs2 = sum(a*b*monomial(i+k,j+l) for (i,j),a in p.items()
                                    for (k,l),b in p.items())
    print("Upper bound on angular HS norm",sqrtu(hs2))
    assert hs2 < F("1.19334")**2


def susceptibility():
    # 9(r-b)^2 - (.242-b)(1+b) has negative discriminant.
    r, c = 1/L, F(".242")
    assert (1-c-18*r)**2 < 40*(9*r*r-c)
    nodes = [1800,1815,1827,1836,1842,1846,1848,1849,1850]
    d = [37752,26695,17735,10948,6392,3341,1811,1045,279]
    p = [176,130,96,74,63,59,58,57,58]
    interval = [33260,21613,12298,5509,2461,617,155,155]
    goal = [27948229895833,9700026983852,93897954681444,242134531970078]

    def center(exe,i,k):
        g = F(k,1000)
        pars = [a-b+c for a,b,c in zip(sum(su.trial(k),[]),
                                       sum(su.trial(1850),[]),goal)]
        mass = alpha*g
        q,eq = su.input_polynomial(mass,pars[:2],pars[2:])
        t,et = su.mark(exe,mass,pars[:2],pars[2:])
        residual = [v-g*g*w for v,w in zip(q,t)]
        e = eq+g*g*et
        assert et < F(6,10**7) and eq < F(1,10**38)
        assert (su.mean(residual)-e)*10**6 > d[i]
        assert (su.norm(residual, True)+e)*10**6 < p[i]
        margin = d[i]-3*p[i]
        assert margin > 0
        print("Fock node", k, "margin", margin,flush=True)
        return g,q,eq,margin

    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"checker"
        su.compile_checker(exe)
        data = [center(exe,i,k) for i,k in enumerate(nodes)]
    for i, ((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
        diff = su.norm([x-y for x,y in zip(q,r)])+eq+er
        K = h*h*F("6.75")*diff**2+(h-g)**2+(h*h-g*g)*diff
        assert 4*K*10**6 < interval[i] < u+v


def scalar_gap():
    assert F("1.30")/g1-F(".364") > F(1,3)
    assert g1/3 < F(".62")
    x = F(".06")
    a = x/(1+x)
    R = 5*(1+2*x+F(".62")*x*x)/(1+x)
    W = 1/(1/a-R/3)
    B = a+W*W*(R-5)/3
    V = 10*B**4/(9-60*W*W)
    assert B*alpha < x
    assert (B*B+V)/x-x/alpha**2 < -F(".000088")
    assert (B*B+3*V)/(x*x)-1/alpha**2 < F(".00521")
    assert F(".00521")**2 < 4*F(".08")*F(".000088")
    assert F(".00521") < F(".16")*(F(".1")-x)
    assert 1/(1-F(2,3)*x-F(5,3)*x*x) <= F("1.06")
    assert 1/(1+x)-F(5,3)*F("1.06")**2*x >= F(".8")
    assert (1+x)**2*F("1.06") < 3
    assert 3*F(".8")-3*F(".8")**2*x > F("2.20")
    assert x**3/2*(1-F("1.65")*x) < F(".0000974")
    print("Scalar gap verified")


def spectral():
    D = sp.D
    sp.constants()
    sp.scalar_inequalities()
    assert F(".596") > F(".112")*L
    assert F(".596") > F(".056")*L*F(".16")
    for n in range(1,10):
        H = 10 if n == 1 else 7*n
        assert F(sp.tL,D)*n*n+3*H*H > 8*H*L
    old = sp.Zstar, sp.Qstar, sp.Bstar
    sp.Zstar, sp.Qstar, sp.Bstar = 49*D//100, 22*D//10, 20*D//100
    boxes = [((9*D//5,0,0,0),(37*D//20,D,D,D),0)]
    counts = [0]*5
    depth = 0
    try:
        while boxes:
            l,h,j = boxes.pop()
            a = (l[0],)+tuple(max(l[1:i+1]) for i in (1,2,3))
            b = (h[0],)+tuple(min(h[i:]) for i in (1,2,3))
            if any(u > v for u,v in zip(a,b)):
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
        sp.Zstar, sp.Qstar, sp.Bstar = old
    print("Spectral boxes",counts,"maximum depth",depth)
    assert counts == [387,276,0,644,0] and depth == 25


def radial():
    Y = F("2.20")
    assert F(".035")+F(".145")*Y/L < F(".375")**2
    assert F("1.633")**2 > F(8,3)
    smallest = 1
    for i in range(50,490):
        a,b = F(i,1000), F(i+1,1000)
        s = min(1,F(".20")/a)
        r = sqrtu(1-s*s)
        h3,h4 = F(".91"), F("1.84")
        if s*s <= F(4,5):
            h3 = min(h3, F(".218")*r**3+F(".300")*r*r*s+
                     F(".735")*r*s*s+F(".910")*s**3)
        if s*s <= F(1,2):
            h4 = min(h4, F(".343")*r**4+F(".524")*r**3*s+
                     F("1.266")*r*r*s*s+F("7.360")*r*s**3+F("1.840")*s**4)
        p,t,T = L*b/2, lo*a*a/4, L*b*b/4
        w = F("1.633")*p
        assert w < 10 and 2*T < 5
        tail = sum((k-5)*(F(".375") if k == 6 else F(".46"))*w**k/factorial(k)
                   for k in range(6,11))
        tail += F(".46")*6*w**11/(factorial(11)*(1-w/10))
        right = 3*F(".406")*Y+h3*Y*p/3+h4*Y*p*p/24+L*tail/(p*p)
        left = (1-gap)*(3+t/2-T*T/6-T**3/3)-5*gap/t
        smallest = min(smallest,left-right)
    print("Radial loss coefficient, lower bound in units 1e-6",int(10**6*smallest))
    assert smallest > F(".0196")


def local():
    mu = 1-F(".242")*L
    kappa = 3*lo*mu/4
    assert 0 < mu < F(1,2)
    def cap(G):
        return alpha*g1+L*sqrtu(G*((1-2*mu)/kappa+1/F(".63")))
    def upper(Y,z):
        w = F("1.633")*L*z/2
        result = F(".406")*Y+F(".91")*L*Y*z/12+F("1.84")*L*L*Y*z*z/96
        return result+F(".46")*w**5/(30*L*z*z*(1-w/6))
    z = F(".05")
    assert upper(L,z) < F("1.45")
    assert cap(gap+F(".45")*L*z*z/4) < F("2.15")
    assert upper(F("2.15"),z) < F(".91")
    Y = F("2.003")
    assert cap(gap) < Y
    assert upper(Y,z) < F(".841")
    assert gap < F(".159")*lo*F(".028")**2/4
    assert upper(Y,F(".028")) < F(".829")
    z = F(".027")
    assert gap < F(".171")*lo*z*z/4
    p = L*z/2
    w = F("1.633")*p
    c = F(".406")*Y+F(".91")*L*Y*z/8+F("1.84")*L*L*Y*z*z/48
    c += F(".46")*F("1.633")**5*L*p**3/(48*(1-w/5))
    assert c/(1-w*w/(2*(1-w/3))) < F(".838")
    print("Annealed comparison verified")


def entropy():
    X = F(".065")
    assert lo*X**3 > 8*gap*(sqrtu(3)/g0+F("2.5")*X)
    B,c = F("1.194"),F(".838")
    assert lo*B > 2
    assert gap + L*X*X/4 < F(".003714")
    assert (1-c)**2 > F(".003778")*((B*L)**2/2-2*c*c)
    print("Entropy separation verified")


if __name__ == "__main__":
    angular()
    scalar_gap()
    spectral()
    radial()
    local()
    entropy()
    susceptibility()
    print("All checks passed for 1.8 <= g <= 1.85.")

