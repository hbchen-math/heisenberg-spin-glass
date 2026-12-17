"""Exact comparisons for P170.

Run with Python 3.10 or later and assertions enabled. The four dependencies
of the seven-two checker are needed. Temporary build files are isolated.
"""
from fractions import Fraction as F
from math import factorial, isqrt, comb, lcm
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

g0, g1 = F("1.85"), F("1.875")
lo, L = g0**2, g1**2
alpha, gap = F("1.058"), F(".00014")
mu = 1-F(".242")*L
kappa = 3*lo*mu/4

def sqrtu(x):
    return F(1+isqrt(int(x*10**16)),10**8)

def static_bound(v,n=8):
    # Univariate polynomials K and H=integral K.
    exp = [F(0)]*(2*n+1)
    for j in range(n+1):
        for k in range(j+1):
            exp[j+k] += (-2*v)**j*(-1)**k*comb(j,k)/factorial(j)
    K = [F(0)]*(2*n+3)
    H = [F(0)]*(2*n+2)
    H[0] = 1/(2*(1+v))
    for i,c in enumerate(exp):
        K[i] += c
        K[i+1] -= 4*v*c/(1+v)
        K[i+2] += 4*v*c/(1+v)
        H[i] -= c/(2*(1+v))
        H[i+1] += c/(1+v)
    # 15 times the angular kernel on x <= y <= 1/2.
    p = {(0,0):F(1)}
    def add(poly,a,b,affine):
        for j,c in enumerate(poly):
            for i in range(j+1):
                z = c*comb(j,i)*a**i*b**(j-i)
                if not z:
                    continue
                for (u,w),d in zip(((0,0),(1,0),(0,1)), affine):
                    key = (i+u,j-i+w)
                    p[key] = p.get(key,0)+z*d
    add(K, 1,0, (-1,4,0))
    add(K, 0,1, (-1,4,0))
    add(H, 1,0, (12,0,0))
    add(K, 1,1, (1,-1,-1))
    add(K,-1,1, (0,-1,1))
    add(H, 1,1, (6,0,0))
    add(H,-1,1, (-6,0,0))
    d = lcm(*(a.denominator for a in p.values()))
    q = [(i,j,int(d*a)) for (i,j),a in p.items() if a]
    square = {}
    for i,j,a in q:
        for k,l,b in q:
            key = (i+k,j+l)
            square[key] = square.get(key,0)+a*b
    hs2 = sum(F(8*c,(i+1)*(i+j+2)*2**(i+j+2))
              for (i,j),c in square.items())/(15*d)**2
    error = 2*(v/2)**(n+1)/factorial(n+1)
    return sqrtu(hs2)+error

def gain(v):
    return F(".406")*(1+v/3)/(1+v)-static_bound(v)

def expo(x):
    assert 0 <= x <= 2
    return sum(x**k/factorial(k) for k in range(12))+x**12/(factorial(12)*(1-x/13))


def static_split():
    for n in range(85,151,5):
        v = F(n,100)
        h = gain(v)
        assert h > F(".035")
        if n >= 125:
            assert h > F(".042")
    assert lo*F(".035")/expo(F("1.66")) > F(".022")
    assert lo*F(".042")/expo(F("1.40")) > F(".035")
    print("Static angular gain verified")


def oscillators():
    r,c = 1/L,F(".242")
    assert (1-c-18*r)**2 < 40*(9*r*r-c)
    first = [27948229895833,9700026983852,93897954681444,242134531970078]
    last = [28662703153688,10130612037868,94703138167101,244524449555935]
    grid = [1850,1859,1866,1870,1873,1874,1875]
    d = [19517,12699,7356,4288,1980,1209,437]
    p = [123,92,73,66,63,63,63]
    inter = [12784,7802,2561,1446,161,162]

    def compute(exe,k,projected):
        g = F(k,1000)
        if projected:
            pars = [a-b+c for a,b,c in zip(sum(su.trial(k),[]),
                                            sum(su.trial(1875),[]),last)]
            mass = alpha*g
        else:
            pars = [((1875-k)*a+(k-1850)*b)//25 for a,b in zip(first,last)]
            mass = g*(F("1.05")+F(".32")*(g-g0))
        q,eq = su.input_polynomial(mass,pars[:2],pars[2:])
        t,et = su.mark(exe,mass,pars[:2],pars[2:])
        residual = [v-g*g*w for v,w in zip(q,t)]
        e = eq+g*g*et
        assert eq < F(1,10**38) and et < F(65,10**8)
        if projected:
            i = grid.index(k)
            assert 10**6*(su.mean(residual)-e) > d[i]
            assert 10**6*(su.norm(residual,True)+e) < p[i]
            margin = d[i]-3*p[i]
            assert margin > 0
            print("Projected node",k,margin,flush=True)
        else:
            assert (q[0]-eq)/g**2 > F(".4319")
            assert F(".5642") < mass/g**2 < F(".5676")
            assert (mass-q[0]+eq)/g**2 < F(".133")
            assert su.norm(residual)+e < F(".000447")
            margin = 0
            print("Full residual node",k,flush=True)
        return g,q,eq,margin

    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"checker"
        su.compile_checker(exe)
        for projected in (True,False):
            nodes = grid if projected else list(range(1850,1876,5))
            data = [compute(exe,k,projected) for k in nodes]
            for i, ((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
                diff = su.norm([x-y for x,y in zip(q,r)])+eq+er
                K = h*h*F("6.75")*diff**2+(h-g)**2+(h*h-g*g)*diff
                if projected:
                    assert 4*K*10**6 < inter[i] < u+v
                else:
                    assert K < F(".002051")


def midpoint():
    assert F(".000447")+F(".002051")/4 < F(".00096")
    assert F(".00096") < F(".0019")*mu*lo
    weight = 1+F(".005")**2/(4*lo)
    assert weight < F("1.000002")
    assert F(".5676")*weight < F(".568") and F(".133")*weight < F(".134")
    eps = F(".0019")
    h = F(".0211")
    assert eps+sqrtu(gap/kappa) < h
    assert F(".5642")-eps > F(".562")
    assert F(".415")+F(".0192")*(1-F(".415"))+eps*sqrtu(1/F(".24")) < F(".4319")
    assert F(".375")+F(".0192")*(1-F(".375"))+h*sqrtu(1/F(".24")) < F(".4319")
    assert F(".134")+h*sqrtu(1/F(".24")-1)+F(".0192")*F(".625") < F(".184")
    assert lo*F(".375") > F("1.25")
    assert F(".184")*L+F(".05") < F(".70")
    assert (F(".568")+h)*L-F("1.50") < F(".70")
    assert lo*(F("1.30")*F(".48")-F(".364")) > F(".85")
    assert L*(F(".364")-F(".30")*F(".48"))+F(".05") < F(".83")
    assert L*F(".65")-F("1.50") < F(".83")
    print("Midpoints and residual masses verified")


def scalar_gap():
    m = F(".562")
    x = F(".068")
    k = F(".55")
    v = F("1.40")
    assert lo*F(".415") > v
    assert (1+v/5)/(1+v/3) < 3*m*F(".52")
    assert (lo*F(".415")-x/m)*m/(1+x) > F(2,3)
    a = x/(1+x)
    R = 5*(1+2*x+F(".52")*x*x)/(1+x)
    W = 1/(1/a-k*R/2)
    B = a+k*W**2*(R-5)/2
    V = 5*k*k*B**4/(2*(1-15*k*k*W**2))
    assert B*alpha < x
    assert (B*B+V)/x-x/alpha**2 < -F(".0001")
    assert (B*B+3*V)/(x*x)-1/alpha**2 < F(".00419")
    assert F(".00419")**2 < 4*F(".08")*F(".0001")
    assert F(".00419") < F(".16")*(F(".1")-x)
    assert 1/(1+x-5*k*x*(1+x)/2) <= F("1.06")
    assert 1/(1+x)-5*k*F("1.06")**2*x/2 >= F(".8")
    assert (1+x)**2*F("1.06") < 3
    assert 3*F(".8")-3*F(".8")**2*x > F("2.20")
    assert x**3/2*(1-F("1.65")*x) < F(".0001396")
    print("Scalar value gap verified")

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
    sp.Zstar, sp.Qstar, sp.Bstar = 50*D//100, 225*D//100, 20*D//100
    boxes = [((37*D//20,0,0,0),(15*D//8,D,D,D),0)]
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
            if code == 0 and (sum(a[1:]) < 144*D//100 or sum(b[1:]) > 195*D//100):
                code = -4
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
    assert counts == [936,498,0,1258,0] and depth == 29


def radial():
    Y = F("2.25")
    assert F(".035")+F(".145")*Y/L < F(".375")**2
    assert F("1.633")**2 > F(8,3)
    smallest = 1
    for i in range(60,500):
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
        right = 3*(F(".406")*Y-F(".022"))+h3*Y*p/3+h4*Y*p*p/24+L*tail/(p*p)
        left = (1-gap)*(3+t/2-T*T/6-T**3/3)-5*gap/t
        smallest = min(smallest,left-right)
    print("Radial loss coefficient, lower bound in units 1e-6",int(10**6*smallest))
    assert smallest > F(".0100")


def localized():
    def cap(G):
        return alpha*g1+L*sqrtu(G*((1-2*mu)/kappa+1/F(".63")))
    def upper(Y,z):
        w = F("1.633")*L*z/2
        result = F(".406")*Y+F(".91")*L*Y*z/12+F("1.84")*L*L*Y*z*z/96
        return result+F(".46")*w**5/(30*L*z*z*(1-w/6))
    z = F(".06")
    assert upper(L,z) < F("1.49")
    assert cap(gap+F(".49")*L*z*z/4) < F("2.26")
    assert upper(F("2.26"),z) < F(".96")
    worst = 0
    for j in range(50):
        G = gap*F(j,50)
        Y = cap(gap*F(j+1,50))
        z = F(".06")
        for _ in range(2):
            z = sqrtu(4*(gap-G)/(lo*(F("1.035")-upper(Y,z))))
        assert z < F(".028")
        p = L*z/2
        w = F("1.633")*p
        c = F(".406")*Y-F(".035")+F(".91")*L*Y*z/8+F("1.84")*L*L*Y*z*z/48
        c += F(".46")*F("1.633")**5*L*p**3/(48*(1-w/5))
        worst = max(worst,c/(1-w*w/(2*(1-w/3))))
    assert worst < F(".812")
    print("Largest rotation bound in millionths",int(worst*10**6)+1)


def entropy():
    X = F(".0716")
    assert lo*X**3 > 8*gap*(sqrtu(3)/g0+F("2.5")*X)
    B,c = F("1.194"),F(".812")
    assert lo*B > 2
    assert gap + L*X*X/4 < F(".004646")
    assert (1-c)**2 > F(".004717")*((B*L)**2/2-2*c*c)
    print("Entropy separation verified")


def endpoint():
    for d,h in [(F(1,3),F(".31")), (F(".31"),F(".304"))]:
        assert (1-3*h)**2*(1+L*d)**5*expo(L*d) < 1
    k = 3*F("3.24")/4*(1-F(".242")*lo)
    assert F("1.30")*(1/g0-sqrtu(F(".000098")/k))-F(".364") > F(".305")
    print("Fixed endpoint verified")


if __name__ == "__main__":
    static_split()
    midpoint()
    scalar_gap()
    spectral()
    radial()
    localized()
    entropy()
    endpoint()
    oscillators()
    print("All checks passed for 1.85 <= g <= 1.875.")

