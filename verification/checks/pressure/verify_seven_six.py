"""Exact comparisons for P176.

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

from verify_seven_five import gain, expo, sqrtu

g0, g1 = F("1.8875"), F("1.90")
lo, L = g0**2, g1**2
alpha, gap = F("1.066"), F(".000215")
mu = 1-F(".242")*L
kappa = 3*lo*mu/4

def ceildiv(a,b):return -(-a//b)
def angular_est(n=300):
    d=2*n
    N=4096
    S=10**9
    coeff=[431,236,171,85,49,25,10,4]
    def H(t):
        return sum(v*(1-(1-2*t)**(2*j+1))/(2000*(2*j+1)) for j,v in enumerate(coeff))
    tab=[int(S*H(F(i,N))) for i in range(N+1)]
    def up(i,j):
        return 1+tab[ceildiv(i*N,j)]
    def down(i,j):
        return tab[i*N//j]
    def sqroot(i):
        return isqrt(i*S*S//d**4)+1
    assert sum(F(".351")**i/factorial(i) for i in range(5))>F("1.42")
    assert sum(F(2,(2*j+1)*3**(2*j+1)) for j in range(5))>F(".693")
    U=F(".351")/d
    V=F(".693")/d
    a=1+int(S*(1+U+U*U))
    b=1+int(S*(1-V+V*V/2))
    cp=[S]
    cm=[S]
    for i in range(d):
        cp.append(ceildiv(cp[-1]*a,S))
        cm.append(ceildiv(cm[-1]*b,S))
    score=0
    for j in range(n):
        for i in range(j+1):
            I,J=i+1,j+1
            m=max(I,j)
            k=I*I*up(1,1)+J*J*up(I,m)+(d-j)**2*up(I,d-J)
            k+=(d-i)**2*(up(J,d-I)-down(m-I,d-i))
            k=2*ceildiv(k,d*d)
            l=ceildiv(I*I*S,d*d)+sum(sqroot(I*t**3) for t in (J,d-j,d-i))
            k+=ceildiv(84*l,1000)
            k+=ceildiv((d-i-j)*cp[I+J],2*d)+ceildiv((J-i)*cp[i]*cm[J],S*d)
            score+=(1 if i==j else 2)*k*k
    print("Forward absolute bound",sqrtu(F(score,(n*S)**2)),flush=True)
    assert score < (n*S*F(".88"))**2

def static_split():
    assert lo*F(".036")/expo(F("1.62")) > F(".025")
    for i in range(92,156):
        assert gain(F(i,100)) > F(".036")
    v=F(".92")
    assert F(".218")*(1+v/7)/(1+v/3)<F(".190")
    assert F(".343")*(1+v/9)/(1+v/3)<F(".294")
    for i in range(125,151):
        assert gain(F(i,100)) > F(".042")
    print("Static grid verified")


def oscillators():
    r,c = 1/L,F(".242")
    assert (1-c-18*r)**2 < 40*(9*r*r-c)
    left = [28662703153688,10130612037868,94703138167101,244524449555935]
    right = [29382382605593,10573481704695,95505728502166,246909937913034]
    grid = [3775,3787,3795,3799,3800]
    d = [10435,5794,2687,1130,740]
    p = [529,276,123,71,68]
    inter = [6181,2758,691,44]

    def compute(exe,k,projected):
        g = F(k,2000)
        pars = [((3800-k)*a+(k-3750)*b)//50 for a,b in zip(left,right)]
        mass = g*(alpha if projected else F("1.062")+F(".32")*(g-g0))
        q,eq = su.input_polynomial(mass,pars[:2],pars[2:])
        t,et = su.mark(exe,mass,pars[:2],pars[2:])
        residual = [v-g*g*w for v,w in zip(q,t)]
        e = eq+g*g*et
        assert eq < F(1,10**38) and et < F(70,10**8)
        if projected:
            i = grid.index(k)
            assert 10**6*(su.mean(residual)-e) > d[i]
            assert 10**6*(su.norm(residual,True)+e) < p[i]
            margin = d[i]-3*p[i]
            assert margin > 0
            print("Projected node",k,margin,flush=True)
        else:
            coeff=[431,236,171,85,49,25,10,4]
            for w,v in zip([abs(r) for r in q[:7]]+[sum(abs(r) for r in q[7:])],coeff):
                assert (w+eq)*F("1.000001") < (g*g)*F(v,1000)
            assert (q[0]-eq)/g**2 > F(".4286")
            assert F(".5610") < mass/g**2 < F(".5627")
            assert (mass-q[0]+eq)/g**2 < F(".1324")
            assert su.norm(residual)+e < F(".000749")
            margin = 0
            print("Full residual node",k,flush=True)
        return g,q,eq,margin

    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"checker"
        su.compile_checker(exe)
        for projected in (True,False):
            nodes = grid if projected else list(range(3775,3801,5))
            data = [compute(exe,k,projected) for k in nodes]
            for i, ((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
                diff = su.norm([x-y for x,y in zip(q,r)])+eq+er
                K = h*h*F("6.75")*diff**2+(h-g)**2+(h*h-g*g)*diff
                if projected:
                    assert 4*K*10**6 < inter[i] < u+v
                else:
                    assert 4*K < F(".002145")


def midpoint():
    assert F(".000749")+F(".002145")/16 < F(".000884")
    assert F(".000884") < F(".0020")*mu*lo
    weight = 1+F(".0025")**2/(4*lo)
    assert weight < F("1.000001")
    assert F(".5627")*weight < F(".563") and F(".1324")*weight < F(".133")
    eps = F(".0020")
    h = F(".0273")
    assert eps+sqrtu(gap/kappa) < h
    assert F(".5610")-eps >= F(".559")
    assert F(".412")+F(".0192")*(1-F(".412"))+eps*sqrtu(1/F(".24")) < F(".4286")
    assert F(".360")+F(".0192")*(1-F(".360"))+h*sqrtu(1/F(".24")) < F(".4286")
    assert lo*F(".360") > F("1.25")
    assert lo*(F("1.30")*F(".48")-F(".364")) > F(".92")
    assert L*(F(".364")-F(".30")*F(".48"))+F(".01") < F(".81")
    assert L*F(".65")-F("1.55") < F(".81")
    print("Midpoints and residual masses verified")
def scalar_gap():
    m = F(".559")
    x = F(".079")
    k = F(".55")
    v = F("1.45")
    assert lo*F(".412") > v
    assert (1+v/5)/(1+v/3) < 3*m*F(".52")
    assert (lo*F(".412")-x/m)*m/(1+x) > F(2,3)
    a = x/(1+x)
    R = 5*(1+2*x+F(".52")*x*x)/(1+x)
    W = 1/(1/a-k*R/2)
    B = a+k*W**2*(R-5)/2
    V = 5*k*k*B**4/(2*(1-15*k*k*W**2))
    assert B*alpha < x
    assert (B*B+V)/x-x/alpha**2 < -F(".000054")
    assert (B*B+3*V)/(x*x)-1/alpha**2 < F(".006782")
    assert F(".006782")**2 < 2*F(".43")*F(".000054")
    assert F(".006782") < F(".43")*(F(".1")-x)
    assert 1/(1+x-5*k*x*(1+x)/2) <= F("1.06")
    assert 1/(1+x)-5*k*F("1.06")**2*x/2 >= F(".8")
    assert (1+x)**2*F("1.06") < 3
    assert 3*F(".8")-3*F(".8")**2*x > F("2.20")
    assert x**3/2*(1-F("1.65")*x) < F(".0002144")
    score=0
    assert F(".797")**2 < F(7,11)
    for j in range(200):
        u=F(j+1,100)
        t=F(".11")*u*u/3
        assert t < F(".15")
        phi=4+2*(1-2*t)**3-t*((6-8*t)**2+24)/3
        score += F(".85")*F(".797")*F(j,100)**2*max(phi,0)/(300*expo(u*u/2)*(F("1.1")+u*u/30)**3)
    print("Curvature in millionths",int(10**6*score),flush=True)
    assert score > F(".43")
    print("Scalar value gap verified")

def spectral():
    D = sp.D
    sp.constants()
    sp.scalar_inequalities()
    assert F(".596") > F(".056")*L*F(".16")
    for n in range(1,10):
        H = 10 if n == 1 else 7*n
        assert F(sp.tL,D)*n*n+3*H*H > 8*H*L
    old = sp.Zstar, sp.Qstar, sp.Bstar
    sp.Zstar, sp.Qstar, sp.Bstar = 51*D//100, 230*D//100, 205*D//1000
    boxes = [((151*D//80,0,0,0),(19*D//10,D,D,D),0)]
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
    assert counts==[177,186,0,376,0] and depth==25



def radial():
    Y = F("2.30")
    assert F(".035")+F(".145")*Y/L < F(".36")**2
    assert F("1.633")**2 > F(8,3)
    theta=1/(1+F(".811")*L)
    d=F(".157")
    assert mu*theta<d<theta+mu*theta**2
    assert mu*(1-2*mu*theta) > d*(1-2*mu)
    assert 1/(F(".75")*lo*d)<F("2.4")
    smallest=1
    for i in range(60,510):
        a,b = F(i,1000), F(i+1,1000)
        s = min(1,F(".205")/a)
        r = sqrtu(1-s*s)
        h3,h4 = F(".91"), F("1.84")
        if s*s <= F(4,5):
            h3 = min(h3, F(".190")*r**3+F(".300")*r*r*s+
                     F(".735")*r*s*s+F(".910")*s**3)
        if s*s <= F(1,2):
            h4 = min(h4, F(".294")*r**4+F(".524")*r**3*s+
                     F("1.266")*r*r*s*s+F("7.360")*r*s**3+F("1.840")*s**4)
        p,t,T = L*b/2, lo*a*a/4, L*b*b/4
        w = F("1.633")*p
        assert w < 10 and 2*T < 5
        tail = sum((k-5)*(F(".36") if k == 6 else F(".46"))*w**k/factorial(k)
                   for k in range(6,11))
        tail += F(".46")*6*w**11/(factorial(11)*(1-w/10))
        factor = L**2*F("2.4")
        for j in range(1010,1150):
            y = F(j+1,500)
            G = max(F(0),F(j,500)-alpha*g1)**2/factor
            right = 3*(F(".406")*y-F(".025"))+h3*y*p/3+h4*y*p*p/24+L*tail/(p*p)
            left = (1-gap+G)*(3+t/2-T*T/6-T**3/3)-5*gap/t+5*G/T
            smallest = min(smallest,left-right)
    print("Radial lower margin in units 1e-6",int(10**6*smallest))
    assert smallest > F(".008")
def localized():
    def cap(G):
        return alpha*g1+L*sqrtu(G*F("2.4"))
    def upper(Y,z):
        w = F("1.633")*L*z/2
        result = F(".406")*Y+F(".91")*L*Y*z/12+F("1.84")*L*L*Y*z*z/96
        return result+F(".46")*w**5/(30*L*z*z*(1-w/6))
    z = F(".06")
    assert upper(L,z) < F("1.53")
    assert cap(gap+F(".53")*L*z*z/4) < F("2.30")
    assert upper(F("2.30"),z) < F(".98")
    worst = 0
    for j in range(50):
        G = gap*F(j,50)
        Y = cap(gap*F(j+1,50))
        h = F(".0020")+sqrtu(gap*F(j+1,50)/kappa)
        a = L*(F(".133")+h*sqrtu(1/F(".24")-1)+F(".0192")*F(".64"))+F(".01")
        assert (F(".563")+h)*L-F("1.50") < a
        delta = lo*F(".042")/expo(2*a)
        z = F(".06")
        for _ in range(2):
            z = sqrtu(4*(gap-G)/(lo*((1+delta)-upper(Y,z))))
        assert z < F(".035")
        p = L*z/2
        w = F("1.633")*p
        c = F(".406")*Y-delta+F(".91")*L*Y*z/8+F("1.84")*L*L*Y*z*z/48
        c += F(".46")*F("1.633")**5*L*p**3/(48*(1-w/5))
        worst = max(worst,c/(1-w*w/(2*(1-w/3))))
    assert worst < F(".833")
    print("Largest rotation bound in millionths",int(worst*10**6)+1)



def entropy():
    X = F(".0816")
    assert lo*X**3 > 8*gap*(sqrtu(3)/g0+F("2.5")*X)
    assert gap+L*X*X/4 < F(".006225")
    h=F(".0273")
    assert h+F(".409")*F(".035") < F(".042")
    assert h+F(".817")*F(".035") < F(".056")
    assert F(".30")+F(".0192")*F(".70")+F(".056")*sqrtu(1/F(".24")) < F(".4286")
    u=2/L
    r=F(".833")*u
    B,A,t=F("1.041"),F(".88"),F(".137")
    def log(y):
        z=t*(y-r)
        a=abs(z)
        assert a<1
        return sum((-1)**(k+1)*z**k/k for k in range(1,11))-a**11/(11*(1-a))
    assert (A+u)*log(B)/(2*B)+(A-u)*log(-B)/(2*B)+(1-A/B)*log(0)>F(".00643")
    for d,h in [(F(1,3),F(".31")), (F(".31"),F(".3048"))]:
        assert (1-3*h)**2*(1+L*d)**5*expo(L*d) < 1
    print("Entropy separation and endpoint verified")


if __name__ == "__main__":
    angular_est()
    static_split()
    midpoint()
    scalar_gap()
    spectral()
    radial()
    localized()
    entropy()
    oscillators()
    print("All checks passed for 1.8875 <= g <= 1.900.")
