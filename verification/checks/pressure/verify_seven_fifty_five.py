"""Exact comparisons for P169.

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

g0, g1 = F("1.875"), F("1.8875")
lo, L = g0**2, g1**2
alpha, gap = F("1.062"), F(".000185")
mu = 1-F(".242")*L
kappa = 3*lo*mu/4

def ceildiv(a,b):return -(-a//b)
def angular_est(n=512):
    d=2*n
    scale=10**10
    # T[k] upper bound on 2^(k/d) in units 1/scale, negative indices handled by array offset
    a=sum(F(2,(2*j+1)*3**(2*j+1)) for j in range(7))
    assert F(".693147") < a < a+F(2,15*3**15)*F(9,8) < F(".693148")
    cp=[scale]
    cm=[scale]
    a=ceildiv(scale*693148,10**6*d)
    h=ceildiv(scale*693147**2,2*(10**6*d)**2)
    u=scale+a+ceildiv(a*a,scale)
    v=scale-693147*scale//(10**6*d)+h
    for j in range(2*d):
        cp.append(ceildiv(cp[-1]*u,scale))
        cm.append(ceildiv(cm[-1]*v,scale))
    t=cp+cm[:0:-1]
    score=0
    for j in range(n):
        for i in range(j+1):
            if i==0:cx=cy=0
            else:
                cx=4*i*i*scale*(3*j*(d-j)-i*d)//(d*d*3*j*(d-j))
                cy=4*i*scale*(3*j*(d-j)-i*d)//(3*d*d*(d-i))
            mx=10*d*scale
            for z,l in [(1,1),(0,2),(-2,8)]:
                a=ceildiv((d-i-j)*t[z*(i+j+(2 if z>0 else 0))],2*d)
                b=ceildiv((j+1-i)*t[z*i-j-1],d)
                value=4*(i+1)*scale+(d-i-j)*a+(d-i)*b
                value+=max(0,l*(a+b)*(i+1)-d*cx)+max(0,l*a*(j+1)-d*cy)
                mx=min(mx,value)
            score+=(1 if i==j else 2)*mx*mx
    assert score < (d*n*scale*F("1.041"))**2
    print("Upper bound on the angular norm",sqrtu(F(score,(d*n*scale)**2)))

def static_split():
    assert lo*F(".035")/expo(F("1.68")) > F(".022")
    for i in range(125,151):
        assert gain(F(i,100)) > F(".042")
    print("Static grid verified")


def oscillators():
    r,c = 1/L,F(".242")
    assert (1-c-18*r)**2 < 40*(9*r*r-c)
    left = [28662703153688,10130612037868,94703138167101,244524449555935]
    right = [29382382605593,10573481704695,95505728502166,246909937913034]
    grid = [3750,3762,3770,3774,3775]
    d = [10238,5610,2511,957,569]
    p = [555,276,108,67,72]
    inter = [6077,2711,680,43]

    def compute(exe,k,projected):
        g = F(k,2000)
        pars = [((3800-k)*a+(k-3750)*b)//50 for a,b in zip(left,right)]
        mass = g*(alpha if projected else F("1.058")+F(".32")*(g-g0))
        q,eq = su.input_polynomial(mass,pars[:2],pars[2:])
        t,et = su.mark(exe,mass,pars[:2],pars[2:])
        residual = [v-g*g*w for v,w in zip(q,t)]
        e = eq+g*g*et
        assert eq < F(1,10**38) and et < F(67,10**8)
        if projected:
            i = grid.index(k)
            assert 10**6*(su.mean(residual)-e) > d[i]
            assert 10**6*(su.norm(residual,True)+e) < p[i]
            margin = d[i]-3*p[i]
            assert margin > 0
            print("Projected node",k,margin,flush=True)
        else:
            assert (q[0]-eq)/g**2 > F(".4303")
            assert F(".5626") < mass/g**2 < F(".5643")
            assert (mass-q[0]+eq)/g**2 < F(".1324")
            assert su.norm(residual)+e < F(".000579")
            margin = 0
            print("Full residual node",k,flush=True)
        return g,q,eq,margin

    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"checker"
        su.compile_checker(exe)
        for projected in (True,False):
            nodes = grid if projected else list(range(3750,3776,5))
            data = [compute(exe,k,projected) for k in nodes]
            for i, ((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
                diff = su.norm([x-y for x,y in zip(q,r)])+eq+er
                K = h*h*F("6.75")*diff**2+(h-g)**2+(h*h-g*g)*diff
                if projected:
                    assert 4*K*10**6 < inter[i] < u+v
                else:
                    assert 4*K < F(".002102")


def midpoint():
    assert F(".000579")+F(".002102")/16 < F(".000711")
    assert F(".000711") < F(".0015")*mu*lo
    weight = 1+F(".0025")**2/(4*lo)
    assert weight < F("1.000001")
    assert F(".5643")*weight < F(".565") and F(".1324")*weight < F(".133")
    eps = F(".0015")
    h = F(".0241")
    assert eps+sqrtu(gap/kappa) < h
    assert F(".5626")-eps > F(".561")
    assert F(".415")+F(".0192")*(1-F(".415"))+eps*sqrtu(1/F(".24")) < F(".4303")
    assert F(".368")+F(".0192")*(1-F(".368"))+h*sqrtu(1/F(".24")) < F(".4303")
    assert lo*F(".368") > F("1.25")
    assert lo*(F("1.30")*F(".48")-F(".364")) > F(".85")
    assert L*(F(".364")-F(".30")*F(".48"))+F(".05") < F(".84")
    assert L*F(".65")-F("1.50") < F(".84")
    print("Midpoints and residual masses verified")
def scalar_gap():
    m = F(".561")
    x = F(".075")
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
    assert (B*B+V)/x-x/alpha**2 < -F(".000218")
    assert (B*B+3*V)/(x*x)-1/alpha**2 < F(".00388")
    assert F(".00388")**2 < 4*F(".08")*F(".000218")
    assert F(".00388") < F(".16")*(F(".1")-x)
    assert 1/(1+x-5*k*x*(1+x)/2) <= F("1.06")
    assert 1/(1+x)-5*k*F("1.06")**2*x/2 >= F(".8")
    assert (1+x)**2*F("1.06") < 3
    assert 3*F(".8")-3*F(".8")**2*x > F("2.20")
    assert x**3/2*(1-F("1.65")*x) < F(".0001849")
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
    sp.Zstar, sp.Qstar, sp.Bstar = 50*D//100, 227*D//100, 20*D//100
    boxes = [((15*D//8,0,0,0),(151*D//80,D,D,D),0)]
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
    assert counts == [2948,1248,0,4093,0] and depth == 37


def radial():
    Y = F("2.27")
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
        factor = L**2*((1-2*mu)/kappa+1/F(".63"))
        for j in range(400,454):
            y = F(j+1,200)
            G = max(F(0),F(j,200)-alpha*g1)**2/factor
            right = 3*(F(".406")*y-F(".022"))+h3*y*p/3+h4*y*p*p/24+L*tail/(p*p)
            left = (1-gap+G)*(3+t/2-T*T/6-T**3/3)-5*gap/t+5*G/T
            smallest = min(smallest,left-right)
    print("Radial lower margin in units 1e-6",int(10**6*smallest))
    assert smallest > F(".01")
def localized():
    def cap(G):
        return alpha*g1+L*sqrtu(G*((1-2*mu)/kappa+1/F(".63")))
    def upper(Y,z):
        w = F("1.633")*L*z/2
        result = F(".406")*Y+F(".91")*L*Y*z/12+F("1.84")*L*L*Y*z*z/96
        return result+F(".46")*w**5/(30*L*z*z*(1-w/6))
    z = F(".06")
    assert upper(L,z) < F("1.51")
    assert cap(gap+F(".51")*L*z*z/4) < F("2.30")
    assert upper(F("2.30"),z) < F(".98")
    worst = 0
    for j in range(50):
        G = gap*F(j,50)
        Y = cap(gap*F(j+1,50))
        h = F(".0015")+sqrtu(gap*F(j+1,50)/kappa)
        a = L*(F(".133")+h*sqrtu(1/F(".24")-1)+F(".0192")*F(".632"))+F(".01")
        assert (F(".565")+h)*L-F("1.50") < a
        delta = lo*F(".042")/expo(2*a)
        z = F(".06")
        for _ in range(2):
            z = sqrtu(4*(gap-G)/(lo*((1+delta)-upper(Y,z))))
        assert z < F(".032")
        p = L*z/2
        w = F("1.633")*p
        c = F(".406")*Y-delta+F(".91")*L*Y*z/8+F("1.84")*L*L*Y*z*z/48
        c += F(".46")*F("1.633")**5*L*p**3/(48*(1-w/5))
        worst = max(worst,c/(1-w*w/(2*(1-w/3))))
    assert worst < F(".825")
    print("Largest rotation bound in millionths",int(worst*10**6)+1)



def entropy():
    X = F(".0779")
    assert lo*X**3 > 8*gap*(sqrtu(3)/g0+F("2.5")*X)
    B,c = F("1.041"),F(".825")
    assert lo*B > 2
    assert gap + L*X*X/4 < F(".005590")
    p,q = F(1,2)+1/(L*B),F(1,2)+c/(L*B)
    assert (p-q)**2/(2*q*(1-q))+(2*q-1)*(p-q)**3/(6*q*q*(1-q)**2) > F(".005745")
    for d,h in [(F(1,3),F(".31")), (F(".31"),F(".304"))]:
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
    print("All checks passed for 1.875 <= g <= 1.8875.")
