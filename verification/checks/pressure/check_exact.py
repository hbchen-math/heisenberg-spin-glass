#!/usr/bin/env python3
"""An independent rational implementation of the cold-side certificate.

Only the nonnegative slope witnesses SLOPES are copied from verify_cold_bound.py.
The copy is cross-checked if that script is present. Their numerical
validity is checked here. No imported code is executed.
Run with Python 3.10 or later, without optimization.
"""
from ast import parse, Assign, Name, literal_eval
from fractions import Fraction as Q
from math import isqrt, sqrt
from pathlib import Path

assert __debug__
HERE = Path(__file__).resolve().parent
SCALE = 10**18
ONE = Q(1)
PI2_MIN = Q("39.478417604357434")
PI2_MAX = Q("39.478417604357435")
N = 24
LIN = Q(".333")
QUAD = Q(".0218")
GAM = Q(".0002868")
SLOPES = [
    1594929, 59144, 1594562, 59091, 1593461, 58934, 1591623, 58672,
    1589045, 58304, 1585721, 57831, 1581646, 57251, 1576810, 56564,
    1571204, 55770, 1564818, 54866, 1557639, 53853, 1549653, 52729,
    1540847, 51493, 1531203, 50144, 1520704, 48681, 1509333, 47102,
    1497070, 45407, 1483895, 43593, 1469787, 41661, 1454724, 39609,
    1438683, 37437, 1421644, 35143, 1403581, 32727, 1384473, 30190,
    1364297, 27531, 1343029, 24752, 1316240, 21103, 1287145, 17347,
    1261732, 14342, 1235013, 11550, 1208890, 9125, 1192397, 7493,
    1168709, 5686, 1148357, 4913, 1127056, 4111, 1104761, 3276,
    1081440, 2406, 1057058, 1501, 1031580, 560, 1006642, 0, 982929, 0,
    958163, 0, 932309, 0, 905330, 0, 877187, 0, 847841, 0, 817252, 0,
    785377, 0, 752174, 0, 717598, 0, 681604, 0, 644145, 0, 605173, 0,
    564637, 0, 522488, 0, 478673, 0, 433138, 0, 385828, 0, 336686, 0,
    285654, 0, 232673, 0, 177680, 0, 120614, 0, 61409, 0, 0, 0,
]


def lower(x):
    return Q((x * SCALE) // 1, SCALE)


def upper(x):
    return -lower(-x)


def sqrt_lower(x):
    assert x >= 0
    return Q(isqrt((x * SCALE**2) // 1), SCALE)


def root_upper(t, g, x):
    # Upper approximation to x f_g(t,x). All arguments are exact rationals.
    assert t > 0 and g > 0 and x > 0
    return upper(2 * x / (t + 2 * g * x + sqrt_lower(t * (t + 4 * g * x))))


def check_machin():
    def partial(den, deg):
        return sum(Q((-1)**j, (2*j+1) * den**(2*j+1))
                   for j in range((deg+1)//2))
    a = 4 * (4 * partial(5, 31) - partial(239, 29))
    b = 4 * (4 * partial(5, 29) - partial(239, 31))
    assert PI2_MIN < 4 * a*a < 4 * b*b < PI2_MAX
    print("Machin bounds verified at degrees 29 and 31.")


def check_termstat():
    def threshold(x):
        return 2 * (4 + 2*(1-2*x)**3) / (x * ((6-Q(35,4)*x)**2 + 24))
    for x,y in [(".39",Q(2,3)), (".45",Q(".625")),
                (".47",Q(".617")), (".50",Q(".600"))]:
        assert threshold(Q(x)) > y
    rows = [(".75",".39",Q(2,3),".672"),
            (".739",".45",Q(".625"),".690"),
            (".723",".47",Q(".625"),".670")]
    for p,x,y,b in rows:
        p, x, b = Q(p), Q(x), Q(b)
        d = 1-p
        assert p > Q(1,2) and x*p < y
        assert (p / (p+d*(1-x*p/y)/(1-x*d/y)))**2 > b > Q(2,3)
    assert Q(".739")**2 + Q(".261")**2 < Q(".617")
    assert Q(".723")**2 + Q(".277")**2 < Q(".600")
    print("The rational threshold and table checks in termstat passed.")


def check_envelope():
    witnesses = SLOPES
    for ref in [HERE / "verify_cold_bound.py", HERE / "verify_cold_bound.py"]:
        if ref.is_file():
            project, = [literal_eval(s.value) for s in parse(ref.read_text()).body
                        if isinstance(s,Assign) and isinstance(s.targets[0],Name)
                        and s.targets[0].id == "SLOPES"]
            assert witnesses == project
            print("Cross-checked all slope witnesses against",ref.name)
    assert len(witnesses) == 130 and min(witnesses) >= 0
    high = []
    for i in range(65):
        z = Q(i,64)
        b,c = (Q(n,10**6) for n in witnesses[2*i:2*i+2])
        bounds = []
        for j in range(0,257,2):
            d = 9**j+7**j
            fj = ((8+z)**j+(8-z)**j)/d
            mj = Q(9**(j+1)-7**(j+1), (j+1)*d)
            dj = Q(j*(9**(j-1)-7**(j-1)),d) if j else Q(0)
            bounds.append(fj+b*(Q(4,7)-mj)+c*(Q(19,8)-dj))
        bounds.append(fj+b*Q(4,7)+c*(Q(19,8)-dj))
        high.append(upper(max(bounds)))
        assert high[-1] >= 0
    integ = sum(x*x+y*y for x,y in zip(high,high[1:]))/128
    assert integ < Q(".382")
    print("Squared envelope ceil to 12 places", -((-integ*10**12)//1))


def tail(n,p):
    return ONE/(PI2_MIN**p * (2*p-1) * (n+Q(1,2))**(2*p-1))


def check_large():
    g,d,n = Q(17,8), Q("4.42368"), 128
    u = [root_upper(PI2_MIN*j*j,g,g*d) for j in range(1,n+1)]
    M = 1/g + 2*sum(u) + 2*g*d*tail(n,1)
    P = 1/g + 2*g*sum(y*y for y in u) + 2*g**3*d**2*tail(n,2)
    assert M < Q(".999963") and P < Q(".552953")
    assert 8*P+4*M < d+4 and g/24 < Q(1,8)
    print("At g=17/8, strict upper bounds", upper(M), upper(P))


def mode_parameters(lo,hi):
    a = Q(12)
    assert 8+Q(2,3)*hi**2 < a
    for _ in range(16):
        sq = sum(root_upper(PI2_MIN*n*n,lo,a)**2 for n in range(1,N+1))
        a = upper(8+16*hi**2*(sq+a*a*tail(N,2)))
    assert a <= Q(19,2)
    u = [None]+[root_upper(PI2_MIN*n*n,lo,a) for n in range(1,N+1)]
    l = lower((1-1/lo)/2-sum(u[2:])-a*tail(N,1))
    assert Q(".078") <= l <= u[1] < 1/hi
    assert a*(1-lo*l)**2/l-PI2_MIN <= 52
    assert 12*(1-1/lo) > 5
    return a,u,l


def band_parameters(lo,hi):
    a,u,l = mode_parameters(lo,hi)
    ell,theta = 4*LIN*hi**2,8*QUAD*lo**4
    assert LIN >= 3*QUAD*hi
    assert ell >= 3*theta*u[1]
    P = 1/lo -1 +4*LIN-8*QUAD*(lo*lo+lo)-48*GAM*(lo-1)**2
    W = []
    for n in range(2,N+1):
        y = lower(l / (n*n-(n*n-1)*lo*l))
        z = u[n]
        assert 0 < y <= z and ell >= 3*theta*z
        def poly(r):
            return ell*r*r-theta*r**3
        slope = (poly(z)-poly(y))/(z-y)
        P -= 2*(slope*y-poly(y))
        W.append(2*(QUAD*PI2_MIN*n*n-1-slope))
        assert W[-1] > 0
    M = a/8
    J = hi*hi*(28+Q(20,3)*(sqrt_lower(M*(M/4+Q(".382")*3*hi*hi/4))+Q(1,SCALE)))
    U = -LIN/2+QUAD+GAM*J+2*N*QUAD+2*tail(N,1)+2*ell*a*tail(N,2)
    bx = 4*QUAD*hi*tail(N,1)-2*GAM*lo
    bv = GAM-2*QUAD*tail(N,1)
    c1 = 1-QUAD*PI2_MIN
    assert c1 > 0 and bv > 0
    return a,l,ell,theta,P,U,bx,bv,c1,W


def choose_witnesses(x,k,hi,W,bv):
    # Only this function uses floats. Its output is arbitrary rational data.
    X,K,G = map(float,(x,k,hi))
    pairs = [(n*n,float(w)) for n,w in enumerate(W,2)]
    def params(v):
        total,out = 0.0,[]
        for m,w in pairs:
            r = (m-1)*K
            eta = r/(v+r)
            d = float(PI2_MAX)*m + K*m*v/(v+r)
            h = sqrt(1+4*G*X/d)
            z = 2/(d*(1+h)+2*G*X)
            total += w*z*z*(2+h+1/h)/4*m/(m-1)*eta**2
            out.append((h,z,eta))
        return total,out
    left,right = 0.0,10000.
    for _ in range(45):
        v = (left+right)/2
        if params(v)[0] > float(bv)-1e-11:
            left = v
        else:
            right = v
    return [tuple(Q(round(y*10**14),10**14) for y in triple)
            for triple in params(right)[1]]


def lower_reciprocals(x,k,hi,W,bv):
    witnesses = choose_witnesses(x,k,hi,W,bv)
    assert len(witnesses)==len(W)==N-1
    A=B=E=H=Q(0)
    for n,(w,(h,z,eta)) in enumerate(zip(W,witnesses),2):
        assert h > 0
        m=n*n
        d=w*z*z*(2+h+1/h)/4
        A+=lower(2*w*z-d*PI2_MAX*m)
        B+=upper(w*z*z*hi*(1+1/h))
        E+=upper(d*m*(1-eta)**2)
        H+=upper(d*m*eta**2/(m-1))
    assert H <= bv
    return A,B,E


def certify_band(lo,hi):
    a,l,ell,theta,P,U,bx,bv,c1,W=band_parameters(lo,hi)
    pending=[(Q(5),a,Q(0),Q(52),0)]
    accepted=[]
    while pending:
        x0,x1,k0,k1,depth=pending.pop()
        if x1*(1-lo*l)**2/l-PI2_MIN < k0:
            continue
        x,k=(x0+x1)/2,(k0+k1)/2
        A,B,E=lower_reciprocals(x,k,hi,W,bv)
        def majorant(X,K):
            r=root_upper(PI2_MIN+K,lo,X)
            assert ell >= 3*theta*r
            return ((P+2*r*(c1+ell*r-theta*r*r))/X+U-A
                    +(bx+B)*X+E*K)
        corners=max(majorant(X,K) for X in (x0,x1) for K in (k0,k1))
        modulus=(16*lo*ell+4*theta)/(PI2_MIN+k0)**3+2*max(0,-P)/x0**3
        bound=corners+modulus*(x1-x0)**2/8
        if bound < 0:
            accepted.append(bound)
            continue
        assert depth < 20
        if 13*(x1-x0)>k1-k0:
            pending.extend([(x0,x,k0,k1,depth+1),(x,x1,k0,k1,depth+1)])
        else:
            pending.extend([(x0,x1,k0,k,depth+1),(x0,x1,k,k1,depth+1)])
    return accepted


def check_bands():
    bands,cells=0,[]
    j=0
    while j < 3750:
        k=min(3750,j+12+j//10)
        lo,hi=Q(7,4)+Q(j,10000),Q(7,4)+Q(k,10000)
        cells.extend(certify_band(lo,hi))
        bands+=1
        j=k
    assert hi==Q(17,8)
    worst=upper(max(cells))
    assert worst < 0
    print("Bands",bands,"strict rectangles",len(cells),
          "largest upper bound rounded up in units of 10^(-18)",worst*SCALE)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_machin()
    check_termstat()
    check_envelope()
    check_large()
    check_bands()
