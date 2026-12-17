"""Uniform upper bound on the zero-field scalar susceptibility through beta=7.

Run python3 verify_scalar_susceptibility.py in a directory containing
verify_scalar_fock.py and verify_scalar_fock.cpp, with their prerequisites.
All computations except trial proposals use integers and rational numbers.
"""
from verify_scalar_fock import (F, Q, SCALE, DEG, ETA, DELTA, floor, ceil,
    norm, mean, downset, scalar_tail, quadrature, matrices, node_result,
    input_polynomial, compile_checker, Path, tempfile)

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

ALPHA=F("1.018")
GRID=[1500,1540,1575,1605,1625,1651,1676,1697,1709,1720,1730,1738,1744,1748,1750]
# Bounds in millionths, columns of the table in Section 3.
D_MIN=[164812,141726,120541,101657,88696,71407,54315,39605,31054,23125,15840,9960,5520,2546,1054]
P_MAX=[73,44,30,26,27,29,31,34,35,36,37,38,39,40,40]
SIX_K_MAX=[236044,189758,145308,66440,116122,110969,80525,26744,22797,19087,12346,7000,3128,785]
# Amplitudes and frequencies before rounding to the dyadic grid.
DATA={1697:(1348519863,421352494,5088923920,12981458048),
      1724:(1389467983,440930289,5121647315,13102052484),
      1750:(1429366200,460318430,5152686109,13217481183)}
def trial(k):
    def weight(z):
        others=[j for j in DATA if j!=z]
        a,b=others
        return F((k-a)*(k-b),(z-a)*(z-b))
    v=[int(Q*sum(F(DATA[z][i],10**9)*weight(z) for z in DATA)) for i in range(4)]
    return v[:2],v[2:]

def check_projection():
    # f(b) decreases through b=.272 and is positive at that point.
    r=F(16,49)
    b=F(".272")
    assert 25*(r-b)**2-(F(".326")-b)*(1+b)>0
    assert -50*(r-b)+1-F(".326")+2*b<0

def mark(exe,mass,amps,freqs):
    assert len(amps)==len(freqs)==2 and min(amps+freqs)>0
    w=[F(j,Q) for j in freqs]
    b=[F(j,Q) for j in amps]
    s=mass-2*sum(x/y for x,y in zip(b,w))
    assert s>0
    D=downset([(7,0),(5,1),(3,2),(1,3)])
    Zabs,tail=scalar_tail(D,b,w,s)
    nodes,gap,_=quadrature(s)
    blocks=matrices(D,amps,freqs)
    assert len(D)==20 and sum(v[0] for v in blocks)==896
    lower=upper=missing=F(0)
    poly=[F(0)]*(DEG+1)
    for h,v,_ in nodes:
        lo,hi,p,m=node_result(exe,blocks,h)
        lower+=v*lo
        upper+=v*hi
        missing+=v*m
        poly=[x+v*y for x,y in zip(poly,p)]
    trace_err=tail+2*Zabs*gap+2*ETA*upper
    errZ=trace_err+upper-lower
    errK=trace_err+5*DELTA*upper+missing
    p=[floor(x/lower) for x in poly]
    err=ceil((errZ+errK)/lower+F(DEG+1,SCALE))
    assert lower>errZ
    return p,err

def center(exe,k):
    g=F(k,1000)
    amps,freqs=trial(k)
    mass=ALPHA*g
    q,eq=input_polynomial(mass,amps,freqs)
    t,et=mark(exe,mass,amps,freqs)
    residual=[v-g*g*w for v,w in zip(q,t)]
    e=eq+g*g*et
    d=mean(residual)-e
    R=norm(residual,True)+e
    u=d-5*R
    print(k,"units 1e-9, upper error T, lower mean, upper P norm, lower margin",
          *(int(v*10**9) for v in [ceil(et,10**9),floor(d,10**9),
                                   ceil(R,10**9),floor(u,10**9)]),flush=True)
    i=GRID.index(k)
    assert et<F(435,10**9) and eq<F(1,10**38)
    assert d*10**6>D_MIN[i] and R*10**6<P_MAX[i] and u>0
    return g,q,eq,u

def interval(c0,c1):
    g,q,eq,u=c0
    h,r,er,v=c1
    assert h>g
    diff=norm([x-y for x,y in zip(q,r)])+eq+er
    K=h*h*F("6.75")*diff**2+(h-g)**2+(h*h-g*g)*diff
    # 6K<u+v gives a lower bound by (1-t)^2 u + t^2 v.
    print("from",g,"to",h,"upper bound 6K in units 1e-9",
          int(ceil(6*K,10**9)*10**9),flush=True)
    i=GRID.index(int(g*1000))
    assert 6*K*10**6<SIX_K_MAX[i]
    assert SIX_K_MAX[i]<D_MIN[i]-5*P_MAX[i]+D_MIN[i+1]-5*P_MAX[i+1]
    assert 6*K<u+v

if __name__=="__main__":
    check_projection()
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"checker"
        compile_checker(exe)
        data=[center(exe,k) for k in GRID]
    for c0,c1 in zip(data,data[1:]):
        interval(c0,c1)
    print("Certified g m(g) < 1.018 through g=7/4, using g_c>3/2.")
