"""Integer and rational checks for P054.

Python 3.10+, NumPy, SciPy, g++ with C++17 and __int128.
Put the five helpers listed below in the same directory as this script. Verify the earlier lemmas
and separately run verify_two_loops.py, verify_skew.py,
verify_weighted_two_loops.py, verify_crossing_gain.py,
verify_static_projection.py, and verify_angular_projection_gain.py.
"""
from fractions import Fraction as R
from math import comb, factorial as fac, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys

if not __debug__:
    raise RuntimeError("Assertions required.")
sys.dont_write_bytecode=True
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import verify_stationary_spectrum as sp
import verify_scalar_susceptibility as su  # verify_scalar_fock.py and .cpp
from verify_audit_upper_76 import gain, exp_poly, exp_up, log_box

g0,g1=R(51,25),R(409,200)
lo,L=g0*g0,g1*g1
alpha,gamma=R('1.11058'),R('.001063')
base=alpha*g1
mu=1-R('.216')*L
kappa=3*lo*mu/4
eps=R('.00046')
mlo,midlo=R('.5424'),R('.407')
facY=R('2.26')
cap,start,slope=map(R,('2.575','2.404','.79'))

def sqrt_up(x):
    assert x>=0
    return R(1+isqrt((x*10**24)//1),10**12)

def up(x):
    return -((-x)//1)

def nodes():
    r=1/L
    assert (1-R('.216')-32*r)**2<68*(16*r*r-R('.216'))
    start=(33263223091155,13106778142569,99634514413589,259329959176398)
    left=(33532517790266,13292174483796,99912898002967,260171467072556)
    right=(33802378405564,13479195310934,100190831932975,261012211265195)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'fock'
        su.compile_checker(exe)
        for projected in (True,False):
            grid=(4080,4085,4088,4089,4090) if projected else tuple((4080,4082,4084,4086,4088,4090))
            data=[]
            for j in grid:
                g=R(j,2000)
                pars=[((4100-j)*(4082-j)*a+2*(j-4064)*(4100-j)*b+(j-4082)*(j-4064)*c)//648
                      for a,b,c in zip(start,left,right)]
                mass=g*(alpha if projected else R('1.108867')+R('.303')*(g-g0))
                q,eq=su.input_polynomial(mass,pars[:2],pars[2:])
                t,et=su.mark(exe,mass,pars[:2],pars[2:])
                assert eq<R(1,10**38) and et<R(130,10**8)
                diff=[x-g*g*y for x,y in zip(q,t)]
                err=eq+g*g*et
                if projected:
                    d=int(10**6*(su.mean(diff)-err))
                    p=up(10**6*(su.norm(diff,True)+err))
                    print('Projection',j,d,p,d-4*p,flush=True)
                    margin=d-4*p
                    assert margin>0
                else:
                    print('Full',j,up(10**6*(su.norm(diff)+err)),flush=True)
                    assert su.norm(diff)+err<R('.000110')
                    assert (sum(a*R(24,100)**(2*i)/(2*i+1) for i,a in enumerate(q))+eq)/(g*g)<R('.4165')
                    assert (q[0]-eq)/(g*g)>R('.41115')
                    assert (q[1]-eq)/(g*g)>R('.2221')
                    assert (q[2]-eq)/(g*g)>R('.17')
                    assert R('.5429')<mass/(g*g)<R('.5436')
                    assert (mass-q[0]+eq)/(g*g)<R('.1319')
                    assert (su.norm(q,True)+eq)/(g*g)<R('.1509')
                    margin=0
                data.append((g,q,eq,margin))
            for i,((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
                dr=su.norm([x-y for x,y in zip(q,r)])+eq+er
                K=R('6.75')*h*h*dr*dr+(h-g)**2+(h*h-g*g)*dr
                print('Upper 5K/4K',grid[i],up((5 if projected else 4)*K*10**6),flush=True)
                if projected:
                    assert 5*K*10**6<u+v
                else:
                    assert 4*K<R('.00043')
    assert R('.000110')+R('.00043')/16<eps*lo*mu
    assert 1+R('.0010')**2/(4*lo)<R('1.000001')
    assert R('.5436')*R('1.000001')+eps<R('.547')
    assert R('.1319')*R('1.000001')<R('.132')
    assert R('.1509')*R('1.000001')<R('.151')
    assert R('.5429')-eps>mlo
    assert midlo+R('.1')**2/3*(1-midlo)+eps*sqrt_up(10)<R('.41115')
    assert R('.4165')*R('1.000001')<R('.417')

def curvature():
    x=R('.192')
    k=R('.55')
    v=R('1.31')
    assert lo*midlo-x/mlo>v and v*mlo>R(2,3)
    assert 5*(1+v/5)<9*(1+v/3)*mlo
    W=x/(1+x-5*k*x*(1+x)/2)
    assert 0<W<R('.220')
    assert R('.797')**2<R(7,11)
    value=0
    for i in range(200):
        r=R(i+1,100)
        theta=k*R('.220')*r*r/2
        phi=4+2*(1-2*theta)**3-k*theta*((6-8*theta)**2+24)/2
        assert theta<=R('.242') and phi>0
        term=R(i,100)**2*exp_poly(-r*r/2,13)
        value+=(1-3*x/2)*R('.797')*term*phi/(300*(1+k*x*r*r/2)**3)
    print("Curvature lower bound in 1e-6",int(value*10**6))
    assert value>R('.49')

def scalar_gap():
    x=R('.1453')
    k=R('.538')
    v=R('1.60')
    assert lo*midlo>v and (1+v/5)/(1+v/3)<3*mlo*R('.53')
    v=R('1.395')
    t=R('1.18')
    assert lo*midlo-x/mlo>v and v*mlo>t*(1+t/3)/(1+t)
    assert 1-(1+t/5)*(1+t)/(3*(1+t/3)**2)<k
    assert 1-(1+v/5)/(1+v/3)/(3*mlo)>R('.463')
    a=x/(1+x)
    r=5*(1+2*x+R('.53')*x*x)/(1+x)
    W=1/(1/a-k*r/2)
    assert 0<W<R('1.09')*x and k*R('1.09')**2*x<1/(1+x) and 15*k*k*W*W<1
    B0=a+k*W*W*(r-5)/2
    V0=5*k*k*B0**4/(2*(1-15*k*k*W*W))
    U=k*(B0*B0+V0)/(1+2*k*(a-k*W*W))
    B=a+U*(r-5)/2
    V=5*k*k*B**4/(2*(1-15*k*k*W*W))
    assert B*alpha<x
    J=(B*B+V)/x-x/alpha**2
    Jp=(B*B+3*V)/x**2-1/alpha**2
    print("Upper J,J' in units of 1e-9",up(J*10**9),up(Jp*10**9))
    assert J<-R('.000378') and Jp<R('.0192')
    assert R('.0192')**2<2*R('.49')*R('.000378')
    assert R('.0192')<R('.49')*(R('.192')-x)
    assert R('.684')**2>R('.463')
    value=0
    n=500
    for i in range(n):
        l,h=x*i/n,x*(i+1)/n
        a=1/(1+l)
        r=5*(1+2*h+R('.53')*h*h)/(1+h)
        w=1/(1+h-k*h*r/2)
        assert w>0 and 1-15*k*k*h*h*w*w>0
        b0=a+k*h*w*w*(r-5)/2
        v0=5*k*k*b0**4/(2*(1-15*k*k*h*h*w*w))
        u=k*(b0*b0+h*h*v0)/(1+2*k*max(R(0),l/(1+l)-k*h*h*w*w))
        b=a+h*u*(r-5)/2
        coeff=1/(1+h)-(1+h*b)*k*w/2
        lower=R('.463')/(1+R('.684')*7*h/2)**2/(1+k*7*h/2)
        assert coeff>0 and lower>0
        value+=(h**3-l**3)*(b**3-5*l*coeff*lower)/2
    print('Scalar gap upper bound in units of 1e-9',up(value*10**9))
    assert value*10**9<1062000
    assert R('.001062')+R('.0000005')<gamma

def response_cap():
    u=1-R('.218')*L
    c=R('1.425')*lo
    theta=1/(1+R('.811')*L)
    t=R('.124')
    assert R('.216')+R('1.5')*19*R('.008')**2<R('.218')
    assert R('.811')*R('3.14159')**2>8
    assert 3*lo*theta/4>R('.63')
    a,A,s=map(R,('.210','.216','.153'))
    assert R('.547')<=R('.332')+A and mlo>=R('.332')+a
    assert R('.151')+eps<s
    det=lambda b:theta*b+2*t*theta*theta*b*b-t*t
    C=lambda b:(theta+(1-theta)**2*b-2*t*(1-b))/det(b)
    b0,b1=u+c*a*a,u+c*(A*A+s*s)
    assert 0<det(u)<det(b0)<det(b1)
    assert theta-t-theta*(1-theta)*b1>0 and theta-(1+theta)*t>0
    energy=C(u)+c*a*a*(C(b1)-C(u))/(b1-u)
    shift=c*A*(theta-(1-theta)*t-2*t*t+2*theta*theta*t*b1)/det(b0)
    print("Energy and shift coefficients in 1e-6",up(energy*10**6),up(shift*10**6))
    target=sqrt_up(4*energy/(3*lo))+shift*2*sqrt_up(R('.0155'))/(3*lo)
    print("Local response squared coefficient upper in 1e-6",up(target**2*10**6))
    assert target**2<facY

table=[tuple(map(R,x)) for x in [
    ('.49','.58'),('.50','.565'),('.51','.550'),('.52','.525'),('.53','.49'),('.54','.445'),
    ('.55','.425'),('.56','.41'),('.575','.39'),('.60','.35'),('1','.32')]]
def spectral():
    D=sp.D
    sp.constants()
    sp.scalar_inequalities()
    assert R('.596')>R('.112')*L and slope>1/L
    for n in range(1,10):
        h=10 if n==1 else 7*n
        assert R(sp.tL,D)*n*n+3*h*h>8*h*L
    old=sp.Zstar,sp.Qstar,sp.Bstar
    sp.Zstar,sp.Bstar=580*D//1000,2165*D//10000
    assert g0*D==int(g0*D) and g1*D==int(g1*D)
    boxes=[((int(g0*D),0,0,0),(int(g1*D),D,D,D),0)]
    counts=[0]*5
    depth=0
    try:
        while boxes:
            l,h,j=boxes.pop()
            a=(l[0],)+tuple(max(l[1:i+1]) for i in (1,2,3))
            b=(h[0],)+tuple(min(h[i:]) for i in (1,2,3))
            if any(u>v for u,v in zip(a,b)):
                continue
            m=R(sum(b[1:]),3*D)
            sp.Qstar=int(D*min(cap,max(start,(slope*start-m)/(slope-1/L))))
            assert 2*D<sp.Qstar<3*D
            sp.Zstar=int(D*next(z for t,z in table if m<=t))
            code=sp.cell(a,b)
            if code==0 and (sum(a[1:])<1410*D//1000 or sum(b[1:])>1905*D//1000):
                code=-4
            if code>=0:
                counts[code]+=1
                depth=max(depth,j)
                continue
            weights=(27,20,20,20)
            i=max(range(4),key=lambda i:weights[i]*(b[i]-a[i]))
            m=(a[i]+b[i])//2
            assert j<60 and a[i]<m<b[i]
            boxes.append((a,b[:i]+(m,)+b[i+1:],j+1))
            boxes.append((a[:i]+(m,)+a[i+1:],b,j+1))
    finally:
        sp.Zstar,sp.Qstar,sp.Bstar=old
    print("Spectral boxes",counts,"maximum depth",depth)
    assert counts==[4667,462,0,2052,0] and depth==26


def c2(v):
    return R('.406')-R('.024')*v/(1+v/3)

from functools import lru_cache

@lru_cache(None)
def pr(v,A,cov=0):
    assert R('.5')<=v<=R('1.70') and 0<=A<=R('1.5')
    row=max(j for j in (50,60,70,75,80,90,100,110,120,130,140,150,160,170) if 100*v>=j)
    if row<=90:c,d=R(3*row,1000),R(0)
    elif row==100:c,d=R('.294'),R('.011')
    else:c,d=R(100+2*row,1000),R(row-90,1000)
    return 1/(1+(1-c*A+d*A*A)*(exp_up(A)**2-1))

def gainend(e,f,v,A,cov=0):
    return lo*min(e,pr(v,A)*(e+f*A))

def static():
    assert R(500,121) < lo < L < R(125,27)
    assert L*R('1.011')<=R('4.25')
    for i in range(150,341):
        v=R(i,200)
        a=gain(v)
        e=a-R('.024')*v/(1+v)
        assert e>R('.022')
        if i>=180:assert e>R('.024')
        if i>=200:assert e>R('.026')
        if i>=240:
            assert e>R('.02855')
        if i>=260:assert e>R('.02960')
        if i>=280:assert e>R('.03053')
        if i>=300:assert e>R('.03130')
        if i>=320:assert e>R('.03210')
        if i>=228:
            assert e>R('.0279')
            ell=R('.406')*(1+v/3)/(1+v)-a
            assert ell>R('.187')
            assert (1+v/5)/(3*(1+v))>R('.865')*ell
            assert R('.502')**2>1-R('.865')**2
        if i==330:
            assert e>R('.03245')
        if i==340:
            assert e>R('.0328')
        val=0
        for j in range(15):
            val+=(-v)**j/fac(j)*sum((-1)**k*comb(j,k)*
                (R(1,2*k+1)+2*v/(2*k+3)+v*v/(2*k+5)) for k in range(j+1))
        assert (val-1)/(1+v)**2<R('.23')**2
        if v<=R('1.65'):
            assert (val-1)/(1+v)**2<R('.227')**2
    assert c2(R(1))<=R('.388')
    for idx,(ml,mh,v0,e,c,d) in enumerate(rows):
        assert lo*(R('1.30')*ml-R('.364'))>=v0
        assert c2(v0)<=c
        B=L*sqrt_up((1-ml)*(R('.364')-R('.30')*ml))*R('.23')
        A=L*(R('.364')-R('.30')*ml)+R('.005')
        C=L*mh-R('1.70')
        for j in range(int(v0*200),340):
            v=R(j,200)
            assert gain(v)-R('.024')*v/(1+v)>e
        if v0<R('1.20'):
            d1=gainend(R('.02818'),R('.046'),v0,A)
        else:
            d1=gainend(e+R('.00102'),R('.05835'),v0,A)
        d2=gainend(R('.03434'),R('.048'),R('1.70'),C)
        print('Static row gains in units 1e-6',idx,int(d1*10**6),int(d2*10**6))
        assert d1>d and d2>d
    print("Static estimates passed.")

rows=[tuple(map(R,row)) for row in [
    ('.47','.49','1.01','.0263','.3879','.0584'),
    ('.49','.50','1.105','.0275','.3867','.0608'),
    ('.50','.505','1.175','.0283','.3858','.0616'),
    ('.505','.51','1.20','.02855','.3855','.0735'),
    ('.51','.52','1.21','.02865','.3854','.0743'),
    ('.52','.53','1.26','.0292','.3848','.0756'),
    ('.53','.535','1.315','.02975','.3841','.0777'),
    ('.535','.54','1.36','.0301','.3836','.0783'),
    ('.54','.55','1.385','.0304','.3833','.0796'),
    ('.55','.60','1.42','.0307','.3829','.0797'),
    ('.60','.625','1.70','.0328','.3800','.0727'),
    ('.625','.635','1.70','.0328','.3800','.0700')]]

def remote():
    assert R('.035')+R('.145')*cap/L<R('.357')**2
    assert R('1.633')**2>R(8,3)
    assert R(5,9)<cap/lo<R('.629')
    assert 3*lo>4*R('1.35')*(1+R(2,3)*L*R('.629')**2)
    assert cap/lo<R('.622')
    for v,t,b in [(R('1.01'),R('.68'),R('1.75')),(R('1.21'),R('.82'),R('1.80'))]:
        k=R('1.5')-R(5,6)*(1+t/5)*(1+t)/(1+t/3)**2
        a=t*(1+t/3)/(1+t)/v
        assert 3*lo>4*b*(1+L*max(R(2,3)*a*a,k*R('.622')**2))
    q0=slope*sqrt_up(R('1.80'))
    q1=sqrt_up(1/(R('1.39')*L**2))
    tiny=R(1,10**12)
    cuts=(start+(start-base)*(q1-tiny)/(q0-q1+tiny),start+(start-base)*q1/(q0-q1-tiny))
    assert base<start<cuts[0]<cuts[1]<cap
    margins=[1]*len(rows)
    for i in range(123,580):
        a,b=R(i,1000),R(i+1,1000)
        s=min(R(1),R('.2165')/a)
        r=sqrt_up(1-s*s)
        h3,h4=R('.91'),R('1.84')
        if s*s<=R(4,5):
            h3=min(h3,R('.19')*r**3+R('.3')*r*r*s+(R('.601') if s*s<=R(1,2) else R('.735'))*r*s*s+h3*s**3)
        if s*s<=R(1,2):
            h4=min(h4,R('.294')*r**4+R('.524')*r**3*s+R('1.266')*r*r*s*s+4*h4*r*s**3+h4*s**4)
        lower,upper=lo*a*a/4,L*b*b/4
        p=L*b/2
        w=R('1.633')*p
        assert 0<w<2 and 0<lower<upper<R(5,2)
        tail=R('.357')*w**6/fac(6)
        tail+=R('.46')*sum((k-5)*w**k/fac(k) for k in range(7,11))
        tail+=R('.46')*6*w**11/(fac(11)*(1-w/10))
        H=3+lower/2-upper**2/6-upper**3/3
        for j,(ml,mh,_,_,c,d) in enumerate(rows):
            s0,t0=(L*mh,1/L) if mh<=R('.54') else (start,slope)
            if a>=next(z for t,z in table if ml<t):continue
            A=(1-gamma)*H-5*gamma/lower+3*d-tail*L/(p*p)
            B=3*c+h3*p/3+h4*p*p/24
            E=(H+5/upper)*(R('1.75') if ml<R('.51') else R('1.80'))*t0*t0
            assert B>0 and E>0
            if mh<=R('.54'):
                y=min(cap,s0+B/(2*E))
                val=A-B*y+E*max(0,y-s0)**2
            else:
                F=(H+5/upper)/(R('1.39')*L**2)
                assert cap-base<L*sqrt_up(R('1.39')*R('.0048'))-R(1,10**10)
                cutL,cutH=cuts
                y=min(cutH,base+B/(2*F))
                val=A-B*y+F*max(0,y-base)**2
                y=min(cap,max(cutL,s0+B/(2*E)))
                val=min(val,A-B*y+E*max(0,y-s0)**2)
            margins[j]=min(margins[j],val)
    print('Remote margin lower in 1e-6',[int(10**6*t) for t in margins])
    assert min(margins)>R('.001')

z0=R('.123')
def Y(G):
    assert 0<=G<R('.0155')
    return base+L*sqrt_up(facY*G)
def bound(z,y,c=R('.406'),d=0):
    p=L*z/2
    w=R('1.633')*p
    return c*y-d+R('.91')*y*p/6+R('1.84')*y*p*p/24+R('.46')*L*w**5/(120*p*p*(1-w/6))
def A(h):
    r=R('.4')
    return max(L*(R('.132')-R('.2221')*r**2/3-R('.17')*r**4/5+h*sqrt_up(R('1.5')))/(1-r*r)+R('.005'),L*(R('.5572')+h)-R('1.70'))
def vlo(h):
    b=R('.4')
    return lo*(R('.41115')+R('.2221')*b*b/3+R('.17')*b**4/5-R('.5437')*b*b-h*sqrt_up(1/b-2*b*b+b**4))/(1-b*b)-R('.005')
mu1=1-R('.1895')*L
kappa1=3*lo*mu1/4
def intermediate():
    G=R('.0048')
    h=eps+sqrt_up(G/kappa)
    v=vlo(h);a=A(h);t=R('.020')
    assert L*(1+R('.0135'))<R('4.25') and R('.00015')*(R('4.25')-R('1.20'))+R('.01025')*R('.005')<R('.00052')
    assert v>=R('.70') and a<R('1.39')
    assert L*(R('.5437')+h+t)-R('1.70')<=a
    prob=pr(R('.70'),a)
    assert R('.216')-prob*(R('.216')-R('.133'))<R('.2087')
    assert L-R('.70')<R('4.25')-R('.70') and L*(1+t)-R('1.70')<R('4.25')-R('.80')
    h=eps+sqrt_up(4*G/(3*lo*(1-R('.2087')*L)))
    v=vlo(h);a=A(h)
    assert v>=R('.80') and a<R('1.30')
    assert L*(R('.5437')+h+t)-R('1.70')<=a
    prob=pr(R('.80'),a)
    assert R('.216')-prob*(R('.216')-R('.127'))<R('.2064')
    assert R('.547')+sqrt_up(G*facY)<R('.652')
    assert 5*(1+R('.75')/5)<9*(1+R('.75')/3)*R('.652')
    u=1-R('.2064')*L
    c=3*lo/2
    l,H,s=map(R,('.2024','.224','.153'))
    W=(u+c*s*s)/(u*(u+c*(l*l+s*s)))
    D=c*H/(u+c*l*l)
    B=1+R(2,3)*L*R('.652')**2
    assert D*t<1 and B-2+W/(1-D*t)<R('4.33')
    assert 4*G<3*lo*R('4.33')*t*t
    assert 4*R('4.33')/(3*lo)<R('1.39')
    print('Intermediate h,v,a,probability in 1e-6',*[up(x*10**6) for x in (h,v,a,prob)])
    x=L/3
    endpoint=(1-1/((1+x)**2*sqrt_up(1+x)*exp_up(x/2)))/3
    assert endpoint<R('.315') and (vlo(R('.042'))+R('.005'))/lo>R('.315')
    print('Endpoint upper in 1e-6',up(endpoint*10**6))

def bootstrap():
    y=L
    for i in range(14):
        if i<8:
            P=bound(z0,y)
        else:
            v=R(int(100*vlo(h)),100)
            a=A(h)
            assert v>=R('.75') and a<R('1.4')
            e,f=(R('.02684'),R('.046')) if v>=R('.90') else (R('.022'),R(0))
            d=gainend(e,f,v,a)
            if v>=R('1.20'):
                d=gainend(R('.02957'),R('.05835'),v,a)
                d=min(d,gainend(R('.03434'),R('.048'),R('1.70'),L*(R('.5437')+h)-R('1.70')))
            assert d>0
            P=bound(z0,y,c2(v),d)
        print('Coarse estimate in 1e-6',i,up(P*10**6),flush=True)
        G=gamma+max(0,P-1)*L*z0*z0/4
        y=Y(G)
        h=eps+sqrt_up(G/kappa)
        if i>=7:
            assert G<=R('.0048')
            y=base+L*sqrt_up(R('1.39')*G)
            h=eps+sqrt_up(4*G/(3*lo*(1-R('.2064')*L)))
    assert P<R('.98') and G==gamma
    t0=R('.0135')
    for old,V,H,new in [('.216','1.20','.103','.194'),('.194','1.28','.100','.1895')]:
        h=eps+sqrt_up(gamma/(3*lo*(1-R(old)*L)/4))
        v=vlo(h);a=A(h)
        assert v>=R(V) and a<R('.98')
        assert L*(R('.5437')+h+t0)-R('1.70')<=a
        b=L*(R('.151')+h)*R('.23')
        p0=pr(v,a,b)
        print("Hessian refinement h,v,p0,cap",*[up(x*10**6) for x in [h,v,p0,R('.216')-p0*(R('.216')-R(H))]])
        assert R('.216')-p0*(R('.216')-R(H))<R(new)
    h=R('.042')
    assert eps+sqrt_up(gamma/kappa1)<h
    assert vlo(h)>R('1.28') and vlo(0)<R('1.70')
    assert (vlo(h)+R('.005'))/lo>R('.31')
    assert L*(R('.151')+h)*R('.23')<R('.187')
    assert A(h)<R('.87')
    assert L*(R('.5437')+h+R('.011'))-R('1.70')<R('.85')
    assert R('.0328')-R('.005')*R('.85')>=R('.0285')
    assert R('.5436')*R('1.000001')<R('.5437')
    assert R('.547')+sqrt_up(facY*gamma)<R('.598')
    assert mlo/(1+R(2,3)*L*t0*mlo)>R('.53')
    assert R('1.28')*R('.53')>R('.62')
    assert base/L>R('.5424') and R('1.15')*R('.5424')>R('.62')
    v=R('.90')
    assert v*(1+v/3)/(1+v)<R('.62')
    assert R('1.5')-R(5,6)*(1+v/5)*(1+v)/(1+v/3)**2<R('.40')
    u=mu1
    c=3*lo/2
    l,H,s=map(R,('.2024','.224','.153'))
    assert mlo-R('.340')>=l and R('.547')-R('.324')<=H
    W=(u+c*s*s)/(u*(u+c*(l*l+s*s)))
    D=c*H/(u+c*l*l)
    B=1+R('.40')*L*R('.598')**2
    print('Displaced mean',up((B-2+W/(1-D*t0))*10**6))
    assert D*t0<1 and B-2+W/(1-D*t0)<R('2.59')
    assert 4*gamma<3*lo*R('2.59')*t0*t0
    assert R('2.59')*4/(3*lo)<R('.84')
    assert 5*(1+R('1.15')/5)<9*(1+R('1.15')/3)*base/L
    print("Bootstrap and displaced mean passed.")

def up7(x):
    return R(up(x*10**7),10**7)
def down7(x):
    return R(int(x*10**7),10**7)

def envelopes():
    # h_i t - d_i, t>=0. Discard lines dominated at every real t.
    from bisect import bisect_right
    hmax={}
    for i in range(200):
        t=R(i,200)
        r=sqrt_up(1-t*t)
        s=R(i+1,200)
        k3=R('.601' if s*s<=R(1,2) else '.735')
        h=up7(min(R('.91'),R('.19')*r**3+R('.3')*r*r*s+k3*r*s*s+R('.91')*s**3))
        k=1-t*t
        d=R(0)
        if k<R('.865'):
            d=down7(max(0,R('.187')*(1-R('.865')*k-R('.502')*sqrt_up(1-k*k))))
        d=max(d,max(R(a,10**5)-R(j,40)*k for j,a in enumerate((154,2309,4339,6243,7985,9470,10645,11505))))
        hmax[h]=min(hmax.get(h,1),d)
    lines=[]
    bounds=[]
    for h,d in sorted(hmax.items()):
        while lines:
            m,n=lines[-1]
            t=(d-n)/(h-m)
            if not bounds or t>bounds[-1]:
                bounds.append(t)
                break
            lines.pop()
            bounds.pop()
        lines.append((h,d))
    assert len(lines)==len(bounds)+1
    def cubic(t,a):
        h,d=lines[bisect_right(bounds,t/a)]
        return h*t-d*a
    return cubic

@lru_cache(None)
def localcoeff(v,a,h,extra=0):
    assert R('1.25')<=v<R('1.70') and 0<a<R('.87')
    e,f=R('.02855'),R('.05835')
    if v>=R('1.30'):e=R('.02960')
    if v>=R('1.40'):e=R('.03053')
    if v>=R('1.50'):e=R('.03130')
    if v>=R('1.60'):e=R('.03210')
    A0=L*(R('.5547')+h)-R('1.70')
    cov=R('.187')
    return up7(c2(v)),down7(min(gainend(e+extra-R('.00052'),f,v,a),gainend(R('.0328')+extra,R('.048'),R('1.70'),A0))),down7(pr(v,a,cov))

def local_table(n):
    data=[]
    for j in range(n):
        G=gamma*(j+1)/n
        y=up7(base+L*sqrt_up(R('.84')*G))
        h=up7(eps+sqrt_up(G/kappa1))
        a=up7(A(h))
        v=down7(vlo(h))
        c,delta,prob=localcoeff(v,a,h,R('.00154'))
        z=z0
        for step in range(3):
            P=up7(bound(z,y,c,delta))
            zz=sqrt_up(4*gamma*(1-R(j,n))/(lo*(1-P)))
            assert zz<z
            z=zz
        P=up7(bound(z,y,c,delta))
        coeff=up7(4/(lo*(1-P)))
        data.append((gamma*j/n,coeff,y,h,a,v))
    return data

def overlap():
    p,r,s,u=map(R,('.055','.028','.068','.025'))
    B,C=u*r/2,p*s/2
    K,J=u*u*r/6,p*p*s/6
    d=p-p*p/2
    P,Q=(1-p)*B-K,(1-p)*C+J
    D=d*(R(1,2)-d)
    A=(1-2*d)*P+2*d*Q
    L2=p**4/2+max(R(0),p*p/2-A)**2
    c=p*(C-B)-K-J-(1-p)*(B*r+C*s)/3+(K*r-J*s)/4-P**2-Q**2
    L0=sqrt_up(L2)
    limit=R('.29')
    low=R('.14')
    assert limit**3>8*gamma*(sqrt_up(3)+5*limit/2)
    assert 0<low<limit and r+s<=low and p+u<=1 and 2*limit*(p+u)<1
    assert D>0 and 2*D*low>L0 and D*low*low+c>L0*low
    assert 2*(p*sqrt_up(3)*limit+B)/(3*g0)<R('.011')
    yield low,gamma,0,0,0,0,sqrt_up(3)*low,low,0
    for i in range(140,290):
        x0,x1=R(i,1000),R(i+1,1000)
        score=D*x0*x0-L0*x0+c
        if score>gamma:break
        shift=up7(2*sqrt_up(R(2,3))*(p*x1+B)/g0)
        emax=up7(2*(p*sqrt_up(3)*x1+B)/(3*g0))
        assert sqrt_up(3)<R('1.733')
        for l,h in ((1,R('1.45')),(R('1.45'),R('1.60')),(R('1.60'),R('1.733'))):
            t0,t1=l*x0,h*x1
            emin=down7(2*(d*t0+P-Q)/(3*g1))
            assert 0<emin<emax<R('.011')
            radius=sqrt_up(R(2,3))*sqrt_up(x1*x1-t0*t0/3)
            top=up7(t0/3+radius) if t0>x1 else x1
            bot=max(0,down7(t0/3-radius))
            yield x1,up7(gamma-score),shift,emin,emax,t0,t1,top,bot

def entropy(i0,i1,theta=R('.25'),N=120):
    data=local_table(N)
    cubic=envelopes()
    worst=1
    worst_z=0
    worst_v=L
    worst_alpha=0
    worst_low=1
    worst_loss=0
    low_y=1
    cut=R('2.15')
    assert cut/L*R('1.25')>R('.62')
    assert cut/L*9*(1+R('1.20')/3)>5*(1+R('1.20')/5)
    u=2/L
    ph=(R('.435')+u)/R('1.393')
    K=(u/R('1.393'))**2
    @lru_cache(None)
    def binary(c0):
        qh=(R('.435')+c0*u)/R('1.393')
        assert 0<c0<1 and 0<qh<ph<1
        return ph*log_box(ph/qh)[0]+(1-ph)*log_box((1-ph)/(1-qh))[0]
    for x,gap,shift,emin,emax,t0,t1,top,bot in overlap():
        best=1
        for g,coef,y,h,a,v in data:
            if gap<g:break
            G=g+gamma/N
            y=up7(min(y,max(cut,L*((1+t1/3)/g0-emin+sqrt_up(G/R('1.80'))))))
            z=up7(sqrt_up(coef*(gap-g))+shift)
            worst_z=max(worst_z,z)
            m=down7(R('.5429')-h-sqrt_up(R(2,3))*z)
            b=up7(min((1+top)/g0,R('.5437')+h+emax+sqrt_up(R(2,3))*z))
            d=up7(min(b,R('.417')+(h+sqrt_up(R(2,3))*z)*sqrt_up(R(25,6))+emax))
            den=1+theta*lo*i0
            k=up7(theta*L*(b/den+d/(2*den*den)))
            assert theta*g1*x<=1
            extra=down7(theta*lo**2*(1-k)*max(0,i0**2-top*x*x/g0**3)/2)
            worst_alpha=max(worst_alpha,k)
            assert 0<k<=1 and m-k*top/g0>0
            A0=up7(1+theta**2*L-2*theta*lo*(m-k*top/g0))
            assert 0<d<=1
            G=g+gamma/N
            assert y<=cap
            mean=down7(y/L-sqrt_up(G/R('1.80'))+emin)
            m2=down7(3*mean-2/g0-min(sqrt_up(2+k*k)*x,t1-(1-k)*bot)/g0)
            A=up7(1+theta**2*L-2*theta*lo*max(m-k*top/g0,m2))
            assert 0<A<=A0+R('.0000002')
            I=up7(sqrt_up(8*gamma*(b+2*(R('.5')+2*max(0,d-R('.5'))**2))/lo))
            if I<i0:continue
            I=min(i1,I)
            tr=theta*L*I/(1+theta*L*I)
            op=theta*g1*d*top/(1+theta*g1*top)
            small=theta*bot*bot/(1+theta*g1*x)
            e=up7(min(theta*g1*sqrt_up(d)*x,tr)/3)
            S=up7(sqrt_up(R(2,3))*(min(op,tr)-small))
            assert S>=0
            t=max(0,e-emin)
            V=down7(v-L*t)
            worst_v=min(worst_v,V)
            c,delta,prob=localcoeff(V,a,h)
            assert 1-R('.4')*y*t>0
            Y=up7(y/(1-R('.4')*y*t))
            assert R('.035')+R('.145')*Y/lo<=R('.36')**2
            p=L*z/2
            q=L*S/2
            w=R('1.633')*(p+q)
            assert w<4
            third=cubic(Y*p/4,lo*prob)+Y*q*R('.311')/4
            fourth=Y*(R('1.84')*(p*p+2*p*q)+R('1.089')*q*q)/12
            tail=L*R('1.633')**5/12*(R('.36')*((p+q)**3-R('.75')*(p**3+3*p*p*q))+R('.46')*(p+q)**3*(w/4)/(1-w/4))
            f1=Y/lo*(R('.91')*(p+q)**3/6+R('1.84')*(p+q)**4/24)+R('.46')*w**5/(120*(1-w/6))
            f0=1-R('.406')*Y/lo*(p+q)**2-f1
            f=1-(R('.406')*Y)**2*q*q/(R('.5')*lo)-f1
            assert 0<f0<1 and 0<f<1
            low=up7((R('.5')+Y*(R('.91')*p+R('.311')*q)/4+fourth+tail)/f0)
            assert low<=R('.80')
            lowmargin=binary(R('.80'))-gamma-x*x*A0/4+extra
            worst_low=min(worst_low,lowmargin)
            c0=up7((c*Y-delta+third+fourth+tail)/f)
            H=binary(c0)
            slope=R('.379')
            assert c2(R('1.70'))>=slope
            loss=max(0,x*x*6*theta*lo/(4*L)-4*K*(1-c0)*slope)**2/(8*K*slope*slope)
            worst_loss=max(worst_loss,loss)
            assert cut<=y and c0>slope*(y-cut)
            low_y=min(low_y,H-gamma+extra-x*x*A0/4+4*K*(1-c0)*slope*(y-cut)+2*K*slope*slope*(y-cut)**2)
            margin=H-gamma+extra-x*x*A/4-loss
            if margin<worst:
                worst=margin
                win=(x,g,c0,H,A,loss,t0,t1)
            best=min(best,margin)
        if int(x*1000)%20==0:print('Overlap row',x,t0,int(best*10**9),flush=True)
    print("Worst radius, minimum v, maximum tilt coefficient, overlap, scalar deficit lower, rotation, entropy, R, curvature loss, trace bounds and margin in 1e-9",
          *[up(t*10**9) for t in (worst_z,worst_v,worst_alpha)+win],int(worst*10**9))
    print("Low branch margin and maximum loss in units 1e-9",int(worst_low*10**9),up(worst_loss*10**9))
    print('Low response margin',int(low_y*10**9))
    assert worst>R('.00001') and worst_low>R('.0001') and low_y>R('.0001')
    assert worst_z<R('.09') and worst_v>R('1.25') and worst_alpha<R('.97')

if __name__=='__main__':
    curvature()
    scalar_gap()
    response_cap()
    intermediate()
    bootstrap()
    remote()
    for l,h in ((0,'.044'),('.044','.051'),('.051',1)):
        print('Moment row',l,h,flush=True)
        entropy(R(l),R(h))
    static()
    spectral()
    nodes()
    print("All checks passed for 51/25 <= g <= 409/200.")
