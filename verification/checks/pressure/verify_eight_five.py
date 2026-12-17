"""Integer and rational checks for P055.

Python 3.10+, NumPy, SciPy, g++ with C++17 and __int128.
Put the five helpers listed below in the same directory as this script. Verify the earlier lemmas
and run verify_two_loops.py and verify_skew.py separately.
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

g0,g1=R(2),R(161,80)
lo,L=g0*g0,g1*g1
alpha,gamma=R('1.1009'),R('.000735')
base=alpha*g1
mu=1-R('.216')*L
kappa=3*lo*mu/4
eps=R('.00097')
mlo,midlo=R('.545'),R('.409')
facY=R('1.72')
cap,start,slope=map(R,('2.485','2.345','.79'))

def sqrt_up(x):
    assert x>=0
    return R(1+isqrt((x*10**24)//1),10**12)

def up(x):
    return -((-x)//1)

def nodes():
    r=1/L
    assert (1-R('.216')-32*r)**2<68*(16*r*r-R('.216'))
    start=(27948229895833,9700026983852,93897954681444,242134531970078)
    left=(28662703153688,10130612037868,94703138167101,244524449555935)
    right=(29382382605593,10573481704695,95505728502166,246909937913034)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'fock'
        su.compile_checker(exe)
        for projected in (True,False):
            grid=(4000,4010,4018,4022,4024,4025) if projected else tuple(range(4000,4026,5))
            data=[]
            for j in grid:
                g=R(j,2000)
                pars=[((3800-j)*(3750-j)*a+2*(j-3700)*(3800-j)*b+(j-3750)*(j-3700)*c)//5000
                      for a,b,c in zip(start,left,right)]
                mass=g*(alpha if projected else R('1.09665')+R('.303')*(g-g0))
                q,eq=su.input_polynomial(mass,pars[:2],pars[2:])
                t,et=su.mark(exe,mass,pars[:2],pars[2:])
                assert eq<R(1,10**38) and et<R(120,10**8)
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
                    assert su.norm(diff)+err<R('.00032')
                    assert (sum(a*R(24,100)**(2*i)/(2*i+1) for i,a in enumerate(q))+eq)/(g*g)<R('.4208')
                    assert (q[0]-eq)/(g*g)>R('.4148')
                    assert (q[1]-eq)/(g*g)>R('.224')
                    assert (q[2]-eq)/(g*g)>R('.17')
                    assert R('.5468')<mass/(g*g)<R('.5484')
                    assert (mass-q[0]+eq)/(g*g)<R('.1321')
                    assert (su.norm(q,True)+eq)/(g*g)<R('.1504')
                    margin=0
                data.append((g,q,eq,margin))
            for i,((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
                dr=su.norm([x-y for x,y in zip(q,r)])+eq+er
                K=R('6.75')*h*h*dr*dr+(h-g)**2+(h*h-g*g)*dr
                print('Upper 5K/4K',grid[i],up((5 if projected else 4)*K*10**6),flush=True)
                if projected:
                    assert 5*K*10**6<u+v
                else:
                    assert 4*K<R('.0026')
    assert R('.00032')+R('.0026')/16<eps*lo*mu
    assert 1+R('.0025')**2/(4*lo)<R('1.000001')
    assert R('.5484')*R('1.000001')+eps<R('.5495')
    assert R('.1321')*R('1.000001')<R('.133')
    assert R('.1504')*R('1.000001')<R('.1505')
    assert R('.5468')-eps>mlo
    assert midlo+R('.1')**2/3*(1-midlo)+eps*sqrt_up(10)<R('.4148')
    assert R('.4208')*R('1.000001')<R('.421')

def curvature():
    x=R('.156')
    k=R('.55')
    v=R('1.31')
    assert lo*midlo-x/mlo>v and v*mlo>R(2,3)
    assert 5*(1+v/5)<9*(1+v/3)*mlo
    W=x/(1+x-5*k*x*(1+x)/2)
    assert 0<W<R('.172')
    assert R('.797')**2<R(7,11)
    value=0
    for i in range(200):
        r=R(i+1,100)
        theta=k*R('.172')*r*r/2
        phi=4+2*(1-2*theta)**3-k*theta*((6-8*theta)**2+24)/2
        assert theta<=R('.190') and phi>0
        term=R(i,100)**2*exp_poly(-r*r/2,13)
        value+=(1-3*x/2)*R('.797')*term*phi/(300*(1+k*x*r*r/2)**3)
    print("Curvature lower bound in 1e-6",int(value*10**6))
    assert value>R('.55')

def scalar_gap():
    x=R('.1271')
    k=R('.538')
    v=R('1.55')
    assert lo*midlo>v and (1+v/5)/(1+v/3)<3*mlo*R('.53')
    v=R('1.395')
    t=R('1.19')
    assert lo*midlo-x/mlo>v and v*mlo>t*(1+t/3)/(1+t)
    assert 1-(1+t/5)*(1+t)/(3*(1+t/3)**2)<k
    assert 1-(1+v/5)/(1+v/3)/(3*mlo)>R('.466')
    a=x/(1+x)
    r=5*(1+2*x+R('.53')*x*x)/(1+x)
    W=1/(1/a-k*r/2)
    assert 0<W<R('1.07')*x and k*R('1.07')**2*x<1/(1+x) and 15*k*k*W*W<1
    B0=a+k*W*W*(r-5)/2
    V0=5*k*k*B0**4/(2*(1-15*k*k*W*W))
    U=k*(B0*B0+V0)/(1+2*k*(a-k*W*W))
    B=a+U*(r-5)/2
    V=5*k*k*B**4/(2*(1-15*k*k*W*W))
    assert B*alpha<x
    J=(B*B+V)/x-x/alpha**2
    Jp=(B*B+3*V)/x**2-1/alpha**2
    print("Upper J,J' in units of 1e-9",up(J*10**9),up(Jp*10**9))
    assert J<-R('.000213') and Jp<R('.01521')
    assert R('.01521')**2<2*R('.55')*R('.000213')
    assert R('.01521')<R('.55')*(R('.156')-x)
    assert R('.684')**2>R('.466')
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
        lower=R('.466')/(1+R('.684')*7*h/2)**2/(1+k*7*h/2)
        assert coeff>0 and lower>0
        value+=(h**3-l**3)*(b**3-5*l*coeff*lower)/2
    print('Scalar gap upper bound in units of 1e-9',up(value*10**9))
    assert value*10**9<734000
    assert R('.000734')+R('.0000005')<gamma

def response_cap():
    u=1-R('.218')*L
    c=R('1.425')*lo
    theta=1/(1+R('.811')*L)
    t=R('.134')
    assert R('.216')+R('1.5')*19*R('.008')**2<R('.218')
    assert R('.811')*R('3.14159')**2>8
    assert 3*lo*theta/4>R('.63')
    a,A,s=map(R,('.213','.218','.152'))
    assert R('.5495')<=R('.332')+A and mlo>=R('.332')+a
    assert R('.1505')+eps<s
    det=lambda b:theta*b+2*t*theta*theta*b*b-t*t
    C=lambda b:(theta+(1-theta)**2*b-2*t*(1-b))/det(b)
    b0,b1=u+c*a*a,u+c*(A*A+s*s)
    assert 0<det(u)<det(b0)<det(b1)
    assert theta-t-theta*(1-theta)*b1>0 and theta-(1+theta)*t>0
    energy=C(u)+c*a*a*(C(b1)-C(u))/(b1-u)
    shift=c*A*(theta-(1-theta)*t-2*t*t+2*theta*theta*t*b1)/det(b0)
    print("Energy and shift coefficients in 1e-6",up(energy*10**6),up(shift*10**6))
    target=sqrt_up(4*energy/(3*lo))+shift*2*sqrt_up(R('.012'))/(3*lo)
    print("Local response squared coefficient upper in 1e-6",up(target**2*10**6))
    assert target**2<facY

def spectral():
    D=sp.D
    sp.constants()
    sp.scalar_inequalities()
    assert R('.596')>R('.112')*L and slope>1/L
    for n in range(1,10):
        h=10 if n==1 else 7*n
        assert R(sp.tL,D)*n*n+3*h*h>8*h*L
    old=sp.Zstar,sp.Qstar,sp.Bstar
    sp.Zstar,sp.Bstar=555*D//1000,209*D//1000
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
            code=sp.cell(a,b)
            if code==0 and (sum(a[1:])<144*D//100 or sum(b[1:])>195*D//100):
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
    assert counts==[3877,1408,0,3639,0] and depth==34


def c2(v):
    return R('.406')-R('.024')*v/(1+v/3)

def pr(v,A,cov):
    return 1/(1+(1-v/(2*(1+v))+cov/(2*A))*(exp_up(2*A)-1))

def gainend(e,f,v,A,cov):
    return lo*min(e/(1+cov),pr(v,A,cov)*(e+f*A))

def static():
    for i in range(200,341):
        v=R(i,200)
        a=gain(v)
        e=a-R('.024')*v/(1+v)
        assert e>R('.026')
        if i>=240:
            assert e>R('.02855')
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
            d1=gainend(e,R('.046'),v0,A,B)
        else:
            d1=gainend(e-R('.005')**2,R('.053'),v0,A,B)
        d2=gainend(R('.0328'),R('.048'),R('1.70'),C,B)
        print('Static row gains in units 1e-6',idx,int(d1*10**6),int(d2*10**6))
        assert d1>d and d2>d
    print("Static estimates passed.")

rows=[tuple(map(R,row)) for row in [
    ('.48','.52','1.04','.0267','.3875','.0475'),
    ('.52','.5325','1.245','.0290','.3849','.0590'),
    ('.5325','.60','1.31','.0297','.3842','.0611'),
    ('.60','.65','1.66','.0325','.3804','.0565')]]

def remote():
    assert R('.035')+R('.145')*cap/L<R('.355')**2
    assert R('1.633')**2>R(8,3)
    assert R(5,9)<cap/lo<R('.629')
    assert 3*lo>4*R('1.4')*(1+R(2,3)*L*R('.629')**2)
    margins=[1]*4
    for i in range(110,555):
        a,b=R(i,1000),R(i+1,1000)
        s=min(R(1),R('.209')/a)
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
        tail=R('.355')*w**6/fac(6)
        tail+=R('.46')*sum((k-5)*w**k/fac(k) for k in range(7,11))
        tail+=R('.46')*6*w**11/(fac(11)*(1-w/10))
        H=3+lower/2-upper**2/6-upper**3/3
        for j,(_,mh,_,_,c,d) in enumerate(rows):
            s0,t0=(L*mh,1/L) if j<2 else (start,slope)
            A=(1-gamma)*H-5*gamma/lower+3*d-tail*L/(p*p)
            B=3*c+h3*p/3+h4*p*p/24
            E=(H+5/upper)*R('1.4')*t0*t0
            assert B>0 and E>0
            y=min(cap,s0+B/(2*E))
            margins[j]=min(margins[j],A-B*y+E*max(0,y-s0)**2)
    print('Remote margin lower in 1e-6',[int(10**6*t) for t in margins])
    assert min(margins)>R('.00054') and [int(10**6*x) for x in margins]==[8879,4218,544,13933]

z0=R('.11')
def Y(G):
    assert 0<=G<R('.012')
    return base+L*sqrt_up(facY*G)
def bound(z,y,c=R('.406'),d=0):
    p=L*z/2
    w=R('1.633')*p
    return c*y-d+R('.91')*y*p/6+R('1.84')*y*p*p/24+R('.46')*L*w**5/(120*p*p*(1-w/6))
def A(h):
    r=R('.4')
    return max(L*(R('.133')-R('.224')*r**2/3-R('.17')*r**4/5+h*sqrt_up(R('1.5')))/(1-r*r)+R('.005'),L*(R('.558')+h)-R('1.70'))
def vlo(h):
    return lo*(R('.4148')-R('.0192')*R('.776')-h*sqrt_up(R(25,6)))/R('.9808')-R('.005')
def bootstrap():
    y=L
    for i in range(8):
        P=bound(z0,y)
        print('Coarse estimate in 1e-6',up(P*10**6),flush=True)
        assert P>1
        G=gamma+(P-1)*L*z0*z0/4
        y=Y(G)
    h=R('.070')
    assert eps+sqrt_up(G/kappa)<h and y<R('2.439')
    assert vlo(h)>R('1.04') and A(h)<R('.999')
    assert L*(R('.151')+h)*R('.23')<R('.21')
    assert gainend(*map(R,('.026','.046','1.04','.999','.21')))>R('.0448')
    assert bound(z0,y,c2(R('1.04')),R('.0448'))<R('.995')
    h=R('.0453')
    assert eps+sqrt_up(gamma/kappa)<h
    assert vlo(h)>R('1.248') and vlo(0)<R('1.70')
    assert (vlo(h)+R('.005'))/lo>R('.31')
    assert L*(R('.151')+h)*R('.23')<R('.19')
    assert A(h)<R('.86')
    assert R('.0328')-R('.005')*R('.86')>=R('.0285')
    assert R('.5484')*R('1.000001')<R('.549')
    assert R('.5495')+sqrt_up(facY*gamma)<R('.588')
    t0=R('.0085')
    assert mlo/(1+R(2,3)*L*t0*mlo)>R('.53')
    assert R('1.248')*R('.53')>R('.62')
    assert base/L>R('.545') and R('1.14')*R('.545')>R('.62')
    v=R('.90')
    assert v*(1+v/3)/(1+v)<R('.62')
    assert R('1.5')-R(5,6)*(1+v/5)*(1+v)/(1+v/3)**2<R('.40')
    u=mu
    c=3*lo/2
    l,H,s=map(R,('.205','.226','.152'))
    assert mlo-R('.340')>=l and R('.5495')-R('.324')<=H
    W=(u+c*s*s)/(u*(u+c*(l*l+s*s)))
    D=c*H/(u+c*l*l)
    B=1+R('.40')*L*R('.588')**2
    assert D*t0<1 and B-2+W/(1-D*t0)<R('3.78')
    assert 4*gamma<3*lo*R('3.78')*t0*t0
    assert 5*(1+R('1.14')/5)<9*(1+R('1.14')/3)*base/L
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

def localcoeff(v,a):
    assert R('1.20')<=v<R('1.70') and 0<a<R('.86')
    e,f=R('.0285'),R('.053')
    cov=R('.19')
    return up7(c2(v)),down7(gainend(e,f,v,a,cov)),down7(pr(v,a,cov))

def local_table(n):
    data=[]
    for j in range(n):
        G=gamma*(j+1)/n
        y=up7(base+L*sqrt_up(R('1.26')*G))
        h=up7(eps+sqrt_up(G/kappa))
        a=up7(A(h))
        v=down7(vlo(h))
        c,delta,prob=localcoeff(v,a)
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
    limit=R('.25')
    low=R('.14')
    assert limit**3>8*gamma*(sqrt_up(3)+5*limit/2)
    assert 0<low<limit and r+s<=low and p+u<=1 and 2*limit*(p+u)<1
    assert D>0 and 2*D*low>L0 and D*low*low+c>L0*low
    assert 2*(p*sqrt_up(3)*limit+B)/(3*g0)<R('.009')
    yield low,gamma,0,0,0
    for i in range(140,250):
        x0,x1=R(i,1000),R(i+1,1000)
        score=D*x0*x0-L0*x0+c
        if score>gamma:break
        shift=up7(2*sqrt_up(R(2,3))*(p*x1+B)/g0)
        emin=down7(2*(d*x0+P-Q)/(3*g1))
        emax=up7(2*(p*sqrt_up(3)*x1+B)/(3*g0))
        assert 0<emin<emax<R('.009')
        yield x1,up7(gamma-score),shift,emin,emax

def entropy():
    N=120
    data=local_table(N)
    cubic=envelopes()
    theta=R('.16')
    worst=1
    worst_z=0
    worst_v=L
    worst_alpha=0
    for x,gap,shift,emin,emax in overlap():
        best=1
        for g,coef,y,h,a,v in data:
            if gap<g:break
            z=up7(sqrt_up(coef*(gap-g))+shift)
            worst_z=max(worst_z,z)
            m=down7(R('.5468')-h-sqrt_up(R(2,3))*z)
            b=up7(min((1+x)/g0,R('.549')+h+emax+sqrt_up(R(2,3))*z))
            d=up7(min(b,R('.421')+(h+sqrt_up(R(2,3))*z)*sqrt_up(R(25,6))+emax))
            k=up7(theta*L*(b+d/2))
            worst_alpha=max(worst_alpha,k)
            assert 0<k<=1 and m-k*x/g0>0
            A=up7(1+theta**2*L-2*theta*lo*(m-k*x/g0))
            assert A>0
            e=up7(theta*g1*sqrt_up(d)*x/3)
            S=up7(sqrt_up(R(2,3))*theta*g1*d*x)
            t=max(0,e-emin)
            V=down7(v-L*t)
            worst_v=min(worst_v,V)
            c,delta,prob=localcoeff(V,a)
            assert 1-R('.4')*y*t>0
            Y=up7(y/(1-R('.4')*y*t))
            p=L*z/2
            q=L*S/2
            w=R('1.633')*(p+q)
            assert w<4
            third=cubic(Y*p/4,lo*prob)+Y*q*R('.311')/4
            fourth=Y*(R('1.84')*(p*p+2*p*q)+R('1.089')*q*q)/12
            tail=R('.46')*L*R('1.633')**2*w**3/(12*(1-w/4))
            f=1-Y/lo*(R('.406')*(p+q)**2+R('.91')*(p+q)**3/6+R('1.84')*(p+q)**4/24)-R('.46')*w**5/(120*(1-w/6))
            assert f>0
            c0=up7((c*Y-delta+third+fourth+tail)/f)
            u=2/L
            ph=(R('.435')+u)/R('1.393')
            qh=(R('.435')+c0*u)/R('1.393')
            assert 0<c0<1 and 0<qh<ph<1
            H=ph*log_box(ph/qh)[0]+(1-ph)*log_box((1-ph)/(1-qh))[0]
            margin=H-gamma-x*x*A/4
            if margin<worst:
                worst=margin
                win=(x,g,c0,H,A)
            best=min(best,margin)
        if int(x*1000)%10==0:print('Overlap row',x,int(best*10**9),flush=True)
    print("Worst radius, minimum v, maximum tilt coefficient, overlap, scalar deficit lower, rotation, entropy, R and margin in 1e-9",
          *[up(t*10**9) for t in (worst_z,worst_v,worst_alpha)+win],int(worst*10**9))
    assert worst_z<R('.064') and worst>R('.000064')
    assert worst_v>R('1.205') and worst_alpha<R('.562')
    assert win[0]==R('.195') and win[2]==R('.8515919')

if __name__=='__main__':
    curvature()
    scalar_gap()
    response_cap()
    bootstrap()
    remote()
    entropy()
    static()
    spectral()
    nodes()
    print("All checks passed for 2 <= g <= 161/80.")
