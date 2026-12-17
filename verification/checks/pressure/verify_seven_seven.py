"""Rational and integer checks for P174.

Python 3.10+, NumPy, SciPy, g++ with C++17 and __int128.
Use the supporting verify_field_frame.py and the four oscillator/spectral
dependencies in the same directory.
"""
from fractions import Fraction as R
from math import factorial as fac, isqrt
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
import verify_scalar_susceptibility as su
from verify_audit_upper_76 import gain
import verify_field_frame as frame

g0,g1=R('1.9125'),R('1.925')
lo,L=g0*g0,g1*g1
alpha,gamma=R('1.074'),R('.00026')
base=alpha*g1
mu=1-R('.242')*L
kappa=3*lo*mu/4
eps=R('.0037')
mlo,midlo=R('.5542'),R('.406')
P0=[R(j,1000) for j in (429,235,171,85,50,26,10,4)]


def sqrt_up(x):
    assert x>=0
    return R(1+isqrt((x*10**24)//1),10**12)


def exp_up(t):
    assert 0<t<=2
    return sum(t**i/fac(i) for i in range(16))+t**16/(fac(16)*(1-t/17))


def up(x):
    return -((-x)//1)


def nodes():
    table_d=(10949, 6284, 3160, 1594, 1202)
    table_p=(640, 440, 318, 262, 249)
    table_k=(7991, 3565, 893, 56)
    r=1/L
    assert (1-R('.242')-32*r)**2<68*(16*r*r-R('.242'))
    left=(28662703153688,10130612037868,94703138167101,244524449555935)
    right=(29382382605593,10573481704695,95505728502166,246909937913034)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'fock'
        su.compile_checker(exe)
        for projected in (True,False):
            grid=(3825,3837,3845,3849,3850) if projected else tuple(range(3825,3851,5))
            data=[]
            for i,j in enumerate(grid):
                g=R(j,2000)
                pars=[((3800-j)*a+(j-3750)*b)//50 for a,b in zip(left,right)]
                mass=g*(alpha if projected else R('1.070')+R('.32')*(g-g0))
                q,eq=su.input_polynomial(mass,pars[:2],pars[2:])
                t,et=su.mark(exe,mass,pars[:2],pars[2:])
                assert eq<R(1,10**38) and et<R(75,10**8)
                diff=[x-g*g*y for x,y in zip(q,t)]
                err=eq+g*g*et
                if projected:
                    d=int(10**6*(su.mean(diff)-err))
                    p=up(10**6*(su.norm(diff,True)+err))
                    print('Projection',j,d,p,d-4*p,flush=True)
                    assert d>=table_d[i] and p<=table_p[i]
                    margin=table_d[i]-4*table_p[i]
                    assert margin>0
                else:
                    print('Full',j,up(10**6*(su.norm(diff)+err)),flush=True)
                    assert su.norm(diff)+err<R('.001234')
                    parts=[abs(x) for x in q[:7]]+[sum(map(abs,q[7:]))]
                    assert all((v+eq)*R('1.000001')<w*g*g for v,w in zip(parts,P0))
                    assert (q[0]-eq)/(g*g)>R('.4257')
                    assert (q[1]-eq)/(g*g)>R('.23')
                    assert R('.5579')<mass/(g*g)<R('.5595')
                    assert (mass-q[0]+eq)/(g*g)<R('.1324')
                    margin=0
                data.append((g,q,eq,margin))
            for i,((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
                dr=su.norm([x-y for x,y in zip(q,r)])+eq+er
                K=R('6.75')*h*h*dr*dr+(h-g)**2+(h*h-g*g)*dr
                print('Upper 5K' if projected else 'Upper 4K',grid[i],up((5 if projected else 4)*K*10**6),flush=True)
                if projected:
                    assert 5*K*10**6<table_k[i]<u+v
                else:
                    assert 4*K<R('.00225')
    assert R('.001234')+R('.00225')/16<eps*lo*mu
    assert 1+R('.0025')**2/(4*lo)<R('1.000001')
    assert R('.5595')*R('1.000001')<R('.560')
    assert R('.1324')*R('1.000001')<R('.133')
    assert R('.5579')-eps>=mlo
    h=R('.0341')
    assert eps+sqrt_up(gamma/kappa)<h
    assert midlo+R('.0192')*(1-midlo)+eps*sqrt_up(R(25,6))<R('.4257')
    assert R('.342')+R('.0192')*R('.658')+h*sqrt_up(R(25,6))<R('.4257')
    assert lo*R('.342')>R('1.25')



def curvature():
    from verify_audit_upper_76 import exp_poly
    assert 1+R('.11')-R(5,3)*R('.11')*R('1.11')>1/R('1.11')
    assert R('.11')*R('1.11')<R('.123')
    assert R('.797')**2<R(7,11)
    value=0
    for i in range(200):
        r=R(i+1,100)
        theta=R('.123')*r*r/3
        phi=4+2*(1-2*theta)**3-theta*((6-8*theta)**2+24)/3
        assert theta<=R('.164') and phi>0
        term=R(i,100)**2*exp_poly(-r*r/2,13)
        value+=R('.835')*R('.797')*term*phi/(300*(R('1.11')+R('.11')*r*r/3)**3)
    print("Curvature lower bound in 1e-6",int(value*10**6))
    assert value>R('.50')


def scalar_gap():
    x=R('.0866')
    k=R('.55')
    v=R('1.48')
    assert lo*midlo>v and (1+v/5)/(1+v/3)<3*mlo*R('.53')
    v=R('1.32')
    assert lo*midlo-x/mlo>v and v*mlo/(1+x)>R(2,3)
    low=1-(1+v/5)/(1+v/3)*(1+x)/(3*mlo)
    assert low>R('.425')
    a=x/(1+x)
    r=5*(1+2*x+R('.53')*x*x)/(1+x)
    W=1/(1/a-k*r/2)
    assert 0<W<R('1.06')*x and k*R('1.06')**2*x<1/(1+x) and 15*k*k*W*W<1
    B0=a+k*W*W*(r-5)/2
    V0=5*k*k*B0**4/(2*(1-15*k*k*W*W))
    U=k*(B0*B0+V0)/(1+2*k*(a-k*W*W))
    B=a+U*(r-5)/2
    V=5*k*k*B**4/(2*(1-15*k*k*W*W))
    assert B*alpha<x
    J=(B*B+V)/x-x/alpha**2
    Jp=(B*B+3*V)/x**2-1/alpha**2
    assert J<-R('.000073') and Jp<R('.00790')
    assert R('.00790')**2<2*R('.50')*R('.000073')
    assert R('.00790')<R('.50')*(R('.11')-x)
    assert R('.742')**2>k
    # For the integrated derivative, work with quantities scaled by x.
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
        lower=R('.425')/(1+h)**3/(1+R('.742')*7*h*w/2)**2/(1+k*7*h/(2*(1+h)))
        assert coeff>0 and lower>0
        value+=(h**3-l**3)*(b**3-5*l*coeff*lower)/2
    assert value*10**9<258768
    print('Scalar gap upper bound in units of 1e-9',up(value*10**9))
    assert value<R('.0002594')
    assert R('.0002594')+R('.0000005')<gamma


def response_cap():
    u,theta,c,t=map(R,('.103','.249','5.48','.115'))
    assert mu>u and c<R('1.5')*lo
    assert R('.811')*R('3.14159')**2>8
    assert theta*(1+R('.811')*L)<1
    assert 3*lo*theta/4>R('.63')
    a,A,s=map(R,('.229','.237','.171'))
    assert alpha/g0<R('.325')+A and mlo>R('.325')+a
    norm2=sum(x*y/(2*i+2*j+1) for i,x in enumerate(P0) for j,y in enumerate(P0))
    assert sqrt_up(norm2-R('.5579')**2)+eps<s
    det=lambda b:theta*b+2*t*theta*theta*b*b-t*t
    C=lambda b:(theta+(1-theta)**2*b-2*t*(1-b))/det(b)
    b0,b1=u+c*a*a,u+c*(A*A+s*s)
    assert 0<det(u)<det(b0)<det(b1)
    assert theta-t-theta*(1-theta)*b1>0 and theta-(1+theta)*t>0
    energy=C(u)+c*a*a*(C(b1)-C(u))/(b1-u)
    shift=c*A*(theta-(1-theta)*t-2*t*t+2*theta*theta*t*b1)/det(b0)
    assert energy<R('5.265') and shift<R('2.176')
    target=sqrt_up(4*R('5.265')/(3*lo))+R('2.176')*2*sqrt_up(R('.0035'))/(3*lo)
    assert target**2<R('1.99')
    print("Local response squared coefficient upper in 1e-6",up(target**2*10**6))


def spectral():
    D=sp.D
    sp.constants()
    sp.scalar_inequalities()
    assert R('.596')>R('.112')*L
    for n in range(1,10):
        h=10 if n==1 else 7*n
        assert R(sp.tL,D)*n*n+3*h*h>8*h*L
    old=sp.Zstar,sp.Qstar,sp.Bstar
    sp.Zstar,sp.Qstar,sp.Bstar=54*D//100,238*D//100,22*D//100
    boxes=[((153*D//80,0,0,0),(77*D//40,D,D,D),0)]
    counts=[0]*5
    depth=0
    try:
        while boxes:
            l,h,j=boxes.pop()
            a=(l[0],)+tuple(max(l[1:i+1]) for i in (1,2,3))
            b=(h[0],)+tuple(min(h[i:]) for i in (1,2,3))
            if any(u>v for u,v in zip(a,b)):
                continue
            code=sp.cell(a,b)
            if code==0 and (sum(a[1:])<144*D//100 or sum(b[1:])>198*D//100):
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
    assert counts==[134,154,0,168,0] and depth==21



def static():
    for i in range(250,311):
        v=R(i,200)
        assert R('.406')-R('.18')*2*v/(15*(1+v/3))<R('.385')
        assert gain(v)-R('.18')*2*v/(15*(1+v))>R('.029')
    for i in range(95,156):
        v=R(i,100)
        assert R('.406')-R('.18')*2*v/(15*(1+v/3))<R('.389')
        assert gain(v)-R('.18')*2*v/(15*(1+v))>R('.025')
    assert lo*(R('1.30')*R('.48')-R('.364'))>R('.95')
    assert L*(R('.364')-R('.30')*R('.48'))+R('.01')<R('.90')
    assert L*R('.66')-R('1.55')<R('.90')
    assert lo*R('.025')/exp_up(R('1.80'))>R('.015')
    print("Static gain checks passed.")


def local():
    def Y(G):
        assert 0<=G<R('.0035')
        return base+L*sqrt_up(R('1.99')*G)
    def bound(z,y,delta,derivative=False):
        p=L*z/2
        w=R('1.633')*p
        second=(R('.406') if not delta else R('.385'))*y-delta
        third=R('.91')*y*p/6
        fourth=R('1.84')*y*p*p/24
        tail=R('.46')*L*w**5/(120*p*p)
        if derivative:
            return (second+3*third/2+2*fourth+5*tail/(2*(1-w/5)))/(1-w*w/(2*(1-w/3)))
        return second+third+fourth+tail/(1-w/6)
    z0=R('.07')
    assert bound(z0,L,0)<R('1.59')
    assert Y(gamma+R('.59')*L*z0*z0/4)<R('2.36')
    assert bound(z0,R('2.36'),0)<R('1.01')
    assert Y(gamma+R('.01')*L*z0*z0/4)<R('2.20')
    assert bound(z0,R('2.20'),0)<R('.95')
    assert L*R('.560')-R('1.55')<L*(R('.133')+R('.03')*R('.428'))+R('.005')
    worst_z=worst_c=0
    for j in range(100):
        y=Y(gamma*(j+1)/100)
        h=eps+sqrt_up(gamma*(j+1)/(100*kappa))
        a=L*(R('.133')+h*sqrt_up(R(7,3))+R('.03')*R('.428'))+R('.005')
        delta=lo*R('.029')/exp_up(2*a)
        z=z0
        for step in range(3):
            v=sqrt_up(4*gamma*(1-R(j,100))/(lo*(1-bound(z,y,delta))))
            assert v<z
            z=v
        worst_z=max(z,worst_z)
        worst_c=max(bound(z,y,delta,True),worst_c)
    print("Local radius and rotation upper in 1e-6",up(worst_z*10**6),up(worst_c*10**6))
    assert worst_z<R('.037') and worst_c<R('.821')


def remote():
    cap=R('2.38')
    assert R('.035')+R('.145')*cap/L<R('.36')**2
    start=R('2.20')
    slope=R('.79')
    for y in (start,cap):
        m=y/L-slope*(y-start)
        assert 0<m<1
        assert R('.596')*y*m-R('.056')*L*(1+y*m*m)>1-y/L
    assert R('.596')>R('.112')*L
    assert R('1.633')**2>R(8,3)
    margin=1
    for i in range(70,540):
        a,b=R(i,1000),R(i+1,1000)
        s=min(R(1),R('.22')/a)
        r=sqrt_up(1-s*s)
        h3,h4=R('.91'),R('1.84')
        if s*s<=R(4,5):
            h3=min(h3,R('.19')*r**3+R('.3')*r*r*s+R('.735')*r*s*s+h3*s**3)
        if s*s<=R(1,2):
            h4=min(h4,R('.294')*r**4+R('.524')*r**3*s+R('1.266')*r*r*s*s+4*h4*r*s**3+h4*s**4)
        lower,upper=lo*a*a/4,L*b*b/4
        p=L*b/2
        w=R('1.633')*p
        assert 0<w<2 and 0<lower<upper<R(5,2)
        tail=R('.36')*w**6/fac(6)
        tail+=R('.46')*sum((k-5)*w**k/fac(k) for k in range(7,11))
        tail+=R('.46')*6*w**11/(fac(11)*(1-w/10))
        H=3+lower/2-upper**2/6-upper**3/3
        A=(1-gamma)*H-5*gamma/lower+3*R('.015')-tail*L/(p*p)
        B=3*R('.389')+h3*p/3+h4*p*p/24
        E=(H+5/upper)*R('.63')*slope*slope
        assert B>0 and E>0
        y=min(cap,start+B/(2*E))
        margin=min(margin,A-B*y+E*max(0,y-start)**2)
    print('Remote margin lower in 1e-6',int(10**6*margin))
    assert margin>R('.05')


def entropy():
    X=R('.0862')
    assert lo*X**3>8*gamma*(sqrt_up(3)/g0+R('2.5')*X)
    H=gamma+L*X*X/4
    B,A,t=R('1.026'),R('.856'),R('.144')
    u=2/L
    r=R('.821')*u
    def f(y):
        z=t*(y-r)
        a=abs(z)
        assert a<1
        return sum((-1)**(k+1)*z**k/k for k in range(1,13))-a**13/(13*(1-a))
    lower=((A+u)*f(B)+(A-u)*f(-B))/(2*B)+(1-A/B)*f(0)
    print("Upper and lower entropy in 1e-9",up(H*10**9),int(lower*10**9))
    assert H<R('.00717') and lower>R('.00723')
    d=R(1,3)
    for h in (R('.31'),R('.306'),R('.30495')):
        assert (1-3*h)**2*(1+L*d)**5*exp_up(L*d)<1
        d=h
    assert d<R('.305')<R('.342')


if __name__=='__main__':
    curvature()
    scalar_gap()
    response_cap()
    spectral()
    remote()
    local()
    entropy()
    static()
    frame.pointwise()
    frame.forward(True)
    nodes()
    print("All checks passed for 1.9125 <= g <= 1.925.")
