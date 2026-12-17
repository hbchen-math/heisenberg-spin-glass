"""Integer and rational checks for P172.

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

g0,g1=R(31,16),R(79,40)
lo,L=g0*g0,g1*g1
alpha,gamma=R('1.0893'),R('.000475')
base=alpha*g1
mu=1-R('.216')*L
kappa=3*lo*mu/4
eps=R('.00058')
mlo,midlo=R('.550'),R('.415')
facY=R('1.57')
cap,start,slope=map(R,('2.40','2.27','.79'))

def sqrt_up(x):
    assert x>=0
    return R(1+isqrt((x*10**24)//1),10**12)

def up(x):
    return -((-x)//1)

def nodes():
    r=1/L
    assert (1-R('.216')-18*r)**2<40*(9*r*r-R('.216'))
    start=(27948229895833,9700026983852,93897954681444,242134531970078)
    left=(28662703153688,10130612037868,94703138167101,244524449555935)
    right=(29382382605593,10573481704695,95505728502166,246909937913034)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'fock'
        su.compile_checker(exe)
        for projected in (True,False):
            grid=(3875,3895,3912,3927,3940,3946,3949,3950) if projected else tuple(range(3875,3951,5))
            data=[]
            for j in grid:
                g=R(j,2000)
                pars=[((3800-j)*(3750-j)*a+2*(j-3700)*(3800-j)*b+(j-3750)*(j-3700)*c)//5000
                      for a,b,c in zip(start,left,right)]
                mass=g*(alpha if projected else R('1.07355')+R('.31')*(g-R('1.925')))
                q,eq=su.input_polynomial(mass,pars[:2],pars[2:])
                t,et=su.mark(exe,mass,pars[:2],pars[2:])
                assert eq<R(1,10**38) and et<R(91,10**8)
                diff=[x-g*g*y for x,y in zip(q,t)]
                err=eq+g*g*et
                if projected:
                    d=int(10**6*(su.mean(diff)-err))
                    p=up(10**6*(su.norm(diff,True)+err))
                    print('Projection',j,d,p,d-3*p,flush=True)
                    margin=d-3*p
                    assert margin>0
                else:
                    print('Full',j,up(10**6*(su.norm(diff)+err)),flush=True)
                    assert su.norm(diff)+err<R('.00018')
                    assert (q[0]-eq)/(g*g)>R('.4192')
                    assert (q[1]-eq)/(g*g)>R('.227')
                    assert (q[2]-eq)/(g*g)>R('.17')
                    assert R('.5514')<mass/(g*g)<R('.5561')
                    assert (mass-q[0]+eq)/(g*g)<R('.1325')
                    assert (su.norm(q,True)+eq)/(g*g)<R('.1498')
                    margin=0
                data.append((g,q,eq,margin))
            for i,((g,q,eq,u),(h,r,er,v)) in enumerate(zip(data,data[1:])):
                dr=su.norm([x-y for x,y in zip(q,r)])+eq+er
                K=R('6.75')*h*h*dr*dr+(h-g)**2+(h*h-g*g)*dr
                print('Upper 4K',grid[i],up(4*K*10**6),flush=True)
                if projected:
                    assert 4*K*10**6<u+v
                else:
                    assert 4*K<R('.0024')
    assert R('.00018')+R('.0024')/16<eps*lo*mu
    assert 1+R('.0025')**2/(4*lo)<R('1.000001')
    assert R('.5561')*R('1.000001')+eps<R('.557')
    assert R('.1325')*R('1.000001')<R('.133')
    assert R('.1498')*R('1.000001')<R('.15')
    assert R('.5514')-eps>mlo
    h=R('.034')
    assert eps+sqrt_up(gamma/kappa)<h
    assert midlo+R('.1')**2/3*(1-midlo)+eps*sqrt_up(10)<R('.4192')
    assert R('.34')+R('.0192')*(R('.66')-R('.227'))+h*sqrt_up(R(25,6))<R('.4192')
    assert lo*R('.34')>R('1.27')

def curvature():
    x=R('.13')
    k=R('.55')
    v=R('1.31')
    assert lo*midlo-x/mlo>v and v*mlo>R(2,3)
    assert 5*(1+v/5)<9*(1+v/3)*mlo
    W=x/(1+x-5*k*x*(1+x)/2)
    assert 0<W<R('.141')
    assert R('.797')**2<R(7,11)
    value=0
    for i in range(200):
        r=R(i+1,100)
        theta=k*R('.141')*r*r/2
        phi=4+2*(1-2*theta)**3-k*theta*((6-8*theta)**2+24)/2
        assert theta<=R('.156') and phi>0
        term=R(i,100)**2*exp_poly(-r*r/2,13)
        value+=(1-3*x/2)*R('.797')*term*phi/(300*(1+k*x*r*r/2)**3)
    print("Curvature lower bound in 1e-6",int(value*10**6))
    assert value>R('.69')

def scalar_gap():
    x=R('.1084')
    k=R('.54')
    v=R('1.55')
    assert lo*midlo>v and (1+v/5)/(1+v/3)<3*mlo*R('.53')
    v=R('1.35')
    t=R('1.15')
    assert lo*midlo-x/mlo>v and v*mlo>t*(1+t/3)/(1+t)
    assert 1-(1+t/5)*(1+t)/(3*(1+t/3)**2)<k
    assert 1-(1+v/5)/(1+v/3)/(3*mlo)>R('.469')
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
    print("Upper J,J' in units of 1e-9",up(J*10**9),up(Jp*10**9))
    assert J<-R('.00012') and Jp<R('.0117')
    assert R('.0117')**2<2*R('.69')*R('.00012')
    assert R('.0117')<R('.69')*(R('.13')-x)
    assert R('.685')**2>R('.469')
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
        lower=R('.469')/(1+R('.685')*7*h/2)**2/(1+k*7*h/2)
        assert coeff>0 and lower>0
        value+=(h**3-l**3)*(b**3-5*l*coeff*lower)/2
    print('Scalar gap upper bound in units of 1e-9',up(value*10**9))
    assert value<R('.000473')
    assert R('.000474')+R('.0000005')<gamma

def response_cap():
    u=1-R('.218')*L
    c=R('1.425')*lo
    theta=1/(1+R('.811')*L)
    t=R('.141')
    assert R('.216')+R('1.5')*19*R('.008')**2<R('.218')
    assert R('.811')*R('3.14159')**2>8
    assert 3*lo*theta/4>R('.63')
    a,A,s=map(R,('.218','.225','.151'))
    assert R('.557')<=R('.332')+A and mlo>=R('.332')+a
    assert R('.15')+eps<s
    det=lambda b:theta*b+2*t*theta*theta*b*b-t*t
    C=lambda b:(theta+(1-theta)**2*b-2*t*(1-b))/det(b)
    b0,b1=u+c*a*a,u+c*(A*A+s*s)
    assert 0<det(u)<det(b0)<det(b1)
    assert theta-t-theta*(1-theta)*b1>0 and theta-(1+theta)*t>0
    energy=C(u)+c*a*a*(C(b1)-C(u))/(b1-u)
    shift=c*A*(theta-(1-theta)*t-2*t*t+2*theta*theta*t*b1)/det(b0)
    print("Energy and shift coefficients in 1e-6",up(energy*10**6),up(shift*10**6))
    target=sqrt_up(4*energy/(3*lo))+shift*2*sqrt_up(R('.0065'))/(3*lo)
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
    sp.Zstar,sp.Bstar=55*D//100,21*D//100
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
    assert counts==[2634,531,0,870,0] and depth==27

def static():
    for i in range(254,331):
        v=R(i,200)
        a=gain(v)
        c=R('.406')-R('.024')*v/(1+v/3)
        e=a-R('.024')*v/(1+v)
        assert c<R('.3846')
        assert e>R('.0292')
        if i==330:
            assert e>R('.03245')
        ell=R('.406')*(1+v/3)/(1+v)-a
        assert ell>R('.19')
        assert (1+v/5)/(3*(1+v))>R('.869')*ell
        assert R('.495')**2>1-R('.869')**2
        val=0
        for j in range(15):
            val+=(-v)**j/fac(j)*sum((-1)**k*comb(j,k)*
                (R(1,2*k+1)+2*v/(2*k+3)+v*v/(2*k+5)) for k in range(j+1))
        assert (val-1)/(1+v)**2<R('.227')**2
        assert 1-1/(1+v)>R('.558')
    assert L*(R('.15')+R('.034'))*R('.227')<R('.164')
    assert R('.0292')-R('.005')**2>R('.0291')
    assert R('.03245')-R('.005')*(L*(R('.557')+R('.034'))-R('1.65'))>R('.0291')
    for i in range(97,168):
        v=R(i,100)
        assert R('.406')-R('.024')*v/(1+v/3)<R('.389')
        assert gain(v)-R('.024')*v/(1+v)>R('.025')
    assert lo*(R('1.30')*R('.48')-R('.364'))>R('.97')
    assert L*(R('.364')-R('.30')*R('.48'))+R('.01')<R('.87')
    assert L*R('.65')-R('1.67')<R('.87')
    assert lo*(R('.025')+R('.046')*R('.87'))/exp_up(R('1.74'))>R('.042')
    print("Static gains, angular means and variances passed.")

def local():
    def Y(G):
        assert 0<=G<R('.0065')
        return base+L*sqrt_up(facY*G)
    def bound(z,y,delta):
        p=L*z/2
        w=R('1.633')*p
        second=(R('.406') if not delta else R('.3846'))*y-delta
        third=R('.91')*y*p/6
        fourth=R('1.84')*y*p*p/24
        tail=R('.46')*L*w**5/(120*p*p)
        return second+third+fourth+tail/(1-w/6)
    angular=[]
    for i in range(200):
        t=R(i,200)
        r=sqrt_up(1-t*t)
        s=R(i+1,200)
        h=min(R('.91'),R('.19')*r**3+R('.3')*r*r*s+R('.735')*r*s*s+R('.91')*s**3)
        k=1-t*t
        gain=R(0)
        if k<R('.869'):
            gain=max(0,R('.19')*(1-R('.869')*k-R('.495')*sqrt_up(1-k*k)))
        angular.append((gain,h))
    z0=R('.09')
    y=L
    for i in range(4):
        P=bound(z0,y,0)
        print('Coarse estimate in 1e-6',up(P*10**6))
        if i<3:
            assert P>1
            y=Y(gamma+(P-1)*L*z0*z0/4)
    assert P<R('.995')
    r=R('.4')
    def A(h):
        return L*(R('.133')-R('.227')*r**2/3-R('.17')*r**4/5+h*sqrt_up(R('1.5')))/(1-r*r)+R('.005')
    assert L*R('.557')-R('1.65')<A(0)
    worst_z=worst_c=0
    for j in range(100):
        y=Y(gamma*(j+1)/100)
        h=eps+sqrt_up(gamma*(j+1)/(100*kappa))
        a=A(h)
        p0=1/(1+(R('.721')+R('.082')/a)*(exp_up(2*a)-1))
        delta=lo*min(R('.0291')/R('1.164'),p0*(R('.0291')+R('.053')*a))
        z=z0
        for step in range(3):
            v=sqrt_up(4*gamma*(1-R(j,100))/(lo*(1-bound(z,y,delta))))
            assert v<z
            z=v
        worst_z=max(z,worst_z)
        p=L*z/2
        w=R('1.633')*p
        second=R('.3846')*y-delta
        third=max(h*y*p/4-lo*p0*bonus for bonus,h in angular)
        fourth=R('1.84')*y*p*p/12
        tail=R('.46')*L*w**5/(48*p*p*(1-w/5))
        worst_c=max((second+third+fourth+tail)/(1-gamma),worst_c)
    print("Local radius and rotation upper in 1e-6",up(worst_z*10**6),up(worst_c*10**6))
    assert worst_z<R('.050') and worst_c<R('.808356')


def remote():
    assert R('.035')+R('.145')*cap/L<R('.36')**2
    assert R('1.633')**2>R(8,3)
    margin=1
    for i in range(90,550):
        a,b=R(i,1000),R(i+1,1000)
        s=min(R(1),R('.21')/a)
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
        A=(1-gamma)*H-5*gamma/lower+3*R('.042')-tail*L/(p*p)
        B=3*R('.389')+h3*p/3+h4*p*p/24
        E=(H+5/upper)*R('.63')*slope*slope
        assert B>0 and E>0
        y=min(cap,start+B/(2*E))
        margin=min(margin,A-B*y+E*max(0,y-start)**2)
    print('Remote margin lower in 1e-6',int(10**6*margin))
    assert margin>R('.0067')


def entropy():
    limit=R('.225')
    assert limit**3>8*gamma*(sqrt_up(3)+5*limit/2)
    x,p,r,s,u=map(R,('.1983','.0488','.0258','.0588','.0228'))
    assert 0<x<limit and min(p,r,s,u)>0 and r+s<=x and p+u<=1 and 2*limit*(p+u)<1
    B,C=u*r/2,p*s/2
    K,J=u*u*r/6,p*p*s/6
    d=p-p*p/2
    P,Q=(1-p)*B-K,(1-p)*C+J
    D=d*(R(1,2)-d)
    A=(1-2*d)*P+2*d*Q
    L2=p**4/2+max(R(0),p*p/2-A)**2
    c=p*(C-B)-K-J-(1-p)*(B*r+C*s)/3+(K*r-J*s)/4-P**2-Q**2
    assert D>0 and (2*D*x)**2>L2
    assert D*x*x+c-gamma>0 and (D*x*x+c-gamma)**2>L2*x*x
    assert gamma+x*x/4<R('.010306')
    u=2/L
    p=(R('.435')+u)/R('1.393')
    q=(R('.435')+R('.810')*u)/R('1.393')
    assert 0<q<p<1
    H=p*log_box(p/q)[0]+(1-p)*log_box((1-p)/(1-q))[0]
    print("Entropy lower in 1e-6",int(H*10**6))
    assert H>R('.010552')
    t=R(1,3)
    for v in (R('.312'),R('.309')):
        assert (1-3*v)**2*(1+L*t)**5*exp_up(L*t)<1
        t=v
    print("Overlap and endpoint tests passed.")

if __name__=='__main__':
    curvature()
    scalar_gap()
    response_cap()
    local()
    remote()
    entropy()
    static()
    spectral()
    nodes()
    print("All checks passed for 31/16 <= g <= 79/40.")
