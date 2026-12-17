"""Integer and rational checks for P053.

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

g0,g1=R(203,100),R(2033,1000)
lo,L=g0*g0,g1*g1
alpha,gamma=R('1.1072'),R('.000941')
base=alpha*g1
mu=1-R('.216')*L
kappa=3*lo*mu/4
eps=R('.00115')
mlo,midlo=R('.5425'),R('.405')
facY=R('1.98')
cap,start,slope=map(R,('2.54','2.375','.79'))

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
            grid=(4060,4063,4065,4066) if projected else tuple(range(4060,4067,2))
            data=[]
            for j in grid:
                g=R(j,2000)
                pars=[((3800-j)*(3750-j)*a+2*(j-3700)*(3800-j)*b+(j-3750)*(j-3700)*c)//5000
                      for a,b,c in zip(start,left,right)]
                mass=g*(alpha if projected else R('1.10572')+R('.303')*(g-g0))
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
                    assert su.norm(diff)+err<R('.00045')
                    assert (sum(a*R(24,100)**(2*i)/(2*i+1) for i,a in enumerate(q))+eq)/(g*g)<R('.4173')
                    assert (q[0]-eq)/(g*g)>R('.4124')
                    assert (q[1]-eq)/(g*g)>R('.223')
                    assert (q[2]-eq)/(g*g)>R('.17')
                    assert R('.5443')<mass/(g*g)<R('.5450')
                    assert (mass-q[0]+eq)/(g*g)<R('.1321')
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
                    assert 4*K<R('.00042')
    assert R('.00045')+R('.00042')/16<eps*lo*mu
    assert 1+R('.0010')**2/(4*lo)<R('1.000001')
    assert R('.5450')*R('1.000001')+eps<R('.547')
    assert R('.1321')*R('1.000001')<R('.133')
    assert R('.1509')*R('1.000001')<R('.151')
    assert R('.5443')-eps>mlo
    assert midlo+R('.1')**2/3*(1-midlo)+eps*sqrt_up(10)<R('.4124')
    assert R('.4173')*R('1.000001')<R('.418')

def curvature():
    x=R('.18')
    k=R('.55')
    v=R('1.31')
    assert lo*midlo-x/mlo>v and v*mlo>R(2,3)
    assert 5*(1+v/5)<9*(1+v/3)*mlo
    W=x/(1+x-5*k*x*(1+x)/2)
    assert 0<W<R('.205')
    assert R('.797')**2<R(7,11)
    value=0
    for i in range(200):
        r=R(i+1,100)
        theta=k*R('.205')*r*r/2
        phi=4+2*(1-2*theta)**3-k*theta*((6-8*theta)**2+24)/2
        assert theta<=R('.226') and phi>0
        term=R(i,100)**2*exp_poly(-r*r/2,13)
        value+=(1-3*x/2)*R('.797')*term*phi/(300*(1+k*x*r*r/2)**3)
    print("Curvature lower bound in 1e-6",int(value*10**6))
    assert value>R('.52')

def scalar_gap():
    x=R('.139')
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
    assert J<-R('.000359') and Jp<R('.0175')
    assert R('.0175')**2<2*R('.52')*R('.000359')
    assert R('.0175')<R('.52')*(R('.18')-x)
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
    assert value*10**9<940000
    assert R('.000940')+R('.0000005')<gamma

def response_cap():
    u=1-R('.218')*L
    c=R('1.425')*lo
    theta=1/(1+R('.811')*L)
    t=R('.128')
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
    target=sqrt_up(4*energy/(3*lo))+shift*2*sqrt_up(R('.015'))/(3*lo)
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
    sp.Zstar,sp.Bstar=570*D//1000,214*D//1000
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
            sp.Zstar=(570 if m<=R('.51') else (500 if m<=R('.54') else 445))*D//1000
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
    assert counts==[8284,436,0,3971,0] and depth==33


def c2(v):
    return R('.406')-R('.024')*v/(1+v/3)

def pr(v,A,cov):
    return 1/(1+(1-v/(2*(1+v))+cov/(2*A))*(exp_up(2*A)-1))

def gainend(e,f,v,A,cov):
    return lo*min(e/(1+cov),pr(v,A,cov)*(e+f*A))

def static_hessian(v,p):
    from math import lcm
    order=9
    k=[R(0)]*(2*order+3)
    for power in range(order+1):
        for j in range(power+1):
            value=(-2*v)**power*(-1)**j*comb(power,j)/fac(power)
            for l,c in enumerate((1,-4*v/(1+v),4*v/(1+v))):
                k[power+j+l]+=c*value
    poly={(0,0):1-6*p+9*p*p}
    def insert(coef,m,n,A):
        # A(x,h)=A[0]+A[1] x+A[2] h
        for j,r in enumerate(coef):
            for i in range(j+1):
                b=r*comb(j,i)*m**i*n**(j-i)
                if b:
                    for shift,c in zip(((0,0),(1,0),(0,1)),A):
                        key=i+shift[0],j-i+shift[1]
                        poly[key]=poly.get(key,R(0))+c*b
    insert(k,1,0,(2-6*p,-8,0))
    insert(k,1,1,(2-6*p,-8,0))
    insert(k,2,1,(4,-8,-4))
    insert(k,0,1,(0,0,4))
    den=lcm(*(u.denominator for u in poly.values()))
    terms=[(i,j,int(v*den)) for (i,j),v in poly.items() if v]
    degree=2*max(i+j for i,j,v in terms)
    mult=fac(degree+2)*2**(degree+2)
    def moment(i,j):
        return 8*fac(i)*fac(j)*(mult//(fac(i+j+2)*2**(i+j+2)))
    M={(i,j):moment(i,j) for i in range(degree+1) for j in range(degree+1-i)}
    square=sum(v*w*M[i+l,j+m] for i,j,v in terms for l,m,w in terms)
    error=(v/2)**(order+1)/fac(order+1)
    return sqrt_up(R(square,mult*(6*den)**2))+3*error

def static():
    assert g0*g0< R(500,121) < L
    assert L*R('1.011')<=R('4.18')
    for i in range(150,341):
        v=R(i,200)
        a=gain(v)
        e=a-R('.024')*v/(1+v)
        assert e>R('.022')
        if i>=180:assert e>R('.024')
        if i>=200:assert e>R('.026')
        if i>=240:
            for p in (R('.324'),R('.340')):
                assert static_hessian(v,p)<R('.150')
                if i>=256:assert static_hessian(v,p)<R('.142')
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
            d1=gainend(e,R('.046'),v0,A,B)
        else:
            d1=gainend(e-R('.0005'),R('.05835'),v0,A,B)
        d2=gainend(R('.0328'),R('.048'),R('1.70'),C,B)
        print('Static row gains in units 1e-6',idx,int(d1*10**6),int(d2*10**6))
        assert d1>d and d2>d
    print("Static estimates passed.")

rows=[tuple(map(R,row)) for row in [
    ('.47','.49','1.01','.0263','.3879','.0474'),
    ('.49','.50','1.105','.0275','.3867','.0500'),
    ('.50','.51','1.175','.0283','.3858','.0522'),
    ('.51','.52','1.21','.02865','.3854','.0615'),
    ('.52','.53','1.26','.0292','.3848','.0632'),
    ('.53','.54','1.315','.02975','.3841','.0650'),
    ('.54','.55','1.385','.0304','.3833','.0670'),
    ('.55','.60','1.42','.0307','.3829','.0678'),
    ('.60','.625','1.70','.0328','.3800','.0615'),
    ('.625','.635','1.70','.0328','.3800','.0590')]]

def remote():
    assert R('.035')+R('.145')*cap/L<R('.356')**2
    assert R('1.633')**2>R(8,3)
    assert R(5,9)<cap/lo<R('.629')
    assert 3*lo>4*R('1.4')*(1+R(2,3)*L*R('.629')**2)
    assert cap/lo<R('.621')
    for v,t,b in [(R('1.01'),R('.68'),R('1.77')),(R('1.21'),R('.82'),R('1.82'))]:
        k=R('1.5')-R(5,6)*(1+t/5)*(1+t)/(1+t/3)**2
        a=t*(1+t/3)/(1+t)/v
        assert 3*lo>4*b*(1+L*max(R(2,3)*a*a,k*R('.621')**2))
    q0=slope*sqrt_up(R('1.82'))
    q1=sqrt_up(1/(facY*L**2))
    tiny=R(1,10**12)
    cuts=(start+(start-base)*(q1-tiny)/(q0-q1+tiny),start+(start-base)*q1/(q0-q1-tiny))
    assert base<start<cuts[0]<cuts[1]<cap
    margins=[1]*len(rows)
    for i in range(123,570):
        a,b=R(i,1000),R(i+1,1000)
        s=min(R(1),R('.214')/a)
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
        tail=R('.356')*w**6/fac(6)
        tail+=R('.46')*sum((k-5)*w**k/fac(k) for k in range(7,11))
        tail+=R('.46')*6*w**11/(fac(11)*(1-w/10))
        H=3+lower/2-upper**2/6-upper**3/3
        for j,(_,mh,_,_,c,d) in enumerate(rows):
            s0,t0=(L*mh,1/L) if j<6 else (start,slope)
            if (j>=3 and i>=500) or (j>=6 and i>=445):continue
            A=(1-gamma)*H-5*gamma/lower+3*d-tail*L/(p*p)
            B=3*c+h3*p/3+h4*p*p/24
            E=(H+5/upper)*(R('1.77') if j<3 else R('1.82'))*t0*t0
            assert B>0 and E>0
            if j<6:
                y=min(cap,s0+B/(2*E))
                val=A-B*y+E*max(0,y-s0)**2
            else:
                F=(H+5/upper)/(facY*L**2)
                assert cap-base<L*sqrt_up(facY*R('.015'))-R(1,10**10)
                cutL,cutH=cuts
                y=min(cutH,base+B/(2*F))
                val=A-B*y+F*max(0,y-base)**2
                y=min(cap,max(cutL,s0+B/(2*E)))
                val=min(val,A-B*y+E*max(0,y-s0)**2)
            margins[j]=min(margins[j],val)
    print('Remote margin lower in 1e-6',[int(10**6*t) for t in margins])
    assert min(margins)>R('.0053')

z0=R('.123')
def Y(G):
    assert 0<=G<R('.015')
    return base+L*sqrt_up(facY*G)
def bound(z,y,c=R('.406'),d=0):
    p=L*z/2
    w=R('1.633')*p
    return c*y-d+R('.91')*y*p/6+R('1.84')*y*p*p/24+R('.46')*L*w**5/(120*p*p*(1-w/6))
def A(h):
    r=R('.4')
    return max(L*(R('.133')-R('.223')*r**2/3-R('.17')*r**4/5+h*sqrt_up(R('1.5')))/(1-r*r)+R('.005'),L*(R('.5561')+h)-R('1.70'))
def vlo(h):
    b=R('.4')
    return lo*(R('.4124')+R('.223')*b*b/3+R('.17')*b**4/5-R('.5451')*b*b-h*sqrt_up(1/b-2*b*b+b**4))/(1-b*b)-R('.005')
mu1=1-R('.201')*L
kappa1=3*lo*mu1/4
def bootstrap():
    y=L
    for i in range(22):
        if i<8:
            P=bound(z0,y)
        else:
            v=R(int(100*vlo(h)),100)
            a=A(h)
            assert v>=R('.75') and a<R('1.25')
            e,f=(R('.024'),R('.046')) if v>=R('.90') else (R('.022'),R(0))
            d=lo*(e+f*a)*exp_poly(-2*a,19)
            if a<=1:
                assert L*(R('.151')+h)*R('.23')<R('.23')
                d=max(d,gainend(e,f,v,a,R('.23')))
            assert e>=f/2 and d>0
            P=bound(z0,y,c2(v),d)
        print('Coarse estimate in 1e-6',i,up(P*10**6),flush=True)
        G=gamma+max(0,P-1)*L*z0*z0/4
        y=Y(G)
        h=eps+sqrt_up(G/kappa)
    assert P<R('.995') and G==gamma
    t0=R('.011')
    for old,V,H,new in [('.216','1.20','.150','.204'),('.204','1.28','.142','.201')]:
        h=eps+sqrt_up(gamma/(3*lo*(1-R(old)*L)/4))
        v=vlo(h);a=A(h)
        assert v>=R(V) and a<R('.93')
        assert L*(R('.5451')+h+t0)-R('1.70')<=a
        b=L*(R('.151')+h)*R('.23')
        p0=pr(v,a,b)
        print("Hessian refinement h,v,p0,cap",*[up(x*10**6) for x in [h,v,p0,R('.216')-p0*(R('.216')-R(H))]])
        assert R('.216')-p0*(R('.216')-R(H))<R(new)
    h=R('.0440')
    assert eps+sqrt_up(gamma/kappa1)<h
    assert vlo(h)>R('1.28') and vlo(0)<R('1.70')
    assert (vlo(h)+R('.005'))/lo>R('.31')
    assert L*(R('.151')+h)*R('.23')<R('.187')
    assert A(h)<R('.87')
    assert L*(R('.5451')+h+R('.010'))-R('1.70')<R('.85')
    assert R('.0328')-R('.005')*R('.85')>=R('.0285')
    assert R('.5450')*R('1.000001')<R('.5451')
    assert R('.547')+sqrt_up(facY*gamma)<R('.591')
    assert mlo/(1+R(2,3)*L*t0*mlo)>R('.53')
    assert R('1.28')*R('.53')>R('.62')
    assert base/L>R('.5425') and R('1.15')*R('.5425')>R('.62')
    v=R('.90')
    assert v*(1+v/3)/(1+v)<R('.62')
    assert R('1.5')-R(5,6)*(1+v/5)*(1+v)/(1+v/3)**2<R('.40')
    u=mu1
    c=3*lo/2
    l,H,s=map(R,('.2025','.224','.153'))
    assert mlo-R('.340')>=l and R('.547')-R('.324')<=H
    W=(u+c*s*s)/(u*(u+c*(l*l+s*s)))
    D=c*H/(u+c*l*l)
    B=1+R('.40')*L*R('.591')**2
    print('Displaced mean',up((B-2+W/(1-D*t0))*10**6))
    assert D*t0<1 and B-2+W/(1-D*t0)<R('3.00')
    assert 4*gamma<3*lo*R('3.00')*t0*t0
    assert R('3.00')*4/(3*lo)<R('.99')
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

def localcoeff(v,a,h):
    assert R('1.20')<=v<R('1.70') and 0<a<R('.87')
    e,f=R('.02805'),R('.05835')
    if v>=R('1.30'):e=R('.02910')
    if v>=R('1.40'):e=R('.03003')
    if v>=R('1.50'):e=R('.0308')
    if v>=R('1.60'):e=R('.0316')
    A0=L*(R('.5551')+h)-R('1.70')
    cov=R('.187')
    return up7(c2(v)),down7(min(gainend(e,f,v,a,cov),gainend(R('.0328'),R('.048'),R('1.70'),A0,cov))),down7(pr(v,a,cov))

def local_table(n):
    data=[]
    for j in range(n):
        G=gamma*(j+1)/n
        y=up7(base+L*sqrt_up(R('.99')*G))
        h=up7(eps+sqrt_up(G/kappa1))
        a=up7(A(h))
        v=down7(vlo(h))
        c,delta,prob=localcoeff(v,a,h)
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
    limit=R('.27')
    low=R('.14')
    assert limit**3>8*gamma*(sqrt_up(3)+5*limit/2)
    assert 0<low<limit and r+s<=low and p+u<=1 and 2*limit*(p+u)<1
    assert D>0 and 2*D*low>L0 and D*low*low+c>L0*low
    assert 2*(p*sqrt_up(3)*limit+B)/(3*g0)<R('.010')
    yield low,gamma,0,0,0
    for i in range(140,270):
        x0,x1=R(i,1000),R(i+1,1000)
        score=D*x0*x0-L0*x0+c
        if score>gamma:break
        shift=up7(2*sqrt_up(R(2,3))*(p*x1+B)/g0)
        emin=down7(2*(d*x0+P-Q)/(3*g1))
        emax=up7(2*(p*sqrt_up(3)*x1+B)/(3*g0))
        assert 0<emin<emax<R('.010')
        yield x1,up7(gamma-score),shift,emin,emax

def entropy(theta=R('.25'),N=120):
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
    assert cut/L*R('1.20')>R('.62')
    assert cut/L*9*(1+R('1.20')/3)>5*(1+R('1.20')/5)
    u=2/L
    ph=(R('.435')+u)/R('1.393')
    K=(u/R('1.393'))**2
    def binary(c0):
        qh=(R('.435')+c0*u)/R('1.393')
        assert 0<c0<1 and 0<qh<ph<1
        return ph*log_box(ph/qh)[0]+(1-ph)*log_box((1-ph)/(1-qh))[0]
    for x,gap,shift,emin,emax in overlap():
        best=1
        for g,coef,y,h,a,v in data:
            if gap<g:break
            z=up7(sqrt_up(coef*(gap-g))+shift)
            worst_z=max(worst_z,z)
            m=down7(R('.5443')-h-sqrt_up(R(2,3))*z)
            b=up7(min((1+x)/g0,R('.5451')+h+emax+sqrt_up(R(2,3))*z))
            d=up7(min(b,R('.418')+(h+sqrt_up(R(2,3))*z)*sqrt_up(R(25,6))+emax))
            k=up7(theta*L*(b+d/2))
            worst_alpha=max(worst_alpha,k)
            assert 0<k<=1 and m-k*x/g0>0
            A0=up7(1+theta**2*L-2*theta*lo*(m-k*x/g0))
            assert 0<d<=1
            G=g+gamma/N
            assert y<=cap
            mean=down7(y/L-sqrt_up(G/R('1.82'))+emin)
            m2=down7(3*mean-2/g0-sqrt_up(2+k*k)*x/g0)
            A=up7(1+theta**2*L-2*theta*lo*max(m-k*x/g0,m2))
            assert 0<A<=A0+R('.0000002')
            I=up7(sqrt_up(8*gamma*(b+2*(R('.5')+2*max(0,d-R('.5'))**2))/lo))
            e=up7(min(theta*g1*sqrt_up(d)*x,theta*L*I)/3)
            S=up7(sqrt_up(R(2,3))*min(theta*g1*d*x,theta*L*I))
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
            lowmargin=binary(R('.80'))-gamma-x*x*A0/4
            worst_low=min(worst_low,lowmargin)
            c0=up7((c*Y-delta+third+fourth+tail)/f)
            H=binary(c0)
            slope=R('.379')
            assert c2(R('1.70'))>=slope
            loss=max(0,x*x*6*theta*lo/(4*L)-4*K*(1-c0)*slope)**2/(8*K*slope*slope)
            worst_loss=max(worst_loss,loss)
            assert cut<y and c0>slope*(y-cut)
            low_y=min(low_y,H-gamma-x*x*A0/4+4*K*(1-c0)*slope*(y-cut)+2*K*slope*slope*(y-cut)**2)
            margin=H-gamma-x*x*A/4-loss
            if margin<worst:
                worst=margin
                win=(x,g,c0,H,A,loss)
            best=min(best,margin)
        if int(x*1000)%10==0:print('Overlap row',x,int(best*10**9),flush=True)
    print("Worst radius, minimum v, maximum tilt coefficient, overlap, scalar deficit lower, rotation, entropy, R, curvature loss and margin in 1e-9",
          *[up(t*10**9) for t in (worst_z,worst_v,worst_alpha)+win],int(worst*10**9))
    print("Low branch margin and maximum loss in units 1e-9",int(worst_low*10**9),up(worst_loss*10**9))
    print('Low response margin',int(low_y*10**9))
    assert worst>R('.000119') and worst_low>R('.00279') and low_y>R('.00179')
    assert win[:3]==(R('.214'),20*gamma/120,R('.8778282'))
    assert worst_loss==0 and worst_z<R('.076') and worst_v>R('1.264') and worst_alpha<R('.899')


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
    print("All checks passed for 203/100 <= g <= 2033/1000 (scalar theorem required only to sqrt(500)/11).")
