"""Independent rational checks for SP (7.55) and SX (7.6).

Pure Python 3.10+. No external packages, no imports from the original scripts.
The independent spectral and oscillator checks are in separate programs.
Intervals use exact fractions and outward integer rounding.
"""
from fractions import Fraction as R
from math import factorial as fac, comb, isqrt, lcm
from functools import lru_cache

if not __debug__:
    raise ValueError('Keep Python assertions enabled.')


def up(n, d=1):
    """Upper integer approximation to n/d."""
    return -((-n)//d)


def sqrt_up(v, scale=10**13):
    assert v >= 0
    return R(isqrt((v*scale**2)//1)+1,scale)


def log_box(a):
    """atanh series with a two-sided absolute remainder bound."""
    assert a > 0
    t = R(a-1,a+1)
    value = 2*sum(t**(2*k+1)/(2*k+1) for k in range(21))
    err = 2*abs(t)**43/(43*(1-t*t))
    return value-err,value+err


def exp_poly(t,k):
    v = R(1)
    for j in range(k,0,-1):
        v = 1+t*v/j
    return v


def exp_up(t):
    """Even Taylor polynomial for negative t, geometric tail for t positive."""
    assert abs(t)<=2
    if t<0:
        return exp_poly(t,16)
    return exp_poly(t,16)+t**17/(fac(17)*(1-t/18))


def table(base,d,lo,hi,scale):
    lower,upper = log_box(base)
    lower = R(int(lower*10**13),10**13)
    upper = R(up(upper*10**13),10**13)
    return {i:up(scale*exp_up(R(i,d)*(upper if i>=0 else lower))) for i in range(lo,hi+1)}


def pointwise():
    scale=2**36
    d=1024
    n=d//2
    powers=table(R(2),d,-2*d,d,scale)
    score=0
    for i in range(n):
        for j in range(i,n):
            ix,jy=i+1,j+1
            # Lower bounds on loss coefficients, at the bottom left vertex.
            cx=cy=0
            if i:
                r=3*j*(d-j)-i*d
                cx=4*i*i*r*scale//(3*d*d*j*(d-j))
                cy=4*i*r*scale//(3*d*d*(d-i))
            terms=[]
            for q in (1,2,8):  # q=1/p
                m=2-q.bit_length()
                u0=up((d-i-j)*powers[max(m*(i+j),m*(ix+jy))],2*d)
                v0=up((jy-i)*powers[m*i-jy],d)
                # Evaluate the entire affine tangent at the four vertices,
                # using the signs of the combined prefactors.
                vertices=[]
                for D,E in ((0,0),(0,1),(1,0),(1,1)):
                    a=(q*D-1)*(ix if D else i)
                    b=(q*E-1)*(jy if E else j)
                    bound=4*ix*scale+u0*(d+a+b)+v0*(d+a)-d*(cx*D+cy*E)
                    vertices.append(bound)
                terms.append(max(vertices))
            score+=(1 if i==j else 2)*min(terms)**2
    B=sqrt_up(R(score,(n*d*scale)**2))
    print("SP pointwise bound", B)
    assert B<R('1.040481')
    return B


def forward():
    d=600
    n=d//2
    N=8192
    scale=2**36
    coeff=[431,236,171,85,49,25,10,4]
    # H(t) via an odd polynomial about 1/2. Integer argument grid.
    def anti(i):
        t=R(N-2*i,N)
        return sum(v*(1-t**(2*j+1))/(2000*(2*j+1)) for j,v in enumerate(coeff))
    H=[int(scale*anti(i)) for i in range(N+1)]
    def Hhi(i,j):
        return H[min(N,up(i*N,j))]+1
    def Hlo(i,j):
        return H[max(0,i*N//j)]
    p=table(R('1.42'),d,0,d,scale)
    m=table(R(2),d,-n,0,scale)
    score=0
    for i in range(n):
        for j in range(i,n):
            X,Y=i+1,j+1
            A=up((d-i-j)*p[X+Y],2*d)+up((Y-i)*p[i]*m[-Y],scale*d)
            # The following three sums operate on scale d^2 times scale.
            B=X*X*Hhi(1,1)+Y*Y*Hhi(X,max(1,j))
            B+=(d-j)**2*Hhi(X,d-Y)
            B+=(d-i)**2*(Hhi(Y,d-X)-Hlo(j-X,d-i))
            roots=X*X*scale+sum(1+isqrt(scale**2*X*t**3) for t in (Y,d-j,d-i))
            bound=A+up(1000*B+42*roots,500*d**2)
            score+=(1 if i==j else 2)*bound**2
    A=sqrt_up(R(score,(n*scale)**2))
    print("SX forward absolute moment bound", A)
    assert A<R('.867767')
    return A


@lru_cache(None)
def gain(v):
    """Integrate the square of the two-variable polynomial by simplex moments.

    Coordinates x and h=y-x. Expand the exponential through degree 9.
    Directly integrate K to obtain H. The integrand error for K is bounded
    by (v/2)^10/10! and hence so is the error in L on the lag triangle.
    """
    order=9
    k=[R(0)]*(2*order+3)
    for power in range(order+1):
        for j in range(power+1):
            value=(-2*v)**power*(-1)**j*comb(power,j)/fac(power)
            for l,c in enumerate((1,-4*v/(1+v),4*v/(1+v))):
                k[power+j+l]+=c*value
    H=[R(0)]+[a/(i+1) for i,a in enumerate(k)]
    poly={(0,0):R(1)}
    def insert(coef,m,n,A):
        # A(x,h)=A[0]+A[1] x+A[2] h
        for j,r in enumerate(coef):
            for i in range(j+1):
                b=r*comb(j,i)*m**i*n**(j-i)
                if b:
                    for shift,c in zip(((0,0),(1,0),(0,1)),A):
                        key=i+shift[0],j-i+shift[1]
                        poly[key]=poly.get(key,R(0))+c*b
    insert(k,1,0,(-1,4,0))
    insert(k,1,1,(-1,4,0))
    insert(H,1,0,(12,0,0))
    insert(k,2,1,(1,-2,-1))
    insert(k,0,1,(0,0,1))
    insert(H,2,1,(6,0,0))
    insert(H,0,1,(-6,0,0))
    den=lcm(*(u.denominator for u in poly.values()))
    terms=[(i,j,int(v*den)) for (i,j),v in poly.items() if v]
    degree=2*max(i+j for i,j,v in terms)
    mult=fac(degree+2)*2**(degree+2)
    def moment(i,j):
        return 8*fac(i)*fac(j)*(mult//(fac(i+j+2)*2**(i+j+2)))
    M={(i,j):moment(i,j) for i in range(degree+1) for j in range(degree+1-i)}
    square=sum(v*w*M[i+l,j+m] for i,j,v in terms for l,m,w in terms)
    error=(v/2)**(order+1)/fac(order+1)
    return R('.406')*(1+v/3)/(1+v)-sqrt_up(R(square,mult*(15*den)**2))-error


def static_tests():
    for (lo,hi,step,target) in [(85,150,5,35),(92,155,1,36),(125,150,1,42)]:
        result=min((gain(R(i,100)),i) for i in range(lo,hi+1,step))
        print("Static gain lower bound in 1e-6, grid minimizer", int(10**6*result[0]),result[1])
        assert result[0]>R(target,1000)
    ratio=lambda j:(1+R('.92')/(2*j+1))/(1+R('.92')/3)
    assert R(8,15)**2*ratio(3)**2 < 6*R('.190')**2
    assert R(12,35)*ratio(4) < R('.294')


def params(sx):
    if sx: return tuple(map(R,('1.8875','1.9','1.066','.000215')))
    return tuple(map(R,('1.875','1.8875','1.062','.000185')))


def curve():
    # Uniform lower bound on -J'' for x in [.079,.10].
    value=0
    assert R('.797')**2 < R(7,11)
    for i in range(200):
        r=R(i+1,100)
        theta=R('.11')*r*r/3
        phi=4+2*(1-2*theta)**3-theta*((6-8*theta)**2+24)/3
        assert theta<R('.15') and phi>0
        term=R(i,100)**2*exp_poly(-r*r/2,13)
        value+=R('.85')*R('.797')*term*phi/(300*(R('1.10')+r*r/30)**3)
    print("SX curvature lower bound in millionths",int(value*10**6))
    assert value>R('.55')


def scalar_tests(sx):
    g0,g1,alpha,gamma=params(sx)
    lo,L=g0**2,g1**2
    mu=1-R('.242')*L
    kappa=3*lo*mu/4
    assert 0<mu<R(1,2)
    assert (1-R('.242')-18/L)**2 < 40*(9/L**2-R('.242'))
    m,b,eps,delta,x,v,err,e0,e1,X=map(R,
        ('.559','.412','.002','.0273','.079','1.45','.000884','.4286','.360','.0816') if sx else
        ('.561','.415','.0015','.0241','.075','1.4','.000711','.4303','.368','.0779'))
    assert err<eps*lo*mu and eps+sqrt_up(gamma/kappa)<delta
    assert b+R('.0192')*(1-b)+eps*sqrt_up(R(25,6))<e0
    assert e1+R('.0192')*(1-e1)+delta*sqrt_up(R(25,6))<e0
    assert lo*e1>R('1.25')
    assert lo*b>v and (1+v/5)/(1+v/3)<3*m*R('.52')
    assert (lo*b*m-x)/(1+x)>R(2,3)
    a=x/(1+x)
    k=R('.55')
    r=5*(1+2*x+R('.52')*x*x)/(1+x)
    W=1/(1/a-k*r/2)
    B=a+k*W*W*(r-5)/2
    V=5*k*k*B**4/(2*(1-15*k*k*W*W))
    assert 15*k*k*W*W<1 and alpha*B<x
    J=(B*B+V)/x-x/alpha**2
    Jp=(B*B+3*V)/(x*x)-1/alpha**2
    curvature=R('.43') if sx else R('.16')
    assert J<0 and Jp>0 and Jp**2 < -2*curvature*J
    assert Jp<curvature*(R('.10')-x)
    assert 1/(1+x-R('2.5')*k*x*(1+x))<R('1.06')
    assert 1/(1+x)-R('2.5')*k*R('1.06')**2*x>R('.8')
    assert (1+x)**2*R('1.06')<3
    assert 3*R('.8')-3*R('.8')**2*x>R('2.20')
    gap=x**3*(1-R('1.65')*x)/2
    assert gap<(R('.0002144') if sx else R('.0001849'))
    assert gap+(R('.0000005') if sx else R('.0000001'))<gamma
    assert lo*X**3>8*gamma*(sqrt_up(R(3))/g0+R('2.5')*X)
    H=gamma+L*X*X/4
    assert H<(R('.006225') if sx else R('.005590'))
    if sx:
        t,u,A,B=R('.137'),2/L,R('.88'),R('1.041')
        r=R('.833')*u
        f=lambda y:log_box(1+t*(y-r))[0]
        D=((A+u)*f(B)+(A-u)*f(-B))/(2*B)+(1-A/B)*f(0)
        assert D>R('.00643')
        assert delta+R('.035')*sqrt_up(R(2,3))<R('.056')
        assert delta+R('.035')*sqrt_up(R(2,3))/2<R('.042')
        assert R('.30')+R('.0192')*R('.70')+R('.056')*sqrt_up(R(25,6))<e0
    else:
        p=R(1,2)+1/(L*R('1.041'))
        q=R(1,2)+R('.825')/(L*R('1.041'))
        D=p*log_box(p/q)[0]+(1-p)*log_box((1-p)/(1-q))[0]
        assert D>R('.005745')
    print('SX' if sx else 'SP', 'Gap upper (1e-9), entropy upper and lower (1e-9)', up(gap*10**9),up(H*10**9),int(D*10**9))
    d=R(1,3)
    for h in (R('.31'),R('.3048') if sx else R('.304')):
        assert (1-3*h)**2*(1+L*d)**5*exp_up(L*d)<1
        d=h
    assert d<R('.305')<e1


def radial(sx):
    g0,g1,alpha,gamma=params(sx)
    lo,L=g0**2,g1**2
    mu=1-R('.242')*L
    kappa=3*lo*mu/4
    if sx:
        theta=1/(1+R('.811')*L)
        d=R('.157')
        assert mu*theta<d<theta+mu*theta**2
        assert mu*(1-2*mu*theta)>d*(1-2*mu)
        assert 4/(3*lo*d)<R('2.4')
        factor=R('2.4')*L**2
        eps,c,e=map(R,('.002','.563','.64'))
    else:
        assert 3*lo/(4*(1+R('.811')*lo))>R('.63')
        factor=L*L*((1-2*mu)/kappa+1/R('.63'))
        eps,c,e=map(R,('.0015','.565','.632'))
    assert R('.811')*R('3.14159')**2>8
    eta=R('1.633')
    assert eta**2>R(8,3)
    base=alpha*g1
    def Y(G):
        return base+sqrt_up(factor*G)
    def bound(z,y,loss=0,derivative=False):
        # Cauchy and SZ tail terms. Use p^2/q=lambda before bounding.
        p=L*z/2
        w=eta*p
        assert w<1
        second=R('.406')*y-loss
        third=R('.91')*y*p/6
        fourth=R('1.84')*y*p*p/24
        tail=R('.46')*L*w**5/(120*p*p)
        if derivative:
            return (second+3*third/2+2*fourth+5*tail/(2*(1-w/5)))/(1-w*w/(2*(1-w/3)))
        return second+third+fourth+tail/(1-w/6)
    z0=R('.06')
    initial=R('1.53') if sx else R('1.51')
    assert bound(z0,L)<initial
    assert Y(gamma+(initial-1)*L*z0*z0/4)<R('2.30')
    assert bound(z0,R('2.30'))<R('.98')
    # Check the static cap at h=0. The margin grows with h.
    assert L*c-R('1.5')<L*(R('.133')+R('.0192')*e)+R('.01')
    assert R(25,6)-1>1
    zmax=cmax=0
    for j in range(50):
        low,high=gamma*j/50,gamma*(j+1)/50
        h=eps+sqrt_up(high/kappa)
        y=Y(high)
        a=L*(R('.133')+h*sqrt_up(R(25,6)-1)+R('.0192')*e)+R('.01')
        loss=lo*R('.042')/exp_up(2*a)
        z=z0
        for rep in range(2):
            margin=1-bound(z,y,loss)
            assert margin>0
            new=sqrt_up(4*(gamma-low)/(lo*margin),10**8)
            assert new<z
            z=new
        zmax=max(zmax,z)
        cmax=max(cmax,bound(z,y,loss,True))
    print('SX' if sx else 'SP', 'Local radius and rotation upper in 1e-8',up(zmax*10**8),up(cmax*10**8))
    assert zmax<(R('.035') if sx else R('.032'))
    assert cmax<(R('.833') if sx else R('.825'))

    cap,db,sz,b,loss,step,vcap,vmin,vmax,gs,coef3,coef4,coef6=map(R,
        ('2.30','.205','.51','.81','.025','.01','1.55','.92','2.02','.036','.190','.294','.36') if sx else
        ('2.27','.20','.50','.84','.022','.05','1.50','.85','2','.035','.218','.343','.375'))
    assert base>=vmax
    assert lo*(R('1.30')*R('.48')-R('.364'))>vmin
    assert L*(R('.364')-R('.30')*R('.48'))+step<b
    assert L*R('.65')-vcap<b
    assert lo*gs/exp_up(2*b)>loss
    assert R('.035')+R('.145')*cap/L<coef6**2
    # Every pointwise Y in [0,cap] is covered continuously.
    # The elementary quadratic minimization below replaces the Y grid.
    worst=R(100)
    for i in range(60,int(sz*1000)):
        a,d=R(i,1000),R(i+1,1000)
        sigma=min(R(1),db/a)
        rho=sqrt_up(1-sigma*sigma,10**8)
        h3,h4=R('.91'),R('1.84')
        if sigma**2<=R(4,5):
            h3=min(h3,coef3*rho**3+3*R('.1')*rho**2*sigma+3*R('.245')*rho*sigma**2+h3*sigma**3)
        if sigma**2<=R(1,2):
            h4=min(h4,coef4*rho**4+4*R('.131')*rho**3*sigma+6*R('.211')*rho**2*sigma**2+4*h4*rho*sigma**3+h4*sigma**4)
        t,T=lo*a*a/4,L*d*d/4
        p=L*d/2
        w=eta*p
        assert 0<w<2 and 0<t<T<R(5,2)
        # Evaluate through degree 13, with a geometric tail starting at 14.
        tail=coef6*w**6/fac(6)
        tail+=R('.46')*sum((k-5)*w**k/fac(k) for k in range(7,14))
        tail+=R('.46')*9*w**14/(fac(14)*(1-w/13))
        # Ratio after 14 is w*10/(9*15) < w/13.
        A=3+t/2-T*T/6-T**3/3
        B=(1-gamma)*A-5*gamma/t+3*loss-tail*L/p**2
        D=3*R('.406')+h3*p/3+h4*p**2/24
        E=(A+5/T)/factor
        assert D>0 and E>0
        y=min(cap,base+D/(2*E))
        margin=B-D*y+E*max(0,y-base)**2
        worst=min(worst,margin)
    print('SX' if sx else 'SP', 'Continuous remote margin lower bound in 1e-6',int(worst*10**6))
    assert worst>(R('.008') if sx else R('.022'))


def main():
    pointwise()
    forward()
    static_tests()
    curve()
    for sx in (False,True):
        scalar_tests(sx)
        radial(sx)
    print("Independent angular, static, curvature, scalar, entropy, radius and endpoint checks passed.")


if __name__ == '__main__':
    main()
