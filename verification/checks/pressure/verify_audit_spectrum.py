"""Independent interval proof for the SP / SX stationary spectral boxes.

All arithmetic uses fractions. The code follows the inequalities of
P163 section 2 and P208
section 2. No original verification routines are imported.
"""
from fractions import Fraction as R
from math import factorial as fac, comb, isqrt
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

PAIRS=[(R(a,1000),R(c,1000)) for a,c in (
    (129,5),(149,7),(165,9),(178,11),(188,13),(195,15))]
D=10**12
TAU0=R('39.47841760')
TAU1=R('39.47841761')
N=9
NPLUS=R(2*N+1,2)
TAIL1=1/(TAU0*NPLUS)
TAIL2=1/(3*TAU0**2*NPLUS**3)
EIG=range(3)
MODES=range(1,N+1)
GRID=list(map(R,('0','.34','.38','.42','.46','.51','.57','.67','1')))
CAP=R('.1592')


def low(x):
    return R((x*D)//1,D)


def high(x):
    return -low(-x)


def sqrt_low(x):
    return R(isqrt((x*D**2)//1),D)


def constants():
    def atan(m,n):
        return sum(R((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(n))
    pi0=16*atan(5,18)-4*atan(239,19)
    pi1=16*atan(5,19)-4*atan(239,18)
    assert TAU0<4*pi0*pi0<4*pi1*pi1<TAU1
    assert 3/pi0**2<R('.304') and 1/(2*pi0)<CAP
    assert pi1<R(22,7) and pi0>R('3.14159')
    L=R('3.61')
    assert R('.596')>R('.112')*L
    for n in MODES:
        h=10 if n==1 else 7*n
        assert h>2*pi1*n and TAU0*n*n+3*h*h>8*h*L
    # Positivity of m0 spectral polynomials by Bernstein coefficients.
    # On the interval [r,r+1] multiply the shifted degree-27 polynomial
    # by (1+t)^27 after substituting y=r+t/(1+t), t>=0.
    for a,c in PAIRS:
        assert 4*c*57>=2*a
        assert R('.9')+400*c-20*a>=0 and 40*c>=a
        degree=27
        w=[int(1000*(2*j+(4*c*(2*j-1)-2*a)*(2*j)*(2*j+1)))*(fac(57)//fac(2*j+1))
           for j in range(1,degree+2)]
        for r in range(100):
            b=[sum(w[j]*comb(j,i)*r**(j-i) for j in range(i,degree+1))
               for i in range(degree+1)]
            assert all(sum(b[i]*comb(degree-i,k-i) for i in range(k+1))>0
                       for k in range(degree+1))
    print('Machin bounds, tangent parameters and Bernstein tests passed.',flush=True)


def pair_sum(values):
    total=sum(values)
    return [total-x for x in values]


def mode_caps(g,x,m):
    if m<=0 or x<=0:
        return [R(0)]*N
    # Evaluate f_n at enlarged (x,m) and decreased g before rounding.
    shift=low(x*max(0,1-g*m)**2/m)
    out=[]
    for n in MODES:
        t=TAU0*n*n+shift
        root=sqrt_low(t*(t+4*g*x))
        out.append(high(min(CAP/n,2*x/(t+2*g*x+root))))
    return out


def diff(xL,yU,h,n):
    numerator=(TAU0*n*n+3*h*h)*xL-4*h*yU
    return max(R(0),numerator/(TAU1*n*n+h*h)**2)


def test(A,B,zcap,bcap,Q):
    u,g=A[0],B[0]
    a,b=A[1:],B[1:]
    lo,L=u*u,g*g
    sqmin=[x*x for x in a]
    sqmax=[x*x for x in b]
    cubemax=[x**3 for x in b]
    dm=[R(0)]*3
    dp=[CAP*(1-x) for x in a]
    for round_no in range(4):
        xl=[4*lo*x for x in pair_sum([sqmin[i]+dm[i] for i in EIG])]
        xh=[4*L*x for x in pair_sum([sqmax[i]+dp[i] for i in EIG])]
        axis=4*L*(sum(sqmax[1:])+sum(dp))
        diag=[mode_caps(u,xh[i],b[i]) for i in EIG]
        first=[max(0,(1-b[i])/2-TAIL1*xh[i]-sum(diag[i][1:])) for i in EIG]
        if any(first[i]>diag[i][0] for i in EIG):
            return 'diagonal'
        caps=[]
        for j in range(len(GRID)-1):
            w=max(a[0],GRID[j])
            v=min(b[2],GRID[j+1])
            if w<=v:
                arg=min(axis,4*L*(sum(sqmax)+sum(dp)-w*w))
                caps.append(mode_caps(u,arg,v))
        assert caps
        U=list(map(max,zip(*caps)))
        assert U==sorted(U,reverse=True)
        for i in EIG:
            d=first[i]
            dm[i]=max(dm[i],low(2*(d*d+sum(min(d,V)**2 for V in diag[i][1:]))))
            p=min(diag[i][0],R('.304')*(1-a[i]))
            one=U[1]*(1-a[i])+2*(U[0]-U[1])*p
            two=2*(U[0]*p+TAIL2*axis*xh[i]+sum(t*v for t,v in zip(U[1:],diag[i][1:])))
            dp[i]=min(dp[i],high(one),high(two))
            if dm[i]>dp[i]: return 'square'
        yh=[4*L*(2+L*x) for x in pair_sum([cubemax[i]+U[0]*dp[i] for i in EIG])]
        for i in EIG:
            if any(1-a[i]<alpha*xl[i]/2-c*yh[i] for alpha,c in PAIRS):
                return 'moment'

    # The mean bounds are needed only on boxes consistent with the tests.
    if sum(a)<R('1.44') or sum(b)>R('1.95'):
        return None
    # Matrix compression lower eigenvalues.
    normD=2*(sum(x*x for x in U)+TAIL2*axis**2)
    X=[4*lo*(x+max(0,sum(dm)-normD)) for x in pair_sum(sqmin)]
    Y=[4*L*(2+L*(x+U[0]*sum(dp))) for x in pair_sum(cubemax)]
    dynamic=TAIL2*axis**2
    for n in MODES:
        h=11 if n==1 else 7*n
        w=min(diff(X[i],Y[i],h,n) for i in EIG)
        if w>U[n-1]: return 'compression'
        dynamic+=(U[n-1]-w)**2
    dynamic*=R(4,3)
    angular=sum((b[j]-a[i])**2 for i in EIG for j in EIG if j>i)/3
    if dynamic>bcap**2 or dynamic+angular>zcap**2:
        return None
    # Scalar response: bootstrap V in the proposed bad case lambda M >= Q.
    xl=[4*lo*x for x in pair_sum([sqmin[i]+dm[i] for i in EIG])]
    m=sum(a)/3
    rn=[]
    for n in MODES:
        h=10 if n==1 else 7*n
        rn.append(low(sum(max(first[i] if n==1 else R(0),diff(xl[i],yh[i],h,n))
                           for i in EIG)/3))
    V=R(0)
    for iteration in range(3):
        xx=8*(Q*m+lo*V)
        yy=8*L*(1+Q*m*m+R('.16')*L*V)
        out=sum(2*rn[n-1]*diff(xx,yy,10 if n==1 else 7*n,n) for n in MODES)
        V=max(V,low(out))
    rhs=R('.596')*Q*m-R('.056')*L*(1+Q*m*m)+(R('.596')-R('.056')*L*R('.16'))*lo*V
    if 1-Q/L>=rhs:
        return None
    return 'valid'


def proof(sx):
    L,Rg,z,b,Q=map(R,
        ('1.8875','1.9','.51','.205','2.30') if sx else
        ('1.875','1.8875','.50','.20','2.27'))
    stack=[((L,R(0),R(0),R(0)),(Rg,R(1),R(1),R(1)),0)]
    counts=Counter()
    depth=0
    while stack:
        lo,hi,k=stack.pop()
        lower=(lo[0],)+tuple(max(lo[1:i+1]) for i in (1,2,3))
        upper=(hi[0],)+tuple(min(hi[i:]) for i in (1,2,3))
        if any(x>y for x,y in zip(lower,upper)): continue
        code=test(lower,upper,z,b,Q)
        if code:
            counts[code]+=1
            depth=max(depth,k)
            continue
        w=[(27 if i==0 else 20)*(v-u) for i,(u,v) in enumerate(zip(lower,upper))]
        i=w.index(max(w))
        mid=(lower[i]+upper[i])/2
        assert lower[i]<mid<upper[i] and k<55,(lower,upper,k)
        left=upper[:i]+(mid,)+upper[i+1:]
        right=lower[:i]+(mid,)+lower[i+1:]
        stack.extend([(lower,left,k+1),(right,upper,k+1)])
    print('SX' if sx else 'SP', 'complete, terminal counts', dict(counts),'maximum depth',depth,flush=True)


if __name__=='__main__':
    constants()
    proof(True)
    proof(False)
    print("Independent spectral checks passed.")
