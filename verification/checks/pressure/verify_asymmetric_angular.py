"""Asymmetric angular bounds for P008.
Adapted from the supporting verify_field_frame.py. No local imports.
Python 3.10+, no packages. All roots and powers rounded outwards.
"""
from math import isqrt,lcm
from fractions import Fraction as R

if not __debug__:
    raise RuntimeError('Assertions required.')
n=512
d=2*n
S=2**44
DEN=16384
assert d==1024


def up(a,b=1):
    return -((-a)//b)


def root(a):
    return 1+isqrt(a*S)


def power_table(v):
    w=up(v*S)
    for _ in range(10):
        w=root(w)
    tab=[S]
    for i in range(d):
        tab.append(up(w*tab[-1],S))
    return tab


def pow_small(v,j):
    """v is scaled by S, exponent j/2048, v in [0,S]."""
    if v==S: return S
    for _ in range(11):
        v=root(v)
    z=S
    while j:
        if j&1:
            z=up(v*z,S)
        j>>=1
        v=up(v*v,S)
    return min(z,S)


def schur(A):
    # p is any positive vector. The final comparison uses the exact ratios.
    p=[S]*n
    for _ in range(8):
        p=[up(sum(t*v for t,v in zip(row,p)),n*S) for row in A]
    assert min(p)>0
    coeff=max(R(sum(t*v for t,v in zip(row,p)),n*S*w) for row,w in zip(A,p))
    return R(up(coeff*10**8),10**8)


def pointwise(positive):
    # Four endpoints and three tangency points in thousandths.
    endpoints,tangent=([0,400,750,1000],[390,570,830]) if positive else ([0,80,200,1000],[58,110,330])
    c=d//2
    maxima=[]
    m=power_table(R(1,2))
    def check(lag,p):
        two=power_table(R(2*p,1000))
        tail=power_table(R(p*(2000-p),1000000))
        A=[[0]*n for i in range(n)]
        def cell(i,j):
            X,Y=i+1,j+1
            if i==0:
                cx=cy=0
            else:
                val=3*j*(d-j)-i*d
                cx=4*i*i*S*val//(3*d*d*j*(d-j))
                cy=4*i*S*val//(3*d*d*(d-i))
            # Negative side uses an exact square difference at c/d=1/2.
            rx=max(abs(d-2*i-c),abs(d-2*X-c))
            ry=max(abs(d-2*j-c),abs(d-2*Y-c))
            delta=S*(d-i-j) if positive else up(S*rx*ry,4*c)
            u=up(delta*two[X+Y if 2*p>1000 else i+j],2*d*S)
            v=up((Y-i)*two[i]*m[Y]*tail[(d-Y)//2],d*S*S)
            # Coefficients x+y and x+(1-y)*(1-p)/(2-p) in tangent.
            h,k=(i,j) if lag<=p else (X,Y)
            a,b=(i,d-Y) if lag<=p else (X,d-j)
            U=up((lag-p)*(h+k)*u,d*p)
            V=up((lag-p)*(a*(2000-p)+b*(1000-p))*v,d*p*(2000-p))
            return 4*X*S//d-(cx+cy)*lag//1000+u+v+U+V
        for i in range(n):
            for j in range(i,n):
                A[i][j]=A[j][i]=cell(i,j)
        assert min(map(min,A))>=0
        return schur(A)
    for idx,p in enumerate(tangent):
        for lag in endpoints[idx:idx+2]:
            maxima.append(check(lag,p))
    bound=max(maxima)
    print("Positive side" if positive else "Negative side","1e-8",[int(v*10**8) for v in maxima],flush=True)
    assert bound<(R('.958') if positive else R('.831'))
    return bound

def h_table():
    coeff=(431,236,171,85,49,25,10,4)
    mul=lcm(*range(1,16,2))
    terms=[(2*j+1,v*(mul//(2*j+1))) for j,v in enumerate(coeff)]
    def H(i):
        r=DEN-2*i
        return S*sum(w*(DEN**15-r**j*DEN**(15-j)) for j,w in terms)//(2000*mul*DEN**15)
    return [H(i) for i in range(DEN+1)]


def lower_table(z):
    # Scale S, base z in (0,2], exponent i/d.
    v=(z*S)//1
    for _ in range(10):
        v=isqrt(v*S)
    tbl=[S]
    for _ in range(d):
        tbl.append(tbl[-1]*v//S)
    return tbl

def forward(de,ep,lim):
    # de in units 1/100, ep in units 1/10000, lim in units 1/1000.
    assert R('.409')**2>R(1,6)
    assert R('.0290')+R('.035')*R('.409')<R('.0434')
    assert R('.0290')+R('.035')*R('.409')/2<R('.0363')
    assert R('.32')+R('.0192')*R('.68')+R('.0434')*R('2.042')<R('.4272')
    assert R('2.042')**2>R(25,6)
    H=h_table()
    A=[[0]*n for i in range(n)]
    assert 50<=de<=100
    p=power_table(R(2*de,100))
    m=power_table(R(1,2))
    nested=power_table(R(de*(200-de),10000))
    nested_low=lower_table(R(5,9))
    thirds=lower_table(R(2,3))
    b=lower_table(R(2))
    bm=lower_table(R(1,2))
    def plus(i,j):
        return 1+H[min(DEN,up(i*DEN,j))]
    def minus(i,j):
        return H[max(0,i*DEN//j)]
    def cell(i,j):
        X,Y=i+1,j+1
        K1=up((d-i-j)*p[X+Y],2*d)+up((Y-i)*p[i]*m[Y]*nested[(d-Y)//2],d*S*S)
        # (s_lower*d, s_upper*d, upper integral times S)
        W=((i,X,plus(1,1)),(j,Y,plus(X,max(1,j))),
           (d-Y,d-j,plus(X,d-Y)),
           (d-X,d-i,plus(Y,d-X)-minus(j-X,d-i)))
        # Jensen over all marks and the full relative-position interval.
        GM=S
        AM=0
        for index,(s,t,z) in enumerate(W):
            if index==0:
                f=min(S,z+up(ep*S,10000))
            elif i:
                f=min(S,up(t*z,i)+up(ep*(1+isqrt(S*S*t//i)),10000))
            else:
                f=S
            GM=up(GM*pow_small(f,s),S)
            AM+=t*t*z+up(ep*(1+isqrt(S*S*X*t**3)),10000)
        K2=min(up(4*X*GM,d),up(2*AM,d*d),up(4*X*S,d))
        # Lower kernels at defect trace parameters 0, 1, 3/2.
        a=d-X-Y
        g=max(0,j-X)
        q0=4*i*S//d
        q1=(a*thirds[X+Y]//2+g*thirds[X]*bm[Y]*nested_low[(d-j+1)//2]//(S*S)+2*i*S//3)//d
        q2=(a*b[i+j]//2+g*b[i]*bm[Y]//S)//d
        return (K1+K2,q0,q1,q2)
    for i in range(n):
        for j in range(i,n):
            A[i][j]=A[j][i]=cell(i,j)
    v=[]
    for k in range(4):
        sq=[[max(0,j[0]-(j[k] if k else 0)) for j in row] for row in A]
        v.append(int(schur(sq)*10**8))
    print(de,ep,"Schur upper bounds, units 1e-8",v,flush=True)
    print("Combined upper, units 1e-8",max(v[0],39900000+max(v[1:])),flush=True)
    assert max(v[0],39900000+max(v[1:]))<lim*100000

if __name__=='__main__':
    pointwise(True)
    pointwise(False)
    for de,ep,lim in ((68,363,845),(69,417,854),(72,475,868),(75,600,889),(80,800,923)):
        forward(de,ep,lim)

rows=[
    # 100 beta, 1000 c, 1000 absolute moment bound, 1000 t, 1e6 entropy lower
    (765,837,845,167,7828),
    (770,843,845,158,7015),
    (770,821,854,173,8802),
    (775,820,868,165,8286),
    (780,815,868,166,8425),
    (780,820,889,154,7614),
    (790,800,889,163,8702),
    (800,800,923,146,7587),
]
def log_lower(x):
    assert abs(x)<R(1,2)
    # log(1+x), order twenty, a lower bound for either sign.
    return sum((-1)**(j+1)*x**j/j for j in range(1,21))-abs(x)**21/(21*(1-abs(x)))

def entropy(beta,c,H,t):
    B,b,d=R(".958"),R(".831"),R(".399")
    assert beta>0 and 0<=c<1 and 0<t and d<=H<=B
    u=32/(beta*beta)
    r=c*u
    def f(y):
        return log_lower(t*(y-r))
    e=min((B*f(d)-d*f(B))/(B-d),(b*f(-d)-d*f(-b))/(b-d))
    up_slope=(f(B)-e)/B
    down_slope=(e-f(-b))/b
    assert down_slope>=up_slope>0
    for y in (-b,-d,d,B):
        assert f(y)>=e+(down_slope+up_slope)*y/2-(down_slope-up_slope)*max(d,abs(y))/2
    return e+(down_slope+up_slope)*u/2-(down_slope-up_slope)*H/2

if __name__=='__main__':
    for beta,c,H,t,low in rows:
        v=entropy(R(beta,100),R(c,1000),R(H,1000),R(t,1000))
        print("Entropy lower, units 1e-6",beta,c,H,t,int(v*10**6))
        assert v*10**6>low

def binary_lower(beta,c):
    B,b=R('.958'),R('.831')
    u=32/(beta*beta)
    p,q=(b+u)/(B+b),(b+c*u)/(B+b)
    assert 0<q<p<1
    return p*log_lower((p-q)/q)+(1-p)*log_lower((q-p)/(1-q))

if __name__=='__main__':
    for beta,c,low,upper in ((740,838,7603,3714),(750,812,9372,4646),(755,825,7885,5590),
                         (760,833,6957,6225),(765,837,6411,6220),(770,821,7414,7170)):
        bound=10**6*binary_lower(R(beta,100),R(c,1000))
        lower=int(bound)
        print("Support alone, units 1e-6",beta,c,lower,upper)
        assert bound>low>upper
