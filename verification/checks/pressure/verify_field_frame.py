"""Integer Schur bounds for the thermal and forward angular kernels.
Python 3.10+, no packages. All roots and powers rounded outwards.
"""
from math import isqrt,lcm
from fractions import Fraction as R

if not __debug__:
    raise RuntimeError('Assertions required.')
n=512
d=2*n
S=2**44
M=128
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


def pointwise():
    A=[[0]*n for i in range(n)]
    two=[None]+[power_table(R(2*q,M)) for q in range(1,M+1)]
    m=power_table(R(1,2))
    def cell(i,j):
        X,Y=i+1,j+1
        if i==0:
            cx=cy=0
        else:
            val=3*j*(d-j)-i*d
            cx=4*i*i*S*val//(3*d*d*j*(d-j))
            cy=4*i*S*val//(3*d*d*(d-i))
        def evaluate(a,b):
            # Tangency at D=a/M and E=b/M.
            h=two[a][X if 2*a>M else i]
            k=two[b][Y if 2*b>M else j]
            u=up((d-i-j)*h*k,2*d*S)
            v=up((Y-i)*two[a][i]*m[Y],d*S)
            return u,v
        a=b=M
        if cx and cy:
            # This proposes a tangent. Any parameters in [1,M] are valid.
            for _ in range(12):
                u,v=evaluate(a,b)
                A=max(1,min(M,up(i*(u+v)*M,d*cx)))
                B=max(1,min(M,up(j*u*M,d*cy)))
                if (a,b)==(A,B): break
                a,b=A,B
        u,v=evaluate(a,b)
        x=max(-i*(u+v),up(X*(u+v)*(M-a),a)-d*cx)
        y=max(-j*u,up(Y*u*(M-b),b)-d*cy)
        return u+v+up(4*X*S+x+y,d)
    for i in range(n):
        for j in range(i,n):
            A[i][j]=A[j][i]=cell(i,j)
    assert min(map(min,A))>=0
    bound=schur(A)
    print("Pointwise upper, 1e-8",int(bound*10**8),flush=True)
    assert bound<R('1.026')
    return bound


def h_table(coeff):
    mul=lcm(*range(1,16,2))
    terms=[(2*j+1,v*(mul//(2*j+1))) for j,v in enumerate(coeff)]
    def H(i):
        r=DEN-2*i
        return S*sum(w*(DEN**15-r**j*DEN**(15-j)) for j,w in terms)//(2000*mul*DEN**15)
    return [H(i) for i in range(DEN+1)]


def forward(extended=False):
    assert R('.409')**2>R(1,6)
    if extended:
        coeff=(429,235,171,85,50,26,10,4)
        h,z,r,m,D,T=map(R,('.0341','.037','.0493','.4257','.69','.856'))
        err=417
    else:
        coeff=(431,236,171,85,49,25,10,4)
        h,z,r,m,D,T=map(R,('.029','.035','.0434','.4272','.68','.85'))
        err=363
    assert h+z*R('.409')<r
    assert h+z*R('.409')/2<R(err,10000)
    assert 1-D+R('.0192')*D+r*R('2.042')<m
    assert R('2.042')**2>R(25,6)
    H=h_table(coeff)
    A=[[0]*n for i in range(n)]
    p=power_table(2*D)
    m=power_table(R(1,2))
    def plus(i,j):
        return 1+H[min(DEN,up(i*DEN,j))]
    def minus(i,j):
        return H[max(0,i*DEN//j)]
    def cell(i,j):
        X,Y=i+1,j+1
        K1=up((d-i-j)*p[X+Y],2*d)+up((Y-i)*p[i]*m[Y],d*S)
        # (s_lower*d, s_upper*d, upper integral times S)
        W=((i,X,plus(1,1)),(j,Y,plus(X,max(1,j))),
           (d-Y,d-j,plus(X,d-Y)),
           (d-X,d-i,plus(Y,d-X)-minus(j-X,d-i)))
        # Jensen over all marks and the full relative-position interval.
        GM=S
        AM=0
        for index,(s,t,z) in enumerate(W):
            if index==0:
                f=min(S,z+up(err*S,10000))
            elif i:
                f=min(S,up(t*z,i)+up(err*(1+isqrt(S*S*t//i)),10000))
            else:
                f=S
            GM=up(GM*pow_small(f,s),S)
            AM+=t*t*z+up(err*(1+isqrt(S*S*X*t**3)),10000)
        K2=min(up(4*X*GM,d),up(2*AM,d*d),up(4*X*S,d))
        return K1+K2
    for i in range(n):
        for j in range(i,n):
            A[i][j]=A[j][i]=cell(i,j)
    assert min(map(min,A))>=0
    bound=schur(A)
    print("Forward upper, 1e-8",int(bound*10**8),flush=True)
    assert bound<T
    return bound


if __name__=='__main__':
    pointwise()
    forward()
