#!/usr/bin/env python3
"""Integer inequalities for a uniform scalar thermal curvature bound.
Python 3.9 or later with assertions enabled. No external dependencies.
"""
from math import isqrt
if not __debug__: raise RuntimeError('Run without -O.')
D=10**10
CENTER=420*D//1000
GOAL=292*D//1000
def ceil(a,b): return -((-a)//b)
def root(x): return isqrt(x*D)+1
def square(x): return x*x//D
def small(a,b):
    h=max(abs(a-CENTER),abs(b-CENTER))
    x=max(a,min(b,D//3))
    G=ceil(x*(2*D-3*x),3*D)+1
    A=GOAL-ceil(2*b*b+3*h*h,2*D)
    B=ceil(3*h*root(G),2*D)
    C=GOAL-ceil(2229*D*G+271*b*b,1000*D)
    if min(A,C)<0 or A*C<B*B: return False
    x=max(a,min(b,D//4))
    s=x*(D//2-x)
    t=min(a*(D//2-a),b*(D//2-b))
    B+=ceil(708*s,1000*D)
    C+=2701*t//(1000*D)
    return min(A,C)>=0 and A*C>=B*B

def large(x,X,y,Y):
    b=D-x
    s=(x*x*D+b*b*y)//D**2
    S=ceil(X*X*D+(D-X)**2*Y,D**2)
    h=max(abs(s-CENTER),abs(S-CENTER))
    H0=ceil(b**3*(2*D-3*b),3*D**3)
    r=8*D-6*b
    t=3*b+2*D
    z=max(y,min(Y,r*D//(2*t)))
    H1=ceil(b**3*z*(r*D-t*z),3*D**5)+1
    Q=H0+H1
    S3=ceil(X**3*D**2+(D-X)**3*Y*root(Y),D**4)
    sigma=S3-square(s)
    assert sigma>=0
    A=GOAL-ceil(2*S*S+3*h*h,2*D)
    B=ceil(3*h*root(Q),2*D)+ceil(708*sigma,1000)
    C=GOAL-ceil(2229*Q+271*S3,1000)
    P=square(x)
    R=root(H0)
    boundary=A*R*R-2*B*P*R+C*P*P
    delta=B*P-A*R
    if boundary<0 or C<0: return False
    if delta<0 and A*C<B*B: return False
    shifted=1000*D*A+1464*P*P
    return shifted>=0 and shifted*boundary>=1000*D*max(0,delta)**2

def check():
    stack=[(0,D//2,0)]
    count=depth=0
    while stack:
        a,b,j=stack.pop()
        if small(a,b):
            count+=1;depth=max(depth,j);continue
        mid=(a+b)//2
        assert a<mid<b,(a,b,j,count)
        stack.extend([(a,mid,j+1),(mid,b,j+1)])
    print('Small cases',count,depth,flush=True)
    stack=[(D//2,D,0,D,0)]
    count=depth=0
    while stack:
        a,b,c,d,j=stack.pop()
        if large(a,b,c,d):
            count+=1;depth=max(depth,j);continue
        if 8*(b-a)>=d-c:
            mid=(a+b)//2
            assert a<mid<b,(a,b,c,d,j,count)
            stack.extend([(a,mid,c,d,j+1),(mid,b,c,d,j+1)])
        else:
            mid=(c+d)//2
            assert c<mid<d,(a,b,c,d,j,count)
            stack.extend([(a,b,c,mid,j+1),(a,b,mid,d,j+1)])
    print('Large cases',count,depth,flush=True)
if __name__=='__main__':
    check()
