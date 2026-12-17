#!/usr/bin/env python3
# A170, Section 6. Enclose all 1,540 signed loop grid points with integer arithmetic.
"""Exact integer verifier for the signed loop certificate. Python >= 3.9, stdlib."""
from math import isqrt
from pathlib import Path
if not __debug__: raise RuntimeError("assertions required")
B=10**12
B2=B*B
B3=B2*B
half=B//2
G=1791  # target .1791
n=54
def up(a,b): return -((-a)//b)
def root(x):
    assert x>=0
    return isqrt(B*x)+1
def squarelo(x,y): return max(x,-y,0)**2
def squarehi(x,y): return max(abs(x),abs(y))**2
def W1base(s,S): # max t(2/3-t)
    if 3*s<=B<=3*S:return up(B,9)
    return up(max(s*(2*B-3*s),S*(2*B-3*S)),3*B)
def minimum(s):
    if 3*s<=B:return s*s//B
    return s-up(2*B2+(3*s-B)*root(up(3*s-B,2)),9*B)
def stats(x,X,y,Y):
    b=B-x; c=B-X
    s=(x*x*B+b*b*y)//B2
    S=up(X*X*B+c*c*Y,B2)
    m=(x**3*B2+b**3*max(y*y,(3*y-B)*B//2))//(B2*B2)
    M=up(X**3*B2+c**3*Y*root(Y),B2*B2)
    v=min(up(27*B,256),up(Y*root(Y)-y*y,B))
    e=max(0,m-up(S*S,B),X*c*(x*B-b*Y)**2//(B3*B2))
    E=min(M-s*s//B,up(x*b*(X*B-c*y)**2,B3*B2)+up(b**3*v,B3))
    H=up(b**3*(2*B-3*b),3*B3)
    a=8*B-6*b
    r=2*B+3*b
    if 2*r*y<=a*B<=2*r*Y:
        W=H+up(b**3*a*a,12*r*B3)
    else:
        W=H+up(b**3*max(a*B*y-r*y*y,a*B*Y-r*Y*Y),3*B2*B2*B)
    return s,S,m,M,e,E,W,H,v
def minor(z,s,S,m,M,e,E,W,X):
    if m>M or e>E or W<0:return True
    a,p,q,L,L2,M2,c,goal=z
    w=root(W)
    T=up(2*S,3)-m+up((2*X-B)**3,3*X*B)
    Q=min(M2*W,L2*M,up(231*L2*S,1000))
    base=up(a*a*S*S,B)+up(729*Q+271*L2*M,1000)
    cross0=up(2*a*p*707107*E,10**6)
    cross1=up(2*a*(p+q)*S*w,B)
    pos,neg=p*w,-q*w
    def f(j):
        return (base+up(3*squarehi(a*s-c+j,a*S-c+j),2*B),
                squarelo(a*m+(s if j>0 else S)*j//B,
                         a*M+up((S if j>0 else s)*j,B)), M2*T*B-j*j)
    P=f(pos);N=f(neg)
    for g in (25,40,70,160,640):
        R=10*S+g*E
        def h(h0,h1,h2):
            return h0-14640*h1//(1000*R)+up(14640*h2,1000*B*g)
        hp=h(*P);hn=h(*N)
        if hp+cross0<=goal and hn+cross0<=goal:return True
        if hp+cross1<=goal and hn<=goal:return True
        if 2*hp+cross1+cross0<=2*goal and 2*hn+cross0<=2*goal:return True
    return False
def small(z,s,S,u,U):
    phi=lambda a:a*(half-a)
    e=u*min(phi(s),phi(S))//B2
    E=up(U*phi(min(S,max(s,B//4))),B2)
    m=max(s*s//B+e,minimum(s))
    M=up(S*S,B)+E
    e=max(e,m-up(S*S,B))
    W=W1base(s,S)-4*e//3
    return minor(z,s,S,m,M,e,E,W,half)
def medium(z,x,X,y,Y):
    s,S,m,M,e,E,W,H,v=stats(x,X,y,Y)
    U=W1base(s,S)+up((2*X-B)**3,3*B2)
    for k in (1,4,16):
        for i in range(k):
            a=m+(M-m)*i//k
            b=m+(M-m)*(i+1)//k
            t=max(e,a-up(S*S,B));T=min(E,b-s*s//B)
            if not minor(z,s,S,a,b,t,T,min(W,U-2*t*B//(3*X)),X):break
        else:return True
    return False
def peak(Z,C,v): # max Zu-(C/100)u^2 on 0<=u<=v, all but C scaled
    if Z<=0 or v<=0:return 0
    if 50*Z<=C*v:return up(25*Z*Z,C*B)
    return up(v*(100*Z-C*v),100*B)
def giant(z,x,X,y,Y):
    s,S,m,M,e,E,W,H,v=stats(x,X,y,Y)
    a,p,q,L,L2,M2,c,goal=z
    b=B-x;db=B-X
    h=root(H);t=root(up(b**3*Y*(2*B2-3*b*Y),3*B3*B2))
    U=up(b**3*root(b)*v,B2*B2)
    al=x-up(b*Y,B);ah=X-db*y//B
    R=up(2*ah*root(up(h*U,B)),B)+U
    row=up(325*X*b*root(up(2*X*X-4*db*db,B)),1000*B2)
    Q=min(M2*W,L2*M,up(231*L2*S,1000))
    base=up(a*a*S*S,B)+Q+L2*(row+up(271*b**3*Y*root(Y),1000*B2*B2))+up(2*a*L*R,B)
    r1=707106781186;r2=r1+1 # 1/sqrt(2)
    pl,ph=p*r1,p*r2
    ql,qh=q*r1,q*r2
    def f(j):
        lo=a*s-c+j-q*t;hi=a*S-c+j+p*t
        V=base+up(3*squarehi(lo,hi),2*B)+up(2*a*j*(al if j<0 else ah)**2,B2)
        muj=a*x+j*B//(x if j<0 else X)
        Muj=a*X+up(j*B,(X if j<0 else x))
        F2=squarelo(a*x*x//B+j,up(a*X*X,B)+j)
        return V,muj,Muj,F2
    A=f(-q*h);C=f(p*h)
    for signed in [False,True]:
        if signed and A[1]<0:break
        for eps in ([12,20,32,45,62,75] if not signed else [10,20,40,80,160,300,600,1600,10000]):
            # eps in hundredths
            u=150 if signed else 150-2*eps
            B0=up(25*X*L2+eps*(p*p*B if signed else X*L2),100)+up(u*p*q*B,200)
            def good(V,mu,Mu,F2):
                Tlo=4*mu+u*(pl-qh)//100
                Thi=4*Mu+up(u*(ph-ql),100)
                G0=B0+max(peak(Thi,400+(2*eps if signed else 0),ph),peak(-Tlo,400,qh))
                C0=up(20265*X*X*G0,100000*B2)
                C1=(5*10**8*eps-3*20265*16500)*F2//(3*10**8*eps*B)
                return V+C0-C1+up((p+q)**2*h*h,24*B)<=goal
            if good(*A) and good(*C):return True
    return False
def check(z,fn,a,b,weight):
    stack=[(a,b,0,B,0)]
    count=depth=0
    while stack:
        x,X,y,Y,j=stack.pop()
        if fn(z,x,X,y,Y):
            count+=1;depth=max(depth,j);continue
        if j>=70:
            print('FAIL',fn.__name__,z[:3],x,X,y,Y,j,count,flush=True);return 0,0
        if weight*(X-x)>=Y-y:
            m=(x+X)//2
            stack.extend([(x,m,y,Y,j+1),(m,X,y,Y,j+1)])
        else:
            m=(y+Y)//2
            stack.extend([(x,X,y,m,j+1),(x,X,m,Y,j+1)])
    return count,depth
def run():
    centers=[list(map(int,x.split())) for x in Path(__file__).with_name('signed_loop_centers.txt').read_text().splitlines()]
    grand=[];counts=[]
    assert len(centers)==n+1
    for fn,a,b,w in [(small,0,half,10),(medium,half,72*B//100,8),(giant,72*B//100,B,15)]:
        total=depth=0
        for i,row in enumerate(centers):
            assert len(row)==n+1-i
            for p,ct in enumerate(row):
                q=n-i-p
                L2=p*p+q*q
                goal=G*(i*i+L2)*B//10000
                L=isqrt(L2*B2)+1 # scaled
                z=i,p,q,L,L2,max(p*p,q*q),ct*n*B//1000,goal
                k,r=check(z,fn,a,b,w)
                total+=k;depth=max(depth,r)
                grand.append(bool(k))
        counts.append((total,depth))
        print(fn.__name__,total,depth,flush=True)
    assert all(grand) and counts==[(82760,15),(109805,17),(45145,11)]
if __name__=='__main__':run()
