"""Rational entropy certificate for the 8.20 extension. Requires verify_eight_twenty.py.
All decisions use integers or fractions. Run with assertions enabled.
"""
from pathlib import Path
from functools import lru_cache
import sys
if not __debug__:
    raise RuntimeError("Assertions required.")
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from verify_eight_twenty import (R,g0,g1,lo,L,alpha,gamma,eps,mu1,cap,z0,
    sqrt_up,up7,down7,up,c2,envelopes,local_table,localcoeff,log_box)

theta=R('.26')
N=120
cut=R('2.15')
slope=R('.379')
u=2/L
ph=(R('.435')+u)/R('1.393')
K=(u/R('1.393'))**2
twothirds=sqrt_up(R(2,3))
sqrt3=sqrt_up(3)
limit=R('.30')
low=R('.14')
dmax=R('.64')
iminmax=R('.064')
p0,r0,s0,u0=map(R,('.055','.028','.068','.025'))
B,C=u0*r0/2,p0*s0/2
K0,J0=u0*u0*r0/6,p0*p0*s0/6
d0=p0-p0*p0/2
P,Q=(1-p0)*B-K0,(1-p0)*C+J0
D=d0*(R(1,2)-d0)
A=(1-2*d0)*P+2*d0*Q
L0=sqrt_up(p0**4/2+max(R(0),p0*p0/2-A)**2)
C0=p0*(C-B)-K0-J0-(1-p0)*(B*r0+C*s0)/3+(K0*r0-J0*s0)/4-P**2-Q**2

def setup():
    assert (g0,g1,alpha,gamma,eps,mu1,z0)==tuple(map(R,('2.045','2.05','1.11210','.00114','.00046',1-R('.190')*L,'.123')))
    assert limit**3>8*gamma*(sqrt3+5*limit/2)
    assert 0<low<limit and r0+s0<=low and p0+u0<=1 and 2*limit*(p0+u0)<1
    assert D>0 and 2*D*low>L0 and D*low*low+C0>L0*low
    assert 2*(p0*sqrt3*limit+B)/(3*g0)<R('.011')
    assert sqrt3<R('1.733') and theta*g1*limit<1
    assert (1+limit)/g0<dmax
    assert 8*gamma*(dmax+1+4*(dmax-R('.5'))**2)<lo*iminmax**2
    assert cut/L*R('1.25')>R('.62')
    assert cut/L*9*(1+R('1.20')/3)>5*(1+R('1.20')/5)
    assert c2(R('1.70'))>=slope

@lru_cache(None)
def trace(x0,x,l,h):
    if x0==0:
        assert x==low
        return 0,0,0,0,sqrt3*x,x,0
    t0,t1=l*x0,h*x
    radius=twothirds*sqrt_up(x*x-t0*t0/3)
    top=up7(t0/3+radius) if t0>x else x
    bot=max(0,down7(t0/3-radius))
    em=down7(2*(d0*t0+P-Q)/(3*g1))
    ep=up7(2*(p0*sqrt3*x+B)/(3*g0))
    assert 0<em<ep<R('.011')
    shift=up7(2*twothirds*(p0*x+B)/g0)
    return shift,em,ep,t0,t1,top,bot

@lru_cache(None)
def eta(x0,x,i0):
    if x0==0:return gamma
    Z=max(0,(i0-x*x/lo)*g0/dmax)
    loss=Z**3/(3*s0*s0) if Z<=s0 else Z-2*s0/3
    return up7(gamma-(D*x0*x0-L0*x0+C0)-(R(1,2)-x*(p0+u0))*p0**2*loss)

@lru_cache(None)
def binary(c0):
    qh=(R('.435')+c0*u)/R('1.393')
    assert 0<c0<1 and 0<qh<ph<1
    return ph*log_box(ph/qh)[0]+(1-ph)*log_box((1-ph)/(1-qh))[0]

@lru_cache(None)
def group(j0,j1):
    G0=tables[j0][0]
    G1=gamma*j1/N
    _,_,y,h,a,v=tables[j1-1]
    return G0,G1,max(row[1] for row in tables[j0:j1]),y,h,a,v,sqrt_up(G1/R('1.80'))

def test(box):
    (x0,x),(l,h1),(i0,i1),(j0,j1)=box
    gap=eta(x0,x,i0)
    g,G,coef,y,h,a,v,correction=group(j0,j1)
    if gap<g or i1<x0*x0/L:return True
    shift,emin,emax,t0,t1,top,bot=trace(x0,x,l,h1)
    y=up7(min(y,max(cut,L*((1+t1/3)/g0-emin+correction))))
    z=up7(sqrt_up(coef*(gap-g))+shift)
    m=down7(R('.5423')-h-twothirds*z)
    b=up7(min((1+top)/g0,R('.5431')+h+emax+twothirds*z))
    d=up7(min(b,R('.416')+(h+twothirds*z)*sqrt_up(R(25,6))+emax))
    assert 0<d<=b<=1 and cut<=y<=cap
    I=up7(sqrt_up(8*gamma*(b+2*(R('.5')+2*max(0,d-R('.5'))**2))/lo))
    if I<i0:return True
    I=min(i1,I)
    den=1+theta*lo*i0
    k=up7(theta*L*(b/den+d/(2*den*den)))
    if not (0<k<=1 and m-k*top/g0>0):return False
    extra=down7(theta*lo**2*(1-k)*max(0,i0**2-top*x*x/g0**3)/2)
    A0=up7(1+theta**2*L-2*theta*lo*(m-k*top/g0))
    mean=down7(y/L-correction+emin)
    m2=down7(3*mean-2/g0-min(sqrt_up(2+k*k)*x,t1-(1-k)*bot)/g0)
    assert m2>0
    A=up7(1+theta**2*L-2*theta*lo*max(m-k*top/g0,m2))
    assert 0<A<=A0
    tr=theta*L*I/(1+theta*L*I)
    op=theta*g1*d*top/(1+theta*g1*top)
    small=theta*bot*bot/(1+theta*g1*x)
    e=up7(min(theta*g1*sqrt_up(d)*x,tr)/3)
    if min(op,tr)<small:return True
    S=up7(twothirds*(min(op,tr)-small))
    t=max(0,e-emin)
    V=down7(v-L*t)
    if V<R('1.25'):return False
    c,delta,prob=localcoeff(V,a,h)
    assert 1-R('.4')*y*t>0
    Y=up7(y/(1-R('.4')*y*t))
    if R('.035')+R('.145')*Y/lo>R('.36')**2:return False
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
    smallbranch=up7((R('.5')+Y*(R('.91')*p+R('.311')*q)/4+fourth+tail)/f0)
    if smallbranch>R('.80'):return False
    lowmargin=binary(R('.80'))-gamma-x*x*A0/4+extra
    c0=up7((c*Y-delta+third+fourth+tail)/f)
    if c0>=1:return False
    H=binary(c0)
    loss=max(0,x*x*6*theta*lo/(4*L)-4*K*(1-c0)*slope)**2/(8*K*slope*slope)
    assert cut<=y and c0>slope*(y-cut)
    low_y=H-gamma+extra-x*x*A0/4+4*K*(1-c0)*slope*(y-cut)+2*K*slope*slope*(y-cut)**2
    margin=H-gamma+extra-x*x*A/4-loss
    if min(lowmargin,low_y,margin)<=R('.00001'):return False
    return z,V,k,lowmargin,low_y,margin,loss,c0

def main():
    global tables,cubic
    setup()
    tables=local_table(N)
    cubic=envelopes()
    stack=[]
    for x0,x in [(R(0),low),(low,limit)]:
        box=((x0,x),(R(1),R('1.733')),(R(0),iminmax),(0,N))
        stack.append((box,0))
    counts=[0,0,0]
    maxima=[0]*8
    depth=0
    while stack:
        box,level=stack.pop()
        depth=max(level,depth)
        result=test(box)
        if result is True:
            counts[0]+=1
        elif result is False:
            a,b,c,d=box
            weights=[(v-u)*factor for (u,v),factor in zip(box,(600,12,200,1))]
            if a[0]==0:weights[0]=weights[1]=0
            if d[1]-d[0]==1:weights[3]=0
            i=weights.index(max(weights))
            left,right=box[i]
            middle=(left+right)//2 if i==3 else (left+right)/2
            assert level<38 and left<middle<right,box
            for interval in ((middle,right),(left,middle)):
                stack.append((box[:i]+(interval,)+box[i+1:],level+1))
            counts[1]+=1
        else:
            counts[2]+=1
            z,V,k,l,y,m,loss,c=result
            args=[z,-V,k,-l,-y,-m,loss,c]
            if counts[2]==1 or args[5]>maxima[5]:winning=box
            maxima=[max(u,v) for u,v in zip(maxima,args)] if counts[2]>1 else args
        if sum(counts)%20000==0:print('Progress',counts,box[0],flush=True)
    print('Empty, split and verified boxes, maximum depth',counts,depth)
    print('Bounds in 1e-9 for z, V, k, low angular, low response, margin, loss, c',
          *[s*up(v*10**9) for s,v in zip((1,-1,1,-1,-1,-1,1,1),maxima)])
    print('Least margin cell',winning)
    assert counts[0]+counts[2]==counts[1]+2 and maxima[5]<-R('.00001')
    print('All entropy checks passed.')
if __name__=='__main__':main()
