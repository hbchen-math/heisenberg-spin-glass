"""Rational upper bound on the static angular quadratic form at fixed mean."""
from fractions import Fraction as F
from math import factorial as fact, comb, isqrt, lcm
if not __debug__: raise ValueError("Keep assertions enabled.")
TESTS=((0,154,(128,-71,-44,-13)),(25,2309,(131,-82,-50,-12)),
       (50,4339,(134,-96,-57,-10)),(75,6243,(137,-114,-64,-6)),
       (100,7985,(140,-136,-73,1)),(125,9470,(143,-161,-80,10)),
       (150,10645,(145,-190,-85,21)),(175,11505,(145,-219,-86,33)),
       )
ORDER=9
N=2*ORDER+3
L=lcm(*range(1,4*N+40))
M=[[2*L**2//((j+1)*(i+j+2)) for j in range(2*N+1)] for i in range(2*N+1)]
D=N+1+max(2*len(q) for _,_,q in TESTS)
def upper_root(a):
    assert a>=0
    return F(isqrt((a*10**24)//1)+1,10**12)
def kernel(v):
    # coefficients in u, s, 0<=s<=u<=1 multiplied by 15
    k=[F(0)]*(ORDER+2)
    e=[F(0)]*(ORDER+1)
    for i in range(ORDER+1):
        for j in range(i+1):
            r=(v/2)**i*(-1)**(i-j)*comb(i,j)/(fact(i)*(1+v))
            e[j]+=r
            k[j]+=r
            k[j+1]+=v*r
    def translate(r,d):
        return [sum(r[n]*comb(2*n+d,i)*(-1)**(2*n+d-i) for n in range(len(r)) if 2*n+d>=i) for i in range(N+1)]
    a,b=translate(k,0),translate(e,1)
    # coefficient of z^i in z K(z-1)/2-3(z-1)E(z-1)/(1+v)
    f=[(a[i-1]/2 if i else F(0))-3*b[i] for i in range(N+1)]
    H={(i-j,j):2*comb(i,j)*c for i,c in enumerate(f) for j in range(0,i+1,2)}
    H[0,0]+=1+6/(1+v)
    for i,r in enumerate(k):
        for a,b in ((0,2*i),(2*i,0)):
            H[a,b]=H.get((a,b),0)+r
            H[a+1,b]=H.get((a+1,b),0)-2*r
    for i,r in enumerate(e):
        H[2*i+1,0]-=6*r
    den=lcm(*(r.denominator for r in H.values()))
    terms=[(i,j,int(r*den)) for (i,j),r in H.items() if r]
    scale=15*den
    hs2=F(sum(a*b*M[i+k][j+l] for i,j,a in terms for k,l,b in terms),L**2*scale**2)
    cols=[]
    for k in range(max(len(q) for _,_,q in TESTS)):
        out=[0]*D
        for i,j,a in terms:
            out[i+j+2*k+1]+=a*((L//(j+2*k+1))-(L//(i+2*k+1)))
            out[j]+=a*(L//(i+2*k+1))
        cols.append(out)
    return hs2,scale,cols
def test(hs2,scale,cols,tau,q):
    norm=sum(F(a*b,1+2*k+2*l) for k,a in enumerate(q) for l,b in enumerate(q))
    qmean=sum(F(a,1+2*k) for k,a in enumerate(q))
    u=[sum(a*y[i] for a,y in zip(q,cols)) for i in range(D)]
    mult=L*scale
    z=F(sum(a*b*(L//(i+j+1)) for i,a in enumerate(u) for j,b in enumerate(u)),L*mult**2)
    umean=F(sum(a*(L//(i+1)) for i,a in enumerate(u)),L*mult)
    ray=F(sum(a*b*(L//(i+2*j+1)) for i,a in enumerate(u) for j,b in enumerate(q)),L*mult)
    avg=F(sum(a*(L//(i+1)) for i,a in enumerate(cols[0])),L*mult)
    hsT=hs2-2*tau*avg+tau*tau
    z=(z-2*tau*umean*qmean+tau*tau*qmean*qmean)/norm
    a=(ray-tau*qmean*qmean)/norm
    b2=z-a*a
    c=upper_root(hsT+a*a-2*z)
    assert b2>0 and hsT>0
    return (a+c+upper_root((a-c)**2+4*b2))/2

def verify():
    stats={}
    gains={}
    for j in range(180,341):
        v=F(j,200)
        hs2,scale,cols=kernel(v)
        err=(v/2)**(ORDER+1)/fact(ORDER+1)
        ell=upper_root(hs2)-F(1,10**12)-err
        a=test(hs2,scale,cols,F(0),TESTS[0][2])+err
        ev=(F('.406')-F('.024')*v/(1+v/3))*(1+v/3)/(1+v)-a
        for floor in [180,200,220,230,240,250,260,270,280,290,300,310,320,330,340]:
            if j>=floor:gains[floor]=min(gains.get(floor,1),ev)
        if j>=240:
            for k,d,q in TESTS:
                r=test(hs2,scale,cols,F(k,1000),q)
                stats[k]=min(stats.get(k,(1,0)),(ell-r-err,j))
    for j,g in gains.items():
        if j==180: assert g>F(".02684")
        if j==200: assert g>F(".02818")
        print('v>=',F(j,200),'e_v lower in millionths',g*10**6//1)
    for k,d,q in TESTS:
        g,j=stats[k]
        print('tau',k,'margin',g*10**6//1,'at',j,'target',d*10,flush=True)
    for k,d,q in TESTS: assert stats[k][0]>F(d,10**5)

if __name__=='__main__':
    verify()
