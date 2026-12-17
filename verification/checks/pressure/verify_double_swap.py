"""Exact polynomial moment certificate for P052."""
from fractions import Fraction as R
from math import comb, factorial, lcm
if not __debug__:
    raise RuntimeError('Assertions required.')

v=R('1.70')
z=v/2
e0=sum((-z)**k/factorial(k) for k in range(12))
assert e0>0
q=(1+v/5)/(1+v/3)
f={}
for k in range(6):
    e=e0*z**k/factorial(k)/(1+v)
    for i,c in enumerate((q,v/5-q,-v/5)):
        n=2*(k+1+i)
        f[n]=f.get(n,0)+e*c
p={}
def add(i,j,x):
    p[i,j]=p.get((i,j),0)+x
for n,c in f.items():
    add(n,1,c)
    add(0,n+1,c)
    for i in range(n+1):
        for j in range(n-i+1):
            b=c*comb(n,i)*comb(n-i,j)/2
            add(i+1,j,b*((-1)**(i+j)-(-1)**j))
            add(i,j+1,b*((-1)**(i+j)+(-1)**j))
den=lcm(*(x.denominator for x in p.values()))
poly=[(i,j,int(c*den)) for (i,j),c in p.items() if c]
deg=max(i+j for i,j,_ in poly)
def triangle(j,k):
    n=j+k
    d1=lcm(*range(2*j+1,2*j+deg+2))
    d2=lcm(*range(2*n+2,2*n+deg+3))
    num=sum(c*(d1//(i+2*j+1))*(d2//(i+l+2*n+2)) for (i,l,c) in poly)
    return R(num,d1*d2*den)

def run():
    rows=[(R('.01068'),R('.000063'),R('.00276')),
          (R('.00567'),R('.000022'),R(0))]
    upper=130
    assert all(e<=2*b*(upper+2) for e,b,d in rows)
    minima=[(R(1),None) for _ in rows]
    count=0
    for n in range(upper+1):
        for k in range(n//2+1):
            j=n-k
            gain=R(9,100)*(2*j+1)*(2*k+1)*(triangle(j,k)+triangle(k,j))
            count+=1
            for idx,(e,b,d) in enumerate(rows):
                margin=gain-e+2*b*(n+1)+d*((j==0)+(k==0))
                if margin<minima[idx][0]:minima[idx]=(margin,(j,k))
    for m,pair in minima:
        print('Minimum excess in 1e-9',int(m*10**9),'at',pair)
        assert m>0
    print('Total checked pairs',count)
if __name__=='__main__':run()
