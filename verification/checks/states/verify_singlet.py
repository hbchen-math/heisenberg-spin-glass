if not __debug__:
    raise RuntimeError("Run with assertions enabled")
from fractions import Fraction as Q
from math import comb, factorial as fac
c,h,b,y,Y,d,D = map(Q,['9.4','.22','.14','.016','.0625','.002','.0185'])
a,r = c*c/8,Q(1,16)-d
l = (c*b/2)**2/2-a*(D-d)
t,T = d/(2*(y-d)),D/(2*(Y-D))
g = 2*t+T+(h-b)**2/(2*(Y-D))+a*r+2*a*(2*y*y+Y*Y)
M = [[sum(Q(comb(n,i)*3**i*(-1)**(n-i),2*i+2*p+1)
          for i in range(n+1)) for n in range(17)] for p in (0,1)]
for j in range(256):
    u,v = Q(j,4096),Q(j+1,4096)
    A,B = [],[]
    for p in (0,1):
        R = [M[p][n]*(a*v)**n/fac(n) for n in range(17)]
        z = (2*a*v)**17/fac(17)
        A.append(sum(R)+2*z)
        B.append(sum(n*R[n] for n in range(17))+34*z)
    for L,x0,U in [(0,Q('.053'),Q('.2859')),(Q('.1'),Q('.04'),Q('.3167'))]:
        k = 16*a*(1-2*L)/3
        f = 1+2*a*(r+x0)
        S = f*A[0]+2*B[0]+l*((f+2)*A[1]+2*B[1])
        p = 2*a*(A[0]+l*A[1])/S
        x = max(u,(p-4*a*L)/(2*k))
        w = 2*(c*U-g-3*a*L/8+k*(x*x+2*u*u)+4*a*L*x-p*(x-x0))
        assert w>0
        E = sum(w**n/fac(n) for n in range(17))
        assert (1+2*t)**2*(1+2*T)*E > 4*S*S
print("O091. All 256 rational cells passed.")
