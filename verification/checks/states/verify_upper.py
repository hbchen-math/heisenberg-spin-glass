if not __debug__:
    raise RuntimeError("Run with assertions enabled")
from fractions import Fraction as Q
from math import comb, factorial

c, y, t, x0 = Q(19,2), Q(26,1000), Q(12,100), Q(55,1000)
a = c*c/8
r, K = Q(1,16)-2*t*y/(1+2*t), 16*a/3
M = [sum(Q(comb(n,i)*3**i*(-1)**(n-i), 2*i+1)
         for i in range(n+1)) for n in range(17)]
for j in range(256):
    l, h = Q(j,4096), Q(j+1,4096)
    T = [M[n]*(a*h)**n/factorial(n) for n in range(17)]
    d = (2*a*h)**17/factorial(17)
    A = sum(T) + 2*d
    B = sum(n*T[n] for n in range(17)) + 34*d
    D = (1+2*a*(r+x0))*A + 2*B - Q(14,1000)
    p = 2*a*A/D
    w = 2*(Q(2634,10000)*c-a*r-3*t-6*a*y*y-p*p/(4*K)+p*x0+2*K*l*l)
    assert w > 0
    E = sum(w**n/factorial(n) for n in range(17))
    assert (1+2*t)**3*E-4*D*D > Q(1,1000)
print("O110. All 256 rational cells passed.")
