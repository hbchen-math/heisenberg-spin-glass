# A145, Section 5. Count the 21 real roots and bound the heat sum and its tail.
"""Exact real root count and heat-sum test for A145, Section 5."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")
from fractions import Fraction as Q
import sympy as s

x = s.symbols("x")
poly = s.Poly(s.chebyshevt(21,x) + 3*x**6*s.chebyshevt(15,x),x)
assert poly.eval(-1)*poly.eval(1) != 0
assert poly.count_roots(-1,1) == poly.degree() == 21
p = s.Poly(64*(x**21+1) + 3*(x**15+1)*(x+1)**6, x)
a = [Q(int(b),int(p.LC())) for b in p.all_coeffs()]
S = [21]
for n in range(1,41):
    S.append(-sum(a[j]*S[n-j] for j in range(1,min(n,22)))
             -(n*a[n] if n<=21 else 0))
u = Q(193,200)
total = sum(n*n*S[n]*u**(n*n) for n in range(1,41))
ratio = Q(42,41)**2*u**83
assert ratio < 1
tail = 21*41**2*u**(41**2)/(1-ratio)
assert total > Q(58,1000) and tail < Q(1,10**20)
print("21 distinct roots, partial sum > 0.058, absolute tail < 10^(-20)")

