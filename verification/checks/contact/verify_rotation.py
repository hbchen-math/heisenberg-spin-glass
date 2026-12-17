"""Exact rational checks for the annealing criterion and rotation test."""
from fractions import Fraction as Q
from math import comb, factorial

a = Q(34657,100000)
assert sum(Q(1, (2*i+1)*3**(2*i+1)) for i in range(7)) > a
# P(x,y) on 0 <= y <= x <= 1. Coefficients of x^i y^j.
P = {(0,0): Q(1), (1,0): Q(-1)}
for n in range(5):
    for j in range(0,n+2,2):
        ij = (n+1-j,j)
        P[ij] = P.get(ij,0) + (-a)**n*comb(n+1,j)/(2*factorial(n))

def apply_kernel(W):
    out = [Q(0)]*(len(W)+6)
    for k,w in enumerate(W):
        for (i,j),p in P.items():
            # Integrate over y <= x, then x <= y.
            out[i+j+k+1] += w*p*(Q(1,j+k+1)-Q(1,i+k+1))
            out[j] += w*p*Q(1,i+k+1)
    return out

def bernstein(A):
    d=len(A)-1
    return [sum(A[k]*Q(comb(i,k),comb(d,k)) for k in range(i+1)) for i in range(d+1)]

W=apply_kernel([Q(1),Q(-11,250),Q(-523,1000)])
V=apply_kernel(W)
diff=[Q(149,250)*x-y for x,y in zip(W+[Q(0)]*6,V)]
assert min(bernstein(diff))>Q(9,100000)
print("Bernstein minimum",min(bernstein(diff)),float(min(bernstein(diff))))
lo,hi=Q(513,100)**2/16,Q(518,100)**2/16
assert hi*Q(149,250)<1
u=Q(69,100)
assert u-1+Q(688,1000)*lo*u*u-Q(8,100)*hi**2*u**3-Q(8,100)*hi>0
assert hi*u*u<Q(8,10)
print("Verified the rational inequalities through beta = 5.18")
