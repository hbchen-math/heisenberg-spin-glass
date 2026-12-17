# A150, Section 5. Certify positivity on the three boxes by integer Bernstein subdivision.
"""Exact Bernstein check for the radial integration by parts."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")
from itertools import product
from math import comb,factorial
import sympy as S
x,a,r=S.symbols("x a r")
y=1-a
z=2*y-1
h=1+x
dx=x*(1+y)
def D(q):
 return dx*q.diff(x)+a*(r-y)*q.diff(a)+r*(2-r)*q.diff(r)
g=x*a*(20*z+(20*z-3)*(r-1))+x**2*(8+11*z-9*z**2)
j=a**2+x**2*(15-8*z**2)
P=a**2*(12*(r-2)**2+24-12*x*(y*r**2+2*y+4))+6*x**2*(y**4+2)
M=64*h**2*P-16*h**2*(x**2+a**2)-16*h*(D(g)+(x+2*y-3)*g)+16*g*dx-x**2*(20*z-3)**2
B=4*h*(D(j)+(x+2*y-1)*j)-8*j*dx-5*h**2*g
q=S.Poly(5*h**2*j*M-B**2,x,a,r,domain=S.ZZ)
def box(i):
 # axes (x,a,r) map to 0<=x,a,r<=1 in each case. r(old)=4r-1.
 # i=0: x(old)=a x, divide by a^4. i=1: a(old)=x a, divide by x^4.
 # i=2: x(old)=1/x, multiply by x^8.
 p={}
 for (u,v,w),c in q.terms():
  u,v=[(u,u+v-4),(u+v-4,v),(8-u,v)][i]
  assert min(u,v)>=0
  for k in range(w+1):
   key=u,v,k
   p[key]=p.get(key,0)+int(c)*comb(w,k)*4**k*(-1)**(w-k)
 return {ij:c for ij,c in p.items() if c}
def degrees(p):
 return tuple(max(I[k] for I in p) for k in range(3))
def along(p,d,k,func):
 # Supply each vector of coefficients along one axis.
 q={}
 for i in product(*(range(n+1) if j!=k else [0] for j,n in enumerate(d))):
  keys=[i[:k]+(b,)+i[k+1:] for b in range(d[k]+1)]
  for h,c in zip(keys,func([p.get(h,0) for h in keys])):
   q[h]=c
 return q
def convert(p,d):
 # Multiply Bernstein coefficients by product of factorials to get integers.
 for k,n in enumerate(d):
  def line(a):
   return [sum(a[j]*comb(i,j)*factorial(j)*factorial(n-j) for j in range(i+1)) for i in range(n+1)]
  p=along(p,d,k,line)
 return p
def check(p,d,l=0):
 if min(p.values())>0:return 1,l
 if l>30:
  raise ValueError(l,min(p.values()))
 k=l%3;n=d[k]
 def left(a):
  return [sum(a[j]*comb(i,j) for j in range(i+1))*2**(n-i) for i in range(n+1)]
 def right(a):
  return left(a[::-1])[::-1]
 m1,l1=check(along(p,d,k,left),d,l+1)
 m2,l2=check(along(p,d,k,right),d,l+1)
 return m1+m2,max(l1,l2)
if __name__=="__main__":
 print("Input degree",q.degree_list(), "terms",len(q.terms()))
 for i in range(3):
  p=box(i)
  d=degrees(p)
  out=check(convert(p,d),d)
  print("Box",i,"degree",d,"leaves and max depth",out,flush=True)
