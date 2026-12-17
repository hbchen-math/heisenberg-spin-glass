# A150, Lemma 3.1. Check the radial identity, coefficient maps and subdivision counts.
"""Independent consistency checks for the order certificate."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")
from verify_radial_support import *
chi,L=S.symbols('chi L')
G=g/(4*h)
J=j/(5*h**2)
Gamma=G+L*J
der=dx*Gamma.diff(x)+a*(r-y)*Gamma.diff(a)+(r*(2-r)-chi)*Gamma.diff(r)+2*L*Gamma.diff(L)
gap=P+a**2*chi**2-(x**2+a**2)/4-der-(x+2*y-3-L)*Gamma
gapF=(a*chi+x*(20*z-3)/(8*h))**2+J*(L-B/(40*h**3*J))**2+q.as_expr()/(1600*h**6*J)
assert S.cancel(gap-gapF)==0
print('direct identity checked')
for key,(leaves,depth) in enumerate([(29,6),(34,9),(37,9)]):
 p=box(key)
 f=sum(c*x**u*a**v*r**w for (u,v,w),c in p.items())
 f0=q.as_expr().subs(r,4*r-1)
 gtr=[f0.subs(x,a*x)/a**4,f0.subs(a,x*a)/x**4,x**8*f0.subs(x,1/x)][key]
 assert S.expand(gtr-f)==0
 assert check(convert(p,degrees(p)),degrees(p))==(leaves,depth)
 print('coefficient map checked',key,leaves,depth)
