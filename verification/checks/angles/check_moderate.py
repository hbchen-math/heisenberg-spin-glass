"""Symbolic coefficient checks. The proofs do not require a computer."""
from sympy import symbols, expand, simplify, diff, factorial, factorial2, series, Rational
p,v,k,J=symbols("p v k J")
mu,kappa,t=symbols("mu kappa t")
R=symbols("R")
def chisq(expr):
    poly=expand(expr).as_poly(R)
    return sum(coeff*factorial2(2*j+1)*t**j for (j,),coeff in poly.terms())

m=mu+(-mu**2-5*kappa/6)*t
f=m*R/2+kappa*R**2/24
h=m**2*R/3+m*kappa*R**2/9
den=chisq(1+p*f+p**2*f**2/2)
num=chisq(h*(1+p*f+p**2*f**2/2))
extra=series(num/den-chisq(h),t,0,4).removeO()
expected=p*mu**3*t**2+((-3*p+p**2)*mu**4+5*p*mu**2*kappa/3)*t**3
assert simplify(extra-expected)==0
print("Power correction",expand(extra))
A=5*k**2/48
la=4*(1-p)/(2-p)**2
Jl=J-3-5*k/4
L=3-3*p+p**2-Rational(5,3)*(1-p)*k+Rational(5,18)*k**2
D=-Rational(9,4)*la+6*(1-p)/(2-p)**4*L-la**2*Jl/2
C=Rational(3,8)*(1-4*v**2+3*v**4)-J*(1-v**2)**2/2
G=A*(1-v)*(1+v)**3
assert simplify(D.subs(p,2*v/(1+v))-C-G)==0
assert simplify(diff(D,p).subs(p,0)-A)==0
print("Fourth-order deletion difference",G)
print("Small-power slope of the Gaussian loss",simplify(diff(D,p).subs(p,0)))
u=symbols("u")
bracket=u**2/2+v**3/u-v**3
assert diff(bracket,u).subs(u,v)==0
assert diff(bracket,u,2).subs(u,v)==3
print("Cubic minimizer",v,"value",bracket.subs(u,v))

r,c=symbols("r c",positive=True)
LG=r**3/8-3*r**2*c**2/8+3*r*c**4/10
LA=27*r*c**4/40+3*r**2*c**2/8-c**3*r**Rational(3,2)
assert simplify((LG-LA)/r-(r**Rational(1,2)-c)**3*(r**Rational(1,2)+3*c)/8)==0
for name,L in [('G',LG),('A',LA)]:
    print("Critical exponent",name,simplify(r*diff(L,r)-L))
print("Gaussian minus angular normalized fifth coefficient",expand((LG-LA)/r))

