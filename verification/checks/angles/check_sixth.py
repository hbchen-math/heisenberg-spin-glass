"""Exact algebraic checks for the small-power and spectral cost formulas in T055."""
from sympy import symbols, integrate, Rational as R, diff, factor, series, log, sqrt, simplify
u,y,v,k,J,r,a=symbols("u y v k J r a",positive=True)
CG=R(3,2)*integrate((R(3,8)-u+u**2/2)**2,(u,0,R(3,2)))
CA=R(3,2)*integrate((R(4,9)-u+u**2/2)**2,(u,0,R(4,3)))-R(4,9)**3/2
assert CG==R(27,640) and CA==R(32,3645)
assert simplify((CG/CA)**R(1,6)-3*sqrt(3)/4)==0
assert 2*R(3,8)**3==5*CG/2
print("Gaussian, angular, ratio, forward spectral",CG,CA,CG/CA,5*CG/2)
rate=series(3*((1+y)**2-(1+y)**-2-4*log(1+y))/4,y,0,5).removeO()
assert rate==2*y**3-3*y**4
print("Taylor of three GOE costs at t=1+y",rate)
T1=3*r**2/(8*a)
T2=r/2-a/6
H1=CG*r**5/a**3
H2=a**2/30+(r**2-a*r)/8
assert simplify((T1-T2).subs(r,2*a/3))==0
assert simplify((H1-H2).subs(r,2*a/3))==0
for T,H in [(T1,H1),(T2,H2)]:
    print("Spectral share", factor(2*T**3/(r**2*diff(H,r))))
p=2*v/(1+v)
lam=1-v**2
Jl=J-3-5*k/4
A4=5*k**2/48
B=3-3*p+p**2-R(5,3)*(1-p)*k+R(5,18)*k**2
T=factor(-2*lam/3*(Jl+R(3,2)+5*k/4)+(1-p)*((5+4*lam*Jl/3)/(2-p)-4*B/(2-p)**3))
C=R(3,8)*(1-4*v**2+3*v**4)-J*(1-v**2)**2/2
G=A4*(1-v)*(1+v)**3
full=2*v**2*diff(-C-G,v)
sp=6*v**2*T-3*v**4
assert simplify(full-sp-4*A4*v**2*(1+v)**2)==0
print("Root susceptibility correction", T)
print("Angular coefficient relative to A4",factor((full-sp)/A4))

