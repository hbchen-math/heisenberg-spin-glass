"""Small exact or numerical consistency checks. No finite-size extrapolation."""
import sympy as s
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad

def zero(x):
    assert s.simplify(x) == 0, x
u,t,m,a,L,z,h,kappa,b,x = s.symbols('u t m a L z h kappa b x',positive=True)
psi=s.Rational(1,4)-s.log(2-z)/2-z**2/4
zero(s.series(psi.subs(z,1+h),h,0,5).removeO()-h**3/6-h**4/8)
zero(2*s.diff(psi,z).subs(z,2-1/t)-(t-1)**2/t)
cap=b**2/4-s.log(b*(b+1/b-z))/2-z**2/4
zero(2*s.diff(cap,z).subs(z,b+1/b-1/t)-(t-b)*(t-1/b)/t)
zero(-2*s.diff(cap,b).subs(z,b+1/b-1/t)/(1-1/b**2)-(t-b))
zero((1-t*z)*(1/(1-z)+ (t-1)/(1-z)**2) - t+(t-1)**2*z/(1-z)**2)
H=t**3/(2*(2-t)**2)
p=2*u/(1+u)
zero(s.diff(H,t).subs(t,p)-s.Rational(3,2)*u**2-u**3)
zero((t*s.diff(H,t)-H).subs(t,p)-2*u**3)
zero(s.diff(1/(2*(1+2*t)**2),t).subs(t,(1-u)/(2*u))+2*u**3)
zero(-s.Rational(9,8)-5*kappa/(8*m**2)+5*kappa**2/(48*m**4)-(-3-5*kappa/(4*m**2))/2-s.Rational(3,8)-5*kappa**2/(48*m**4))
print("Symbolic checks OK: wall recurrence, cap cost, both derivatives, fractional transforms, fourth-order cancellation.")
# One time-ordered qubit word, marked through two distinguishable auxiliaries.
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
U=np.array([[0,1],[0,0]])
def prod(*xs):
    from functools import reduce
    return reduce(np.kron,xs)
T=.29*X-.17*Z+.13*Y
free=prod(T,I,I)+prod(I,Z/2,I)+prod(I,I,Z)
pert=prod(X,X,I)+prod(Z,I,X)
read=prod(Y,U,U)
def trace(tau):
    A=expm(free+tau*pert)
    return np.trace(A@read)/np.trace(A)/tau**2
w=lambda n,t: np.exp(n*(t-.5))/(2*np.cosh(n/2))
def term(r,v,F,G,f,g):
    return w(f,r)*w(g,v)*np.trace(expm((1-r)*T)@F@expm((r-v)*T)@G@expm(v*T)@Y)/np.trace(expm(T))
def integrand(r,v):
    return term(r,v,X,Z,1,2)+term(r,v,Z,X,2,1)
from numpy.polynomial.legendre import leggauss
nodes,weights=leggauss(22)
grid=list(zip(.5*(nodes+1),.5*weights))
target=sum(a*b*r*integrand(r,r*v) for r,a in grid for v,b in grid)
err=[abs(trace(t)-target) for t in [.05,.025,.0125]]
print("Two-qubit readout, target",target)
print("Absolute errors after division by tau^2, tau=.05,.025,.0125",*[float(e) for e in err])
assert err[-1] < 1e-4 and err[-1] < err[0]/10
# The spherical dual and the clipped cost.
for z0 in [.3,1.0,1.05,1.4,1.92]:
    c=z0 if z0<=1 else 1/(2-z0)
    val=quad(lambda q:min(c,q**(-.5))**2,0,1,points=[min(1,c**-2)],epsabs=1.e-13)[0]/4
    dual=z0*c/2-(c*c/4 if c<=1 else c-.5*np.log(c)-.75)
    assert abs(val-dual)<1e-12
print("Numerical check of the clipped cost versus the rank-one spherical dual OK.")

