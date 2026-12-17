"""Finite numerical consistency checks for the frequency tests. No limit inference."""
from itertools import permutations
from math import factorial
import numpy as np
from scipy.linalg import expm, logm
from numpy.linalg import eigh
from numpy.polynomial.legendre import leggauss

rng = np.random.default_rng(20261215)
def hermitian(n):
    a = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    return (a+a.conj().T)/(2*np.sqrt(n))
def state(h):
    x = expm(h)
    return x/np.trace(x)
u, wt = leggauss(80)
u = 0.5*(u+1)
wt = wt/2
# Chain sum and divided-difference evaluations on a three-spin Gibbs state.
x = state(hermitian(8))
def reduction(indices):
    order = list(indices)+[j for j in range(3) if j not in indices]
    d = 2**len(indices)
    y = x.reshape(6*[2]).transpose(order+[j+3 for j in order])
    return np.trace(y.reshape(d,8//d,d,8//d),axis1=1,axis2=3)
def cost(indices):
    xb = reduction(indices)
    yb = np.kron(np.eye(2)/2,reduction(indices[1:]))
    a, va = eigh(xb)
    b, vb = eigh(yb)
    a = a[:,None]
    b = b[None,:]
    coeff = np.abs(va.conj().T @ vb)**2*(a-b)**2
    return sum(w*(1-s)*np.sum(coeff/(s*a+(1-s)*b)) for s,w in zip(u,wt))
deficit = np.log(2)+np.trace(x@logm(x)).real/3
chain = sum(cost(seq[j:]) for seq in permutations(range(3))
            for j in range(3))/(3*factorial(3))
assert abs(chain-deficit)<1e-10
print("Three-spin entropy chain residual", abs(chain-deficit))

# Twist on two noncommuting three-level blocks.
a = [hermitian(3) for _ in range(3)]
b = [hermitian(3) for _ in range(3)]
s = sum(np.kron(l,r) for l,r in zip(a,b))
h1,h2 = hermitian(3),hermitian(3)
def twist(t):
    z = expm(1j*t*s)
    h = z @ np.kron(h1,np.eye(3)) @ z.conj().T + np.kron(np.eye(3),h2)
    return np.log(np.trace(expm(h))).real
def deriv(h,marks):
    vals,v = eigh(h)
    p = np.exp(vals)/np.sum(np.exp(vals))
    diff = vals[None,:]-vals[:,None]
    m = np.stack([v.conj().T @ a @ v for a in marks])
    return np.array([np.einsum('ij,aij,bji->ab',p[:,None]*diff*np.exp(t*diff),m,m)
                     for t in u])
curv = -np.einsum('t,tab,tab->',wt,deriv(h1,a),deriv(h2,b))
step = 5.e-4
fd = (-twist(2*step)+16*twist(step)-30*twist(0)
      +16*twist(-step)-twist(-2*step))/(12*step**2)
assert abs(fd-curv)<1e-6
print("Two-block twist residual",abs(fd-curv))

# Check Fourier sign, parity, and even/odd rational interpolation tails.
gap = 7.3
for n in range(-5,6):
    omega = 2*np.pi*n
    factor = wt*np.exp(-1j*omega*u)/np.cosh(gap/2)
    for profile, numerator in [(np.cosh(gap*(.5-u)),gap),
                               (1j*np.sinh(gap*(.5-u)),omega)]:
        integral = np.sum(factor*profile)
        exact = 2*numerator*np.tanh(gap/2)/(gap**2+omega**2)
        assert abs(integral-exact)<1.e-12
for k in (1,2,3):
    m = 14
    poles = np.linspace(1,2,m+1)
    zeros = np.delete(np.arange(1,m+1)**2,k-1)
    n = np.arange(-5000.,5001.)
    y = n*n
    even = np.prod(y[:,None]-zeros,axis=1)/np.prod(y[:,None]+poles,axis=1)
    odd = n*even
    even *= y
    even /= even[5000+k]
    odd /= odd[5000+k]
    isolated = (even+odd)/2
    assert np.array_equal(isolated[5000-m:5000+m+1],(np.arange(-m,m+1)==k).astype(float))
    tail = np.linalg.norm(isolated[np.abs(n)>m])
    print("Resolved mode",k,"sampled tail norm",tail)
    assert tail<1.e-6
