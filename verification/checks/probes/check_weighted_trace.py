"""Check one weighted quadrature for a whole beta interval.
This diagnostic uses the randomized starting vector from T009.
The finite-n quadrature bound holds for any vector. No finite-n bound for
the deterministic probe error or for the thermodynamic error is asserted.
Run with the heisenberg_lanczos.py module in the same directory.
"""
from math import log, asinh, hypot, ceil
from scipy.optimize import brentq
from scipy.special import logsumexp
import numpy as np
from heisenberg_lanczos import block_start, action, lanczos, spin_matrix

def rate(x,s):
    return s*asinh(s/x)-s*s/(hypot(x,s)+x)

def cutoff(x, tol_per_site=log(2)):
    if x <= 0:
        return 0
    r = 1.
    while rate(x,2*r)<tol_per_site:
        r *= 2
    return brentq(lambda t:rate(x,2*t)-tol_per_site, 0, r)

def moments(nodes, weights, g, n):
    y = n*nodes
    logp = np.log(np.maximum(weights,0), out=np.full_like(nodes, -np.inf),
                  where=weights>0) + g*y
    l = logsumexp(logp)
    p = np.exp(logp-l)
    m = p@y
    v = p@(y-m)**2
    return np.array([l+n*log(2),m,v])

def test(n=10, seed=427, beta_max=16, eps=1e-7):
    gmax=beta_max/4
    w=spin_matrix(n,seed)
    v=block_start(n,ceil(log(n,2)),seed+1)
    apply=action(w)
    bound=1.5*np.linalg.norm(w,2)
    t=cutoff(gmax*bound, log(2)+log(4/eps)/n)
    k=ceil(n*t+1.5)
    values,V=lanczos(apply,v,k)
    print(f"n={n} requested depth={k} realized depth={len(values)}")
    H=np.stack([apply(e) for e in np.eye(2**n)],axis=1)
    E,U=np.linalg.eigh(H)
    exact=abs(U.T@v)**2
    worst=np.zeros(3)
    for beta in np.linspace(-beta_max,beta_max,81):
        g=beta/4
        quad=moments(values,V[0]**2,g,n)
        probe=moments(E,exact,g,n)
        full=moments(E,np.ones(len(E))/len(E),g,n)
        worst=np.maximum(worst,np.abs(quad-probe))
        if abs(beta) in (0,beta_max/2,beta_max):
            print(f"beta={beta:5.1f} exact p={full[0]/n:.9f}"
                  f" vector p={probe[0]/n:.9f} quadrature p={quad[0]/n:.9f}")
    print("max |logZ, first and second g derivatives| errors vs same vector",worst)
    assert worst[0]<1.e-5 and worst[1]<1.e-4 and worst[2]<1.e-3

if __name__=="__main__":
    for beta in [4,8.2,16,40,100]:
        print("beta",beta,"sufficient t above",round(cutoff(beta/4*3*log(2)**0.5),7))
    for n in [6,8,10]:
        test(n)
