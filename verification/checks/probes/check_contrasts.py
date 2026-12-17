"""Independent floating-point checks for the contrasts in T064 and T065.

Requires NumPy and SciPy. No simulation or quadrature here certifies any limit.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

spin = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]]) / 2
def at_site(a, i, n):
    return np.kron(np.eye(1 << i), np.kron(a, np.eye(1 << (n-i-1))))

def solve_cell(q, kappa, m=.25):
    def mean(h):
        return np.sinh(h) / (1+2*np.cosh(h)+np.exp(-q))
    def equation(h):
        return mean(h)-m+(h+q*m)/kappa
    h = brentq(equation, 0., 2.)
    d = np.array([h,0.,-h,-q])
    pairs = [(0,1),(0,3),(1,2),(3,2)]
    def f(u):
        return sum(np.exp((1-u)*d[i]+u*d[j])-np.exp((1-u)*d[j]+u*d[i])
                   for i,j in pairs)/(8*np.exp(d).sum())
    s1, s2 = [[at_site(s,i,2) for s in spin] for i in range(2)]
    expn = q * sum(x@y for x,y in zip(s1,s2)) + h * (s1[2]+s2[2])
    val,U = np.linalg.eigh(expn)
    p = np.exp(val)/np.exp(val).sum()
    def direct(u):
        return np.trace(((U*p**(1-u))@U.conj().T) @ s1[0] @
                        ((U*p**u)@U.conj().T) @ s1[1])
    err = max(abs(direct(u)-1j*f(u)) for u in np.linspace(0,1,19))
    assert err < 2e-14
    return f, err

def chiral_check():
    print("Single-cell calculations for Theorem 1.1 in T065")
    print("kappa  lambda    c_kappa(lambda)     largest direct check error")
    for kappa in [4.,10.,100.,np.inf]:
        a,e0 = solve_cell(0.,kappa)
        for l in [0.,.5,1.]:
            b,e1 = solve_cell(2*np.sqrt(1+l),kappa)
            c = quad(lambda u: .5*(a(u)-b(u))**2,0.,1.,epsabs=1e-14)[0]
            print(f"{kappa:5} {l:7.3f} {c:20.11g} {max(e0,e1):20.6g}")
            assert c>0

def odd_check():
    # Use arbitrary nonreal Hermitian H so ordering and sign mistakes are visible.
    rng = np.random.default_rng(42734)
    n = 4
    d = 2**n
    a = rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    H = (a+a.conj().T)/4
    w,U = np.linalg.eigh(H)
    p = np.exp(w)/np.exp(w).sum()
    def power(u):
        return (U*(p**u))@U.conj().T
    Y = np.array([[at_site(s,i,n)-rng.uniform(-.2,.2)*np.eye(d)
                   for s in spin] for i in range(n)])
    signs = np.array([1,1,-1,-1])/n
    A = [[sum(x@y for x,y in zip(yi,yj)) for yj in Y] for yi in Y]
    def F(z):
        r,s = power(.5-z),power(.5+z)
        return sum(signs[i]*signs[j]*np.trace(r@A[i][j]@s@A[i][j])
                   for i in range(n) for j in range(n))
    def vec(z):
        a,b = power(z),power(.5-z)
        return np.array([[sum(signs[i]*a@Y[i,c]@b@Y[i,f] for i in range(n))
                          for c in range(3)] for f in range(3)])
    def G(z):
        a,b = power(.5-z),power(2*z)
        terms = [signs[i]*signs[j]*np.trace(Y[i,f]@a@Y[i,c]@b@Y[j,c]@a@Y[j,f])
                 for f in range(3) for c in range(3) for i in range(n) for j in range(n)]
        return sum(terms)
    err=0.
    for t in [.0,.045,.14,.27,.5]:
        M = vec(-1j*t)
        err=max(err,abs(G(t)-np.vdot(vec(t),vec(t))),
                abs(F(1j*t)-np.vdot(M,M)),abs(G(1j*t)-np.vdot(M,vec(1j*t))))
    print("Maximum discrepancy for three ordered-trace identities",err)
    assert err<1e-12

if __name__=="__main__":
    chiral_check()
    odd_check()
