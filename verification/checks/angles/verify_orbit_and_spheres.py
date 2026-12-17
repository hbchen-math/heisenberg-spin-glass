"""Reproducible algebra and small-system checks, not limit proofs."""
from itertools import product
import math
import numpy as np
import sympy as s
import scipy.linalg as la
from scipy.integrate import quad
from scipy.optimize import brentq

def symbolic():
    g,T,d,m,k,p,t,w,h,e,x=s.symbols("g T d m k p t w h e x", positive=True)
    D=(T-1/g)**2/(p*T)
    u=g**2*(d-D)
    assert s.factor(d*(1+p*u*T)-u*T**2 - T*(1-g*(T-p*d))**2/p)==0
    assert s.factor(2-g*(T-p*D)-1/(g*T))==0
    # Singular Hessian and signs of the cubic.
    cubic=3*(1-p)/2*(e*w**2-(2-p)*w**3/3)+(e-(1-p)*w)**3/(2*p)
    assert s.factor(s.diff(cubic,w)+3*(1-p)/(2*p)*(w-e)**2)==0
    # Integrate the recentered derivative between e and e+x.
    assert s.factor(cubic.subs(w,e+x)-cubic.subs(w,e)-s.diff(cubic,w).subs(w,e+x)*x-(1-p)*x**3/p)==0
    prior=m**2*t-(2-p)*m**3*t**2
    M=m-(1-p)*m*(m**2+5*k/6)*t**2
    TT=M-(1-p)*prior
    rhs=t*TT**2/(1+p*t*TT)+5*k**2*t**3/18
    L=3-3*p+p**2-5*(1-p)*k/(3*m**2)+5*k**2/(18*m**4)
    assert s.factor(s.series(rhs-prior-m**4*L*t**3,t,0,4).removeO())==0
    r=1+e-(1-p)*e/(1+e)
    # m=1 in the dimensionless calculation. k now denotes kappa/m_c^2.
    cost=3*(1-p)/2*((1-(1+e)**(-2))*e**2/2-(2-p)*e**3/3+L.subs(m,1)*e**4/4)+3/p*(s.Rational(1,4)-s.log(2-r)/2-r**2/4)
    gain=-(1-p)*s.Rational(3,2)-5*(1-p)**2*k/8
    expected=e**3/2+e**4*(s.Rational(3,8)+(1-p)*5*k**2/48)
    assert s.factor(s.series(cost-e**4*gain-expected,e,0,5).removeO())==0
    print("Symbolic checks passed: projection, clipping, cubic and fourth-order coefficients.")


def finite():
    rng=np.random.default_rng(274)
    I=np.eye(2)
    P=[I,np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    n=5
    def tensor(axes):
        out=np.array([1.])
        for a in axes:
            out=np.kron(out,P[a])
        return out
    X=sum(rng.normal()*sum(tensor([a if z in {i,j} else 0 for z in range(n)])
                           for a in (1,2,3))
          for i in range(n) for j in range(i+1,n))/n**1.5
    eig=la.eigvalsh(X)
    values=np.r_[eig,-eig]
    nodes=np.unique(np.round(values,10))
    r=len(nodes)
    F=np.vander(values,N=r,increasing=True)
    Q,R=la.qr(F,mode="economic")
    Q=Q*np.sign(np.diag(R))
    J=Q.T@(values[:,None]*Q)
    J=np.triu(np.tril(J,1),-1)
    b=np.diag(J,1)
    for g in (0.22,1.,2.6,5.):
        t=g*n
        S=0
        err=0
        for k in range(1,r+1):
            A=la.block_diag(J[:k,:k],J[:k-1,:k-1])
            a=la.eigvalsh(A)
            # Dirichlet average times simplex volume from a bidiagonal exponential.
            simplex=la.expm(t*(np.diag(a)+np.diag(np.ones(2*k-2),1)))[0,-1]
            h=np.prod(b[:k-1]**2)
            S+=h*simplex
            T=la.expm(t*J[:k,:k])[0,0]
            err=max(err,abs(S-T)/T)
            z=brentq(lambda z:np.sum(1/(z-a))-t,a[-1]+1e-11,a[-1]+len(a)/t+1)
            density=simplex*np.exp(-t*z+np.sum(np.log(z-a)))
            assert t*density >= 1/np.sqrt(2*np.pi*np.e)-1e-10
        target=np.mean(np.cosh(t*eig))
        print("g",g,"levels",r,"worst relative increment-sum error",err,
               "relative error at full depth",abs(S-target)/target)
        assert err<1e-7 and abs(S-target)/target<1e-7
    rho=la.expm(n*X)
    rho/=np.trace(rho)
    K=np.zeros(n+1)
    for w in product(range(4),repeat=n):
        K[np.count_nonzero(w)]+=np.vdot(tensor(w),rho).real**2
    assert abs(sum(K)-2**n*np.trace(rho@rho))<1e-9
    assert K@np.arange(n+1)/sum(K)<=.75*n
    print("Pauli weight mass",np.round(K/sum(K),6),"mean",K@np.arange(n+1)/sum(K))
if __name__=="__main__":
    symbolic()
    finite()
