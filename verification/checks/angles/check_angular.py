"""Three sites, beta=4, site spectrum (1,0,-1). No random sampling.

SO(3) is the quotient of S^3 by a simultaneous sign. In Hopf coordinates
the two phases are uniform and independent of a uniform splitting variable.
The spaces of polynomials through degree d in the rotation entries correspond
exactly to even polynomials through degree 2d in the quaternion coordinates.
Indeed every product of two coordinates is affine in the rotation entries
on S^3. Separate the two phase frequencies and use Jacobi polynomials for
the radial coordinate. This also gives a convenient orthonormal basis.

All numbers printed are floating-point checks. In exact arithmetic the grid
integrates the polynomial weight and Gram entries exactly. We compare with
the true exponential on a second grid and with direct spin diagonalization.
"""
import numpy as np
from scipy.special import eval_jacobi, gammaln
from scipy.linalg import eigh
from scipy.optimize import brentq
from math import factorial, log
N, g, dmax, m = 3, 1., 6, 64
# Test basis. First column is the constant function.
basis = []
for k in range(0,2*dmax+1,2):
    for a in range(-k,k+1):
        for b in range(-k+abs(a), k-abs(a)+1,2):
            basis.append((k//2,a,b,(k-abs(a)-abs(b))//2))
assert len(basis)==sum((2*j+1)**2 for j in range(dmax+1))
levels,aa,bb,jj=np.array(basis).T
def coeffs(u):
    a,b=abs(aa),abs(bb)
    # squared norm is B_j = (j+a)! (j+b)! / [(2j+a+b+1) j! (j+a+b)!].
    w=gammaln(jj+a+1)+gammaln(jj+b+1)-gammaln(jj+1)-gammaln(jj+a+b+1)-np.log(2*jj+a+b+1)
    return np.exp((a*np.log(u)+b*np.log1p(-u)-w)/2)*eval_jacobi(jj,b,a,2*u-1)
def energies(A,B,C):
    s=A+B+C
    v=np.sqrt(np.maximum(0.,(A-B)**2+(A-C)**2+(B-C)**2)*2)
    return (s,-s+v,-s-v)
def direct(A,B,C):
    X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1,-1])
    I=np.eye(2)
    H=sum(A*np.kron(np.kron(S,S),I)+B*np.kron(np.kron(S,I),S)+C*np.kron(np.kron(I,S),S) for S in (X,Y,Z))
    return np.linalg.eigvalsh(H)
def integrate(nu,M,poly):
    # Every frequency is <= 4*m+4*dmax. The zero Fourier coefficient
    # has degree <= 2*m+2*dmax in u (even powers of both radii).
    assert M>4*m+4*dmax and 2*nu-1>=2*m+2*dmax
    ts,ws=np.polynomial.legendre.leggauss(nu)
    theta=np.arange(M)*2*np.pi/M
    c=np.cos(theta);s=np.sin(theta)
    Cmat=np.zeros((len(basis),)*2,dtype=complex)
    Gram=np.zeros_like(Cmat)
    H2=F=0.
    da=aa[:,None]-aa[None,:];db=bb[:,None]-bb[None,:]
    for k,(t,w) in enumerate(zip((ts+1)/2,ws/2)):
        x,y=(np.sqrt(t)*c[:,None],np.sqrt(t)*s[:,None])
        z,h=(np.sqrt(1-t)*c[None,:],np.sqrt(1-t)*s[None,:])
        # Quaternion (x,y,z,h) gives first and last columns.
        u0=1-2*(z*z+h*h); u1=2*(y*z+x*h); u2=2*(y*h-x*z)
        v0=2*(y*h+x*z); v1=2*(z*h-x*y); v2=1-2*(y*y+z*z)
        A=u0*u1-v0*v1; B=u0*u2-v0*v2; D=u1*u2-v1*v2
        e=energies(A,B,D)
        if k in (0,20,40):
            i,j=13,17
            exact=direct(A[i,j],B[i,j],D[i,j])
            small=np.sort(np.repeat([r[i,j] for r in e],[4,2,2]))
            assert np.max(abs(exact-small))<1e-11
        def weight(v):
            if not poly:return np.exp(v)
            y=1.
            for l in range(m,0,-1):
                y=1+v*y/l
            return y
        Z=sum(mul*weight(g*v) for mul,v in zip((4,2,2),e))
        U=np.fft.fft2(Z)/(M*M)
        f=coeffs(t)
        M0=w*f[:,None]*f[None,:]
        Cmat+=M0*U[da,db]
        Gram+=M0*((da==0)&(db==0))
        F+=w*np.log(Z).mean()/N
        H2+=w*(A*A+B*B+D*D).mean()
    assert abs(H2-3/5)<1e-11
    assert np.max(abs(Gram-np.eye(len(Gram))))<1e-11
    assert np.max(abs(Cmat-Cmat.conj().T))<1e-10
    print('polynomial' if poly else 'exponential', 'grid',nu,M,
          'sum of squared off-diagonal bonds',round(H2,12),'Gram error',np.max(abs(Gram-np.eye(len(Gram)))))
    return Cmat,F
mat,q=integrate(72,288,True)
mat2,q2=integrate(80,300,False)
print('maximum matrix discrepancy',np.max(abs(mat-mat2)), 'log mean discrepancy',abs(q-q2))
print('uniform relative bound on Taylor error',9**(m+1)/factorial(m+1)/(1-9/(m+2)))
assert np.max(abs(mat-mat2))<1.e-9
print('mean(log Z)/3',q2,'log(mean Z)/3',log(mat2[0,0].real)/N)
print('degree    dimension    log(lambda)/3')
prev=np.inf
for d in range(dmax+1):
    k=np.count_nonzero(levels<=d)
    C=mat[:k,:k]
    vals,vecs=eigh(C)
    assert vals.min()>0
    p=abs(vecs[0,:])**2
    lam=brentq(lambda v:2*v*np.sum(p/(vals+v))-1,0,2*vals.max())
    if d<=3:
        T=C.copy();T[1:]*=-1
        check=np.linalg.eigvals(T)
        assert sum(check.real>0)==1 and abs(check.real.max()-lam)<1e-9
    print('%4d %12d %18.12f'%(d,k,log(lam)/N))
    assert lam<=prev+1e-9
    prev=lam
