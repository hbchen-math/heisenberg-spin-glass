"""Finite consistency checks. Run with Python 3, NumPy and SciPy."""
import itertools
import numpy as np
from scipy.linalg import expm
sig=[np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
rng=np.random.default_rng(83214)
def tensor(indices):
    out=np.ones((1,1))
    for a in indices:
        out=np.kron(out,sig[a])
    return out
def embed(n,i,a):
    return tensor([a if k==i else 0 for k in range(n)])
def direct(J,I):
    d=2**len(I)
    h=np.zeros((d,d),complex)
    for i,j in itertools.combinations(range(len(I)),2):
        for a in (1,2,3):
            h+=J[I[i],I[j]]*embed(len(I),i,a)@embed(len(I),j,a)
    return h
n=3
J=np.array([[0,.43,-.36],[.43,0,.54],[-.36,.54,0.]])
g=.91
# Reconstruct the cell maps without forming a stacked state.
# Integrate each layer separately by trapezoidal quadrature on the circle.
def log_D(I,L,m=18):
    d=2**len(I)
    pots=[]
    for a in (1,2,3):
        h=np.zeros((d*d,d*d),complex)
        for phases in itertools.product(2*np.exp(2j*np.pi*np.arange(m)/m),repeat=n-len(I)):
            vec=iter(phases)
            zz=[embed(len(I),I.index(i),a) if i in I else next(vec)*np.eye(d) for i in range(n)]
            A=sum(J[i,j]*zz[i]@zz[j] for i,j in itertools.combinations(range(n),2))
            F=expm((g/(4*L))*A)
            h+=np.kron(F.conj(),F)
        pots.append(h/m**(n-len(I)))
    cell=pots[0]@pots[1]@pots[2]@pots[2]@pots[1]@pots[0]
    u=np.eye(d).ravel()
    return np.log((u@np.linalg.matrix_power(cell,L)@u).real/d)
Ilist=[I for k in range(n+1) for I in itertools.combinations(range(n),k)]
exact=np.array([np.log(np.trace(expm(g*direct(J,I))).real/(2**len(I))) for I in Ilist])
print('Circle experiment. n=3, g=.91. Error per original site')
for L in (1,2,4,8,16,32):
    data=np.array([log_D(I,L) for I in Ilist])
    log_ratio=data-data[0]
    print('%3d %16.9g %16.9g'%(L,np.max(abs(log_ratio-exact))/n,abs(log_ratio[-1]-exact[-1])/n))
print('Quartic elimination, n=3. Tests of the completed square and lower bound.')
h=direct(J,tuple(range(n)))
d=len(h)
paulis=np.array([tensor(ind) for ind in itertools.product(range(4),repeat=n)])
werr=0.
best=-np.inf
for i in range(50):
    v=rng.normal(size=len(paulis))
    B=np.einsum('a,aij->ij',v/np.linalg.norm(v),paulis)
    for j in range(n+1):
        t=n*2.**j
        Y=np.linalg.solve(np.eye(d)+B@B/t,B)
        r=np.trace(B@Y).real/d
        P=B@Y
        coef=np.einsum('aij,ji->a',paulis,P)/d
        loss=np.linalg.norm(B-Y)**2/d+np.linalg.norm(coef)**2/t
        werr=max(werr,abs(1-r-loss))
        score=np.log(2)+g*np.trace(h@B@B).real/(d*n)-np.log(t)/n-(2+48*g)*loss
        best=max(best,score)
truth=np.log(2)+exact[-1]/n
print('Largest algebraic error',werr,'best random score',best,'pressure',truth)
assert werr<1.e-12 and best<=truth+1.e-10
