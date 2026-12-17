"""Small-size normalization and sign checks. Requires NumPy and SciPy."""
import itertools
import math
import numpy as np
from scipy.linalg import eigvalsh, expm
from scipy.special import logsumexp

rng = np.random.default_rng(71652)
print("n\trank\tprojector_error\tcompression_error\tedge_error\tlog_trace_error")
for n in range(1, 6):
    M = math.comb(2*n,n)
    subsets = [set(s) for s in itertools.combinations(range(2*n),n)]
    eps = np.array([[2*(i in s)-1 for i in range(2*n)] for s in subsets])
    P = np.array([[(-1)**len(a-b)/((n+1)*math.comb(n,len(a-b)))
                   for b in subsets] for a in subsets])
    w, V = np.linalg.eigh(P)
    W = V[:,w>.5]
    rank = W.shape[1]
    assert rank == M//(n+1)
    H = np.zeros((2**n,2**n))
    D = np.zeros(M)
    for i,j in itertools.combinations(range(n),2):
        Jij = rng.normal()/np.sqrt(n)
        for s in range(2**n):
            f = ((s>>i)^(s>>j))&1
            t = s^(f<<i)^(f<<j)
            H[s,s] -= Jij/4
            H[t,s] += Jij/2
        D += .75*Jij*(eps[:,i]*eps[:,j]+eps[:,i+n]*eps[:,j+n])
    K = W.T @ (D[:,None]*W)
    pair = np.kron(H,np.eye(2**n))+np.kron(np.eye(2**n),H)
    ix = np.array([sum(1<<i for i in s) for s in subsets])
    spe = eigvalsh(H)
    spe2 = eigvalsh(K)
    ep = np.linalg.norm(P@P-P)
    ec = np.linalg.norm(W.T@pair[np.ix_(ix,ix)]@W-K)
    ee = abs(2*spe[-1]-spe2[-1])
    e2 = logsumexp(1.7*spe)*2-logsumexp(1.7*spe2)
    print(n,rank,'%.3g'%ep,'%.3g'%ec,'%.3g'%ee,'%.8g'%e2,sep='\t')
    assert max(ep,ec,ee)<1e-10
    assert -1e-10 < e2 < 3*np.log(n+1)+1e-10

n=6
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
def axis(M):
    return [np.kron(np.eye(2**i),np.kron(M,np.eye(2**(n-i-1)))) for i in range(n)]
x,y,z=map(axis,[X,Y,Z])
J=np.triu(rng.normal(size=(n,n))/np.sqrt(n),1)
H=sum(J[i,j]*(x[i]@x[j]+y[i]@y[j]+z[i]@z[j])
      for i,j in itertools.combinations(range(n),2))
A,B,C=range(2),range(2,4),range(4,6)
f={i:np.clip(sum(J[i,l]*np.diag(z[l]) for l in C),-1,1) for i in A}
K=sum(J[i,j]*np.diag(f[i])@x[i]@y[j] for i in A for j in B)
assert np.linalg.norm(K-K.conj().T)<1e-10
lin=sum(2*J[i,j]**2*f[i]*np.diag(z[i]-z[j]) for i in A for j in B)
err=np.max(np.abs(-1j*np.diag(K@H-H@K)-lin))
print("maximum rotation derivative error",err)
assert err<1e-10
