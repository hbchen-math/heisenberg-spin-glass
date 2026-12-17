"""Numerical checks for the finite matrix identities in Chapter 23."""
import itertools
import numpy as np
from functools import reduce
rng=np.random.default_rng(48329)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
err_interchange=0.
err_projection=0.
err_square=0.
for n in range(3,7):
    S=np.array([[reduce(np.kron,[axis/2 if i==j else np.eye(2) for j in range(n)]) for axis in [X,Y,Z]] for i in range(n)])
    J=S.sum(0)
    def dot(U,V):
        return (U@V).sum(0)
    I=np.eye(2**n)
    W=np.triu(rng.normal(size=(n,n)),1)/np.sqrt(n)
    W+=W.T
    b=W.sum(0)
    z=(b-b.mean())/(n-2)
    pairs=list(itertools.combinations(range(n),2))
    A=[dot(S[i],S[j]) for i,j in pairs]
    U=[2*V+I/2 for V in A]
    H=sum(W[i,j]*v for (i,j),v in zip(pairs,A))
    H0=W[np.triu_indices(n,1)].mean()*sum(A)
    H1=sum((z[i]+z[j])*v for (i,j),v in zip(pairs,A))
    H2=H-H1-H0
    B=[dot(S[i],J)-0.75*I for i in range(n)]
    err_square=max(err_square,np.linalg.norm(sum(x@x for x in B)-((n/4-1)*dot(J,J)+9*n/16*I)))
    D=[H-v@H@v for v in U]
    err_projection=max(err_projection,np.linalg.norm(sum(D)-n*H1-2*(n-1)*H2))
    for (i,j),v in zip(pairs,D):
        idx=[k for k in range(n) if k!=i and k!=j]
        F=sum((W[i,k]-W[j,k])*S[k] for k in idx)
        residual=dot(F,F)-sum((W[i,k]-W[j,k])**2*dot(S[i]+S[j],S[k]) for k in idx)-v@v
        err_interchange=max(err_interchange,-np.linalg.eigvalsh(residual).min())
print("largest negative part of the interchange matrix inequality",err_interchange)
print("maximum transposition Laplacian residual",err_projection)
print("maximum row square residual",err_square)
assert max(err_interchange,err_projection,err_square)<1e-10
