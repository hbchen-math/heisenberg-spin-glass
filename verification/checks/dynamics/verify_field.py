"""Finite matrix check of the field identity in Theorem 5.3. NumPy only."""
from itertools import product
import numpy as np
rng = np.random.default_rng(24601)
N = 4
identity = np.eye(2**N)
spin = 0.5*np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
epsilon = np.array([1,1,-1,-1])
classes = np.array([0,1,0,1])
x = np.array([[.1,-.2,.03],[-.25,.09,.22]])[classes]
kappa = 8.3
beta = 11.0
lam = .46
J = np.triu(rng.normal(size=(N,N)),1)
J = (J+J.T)*beta*np.sqrt((1+lam*np.outer(epsilon,epsilon))/N)
S = np.array([[np.kron(np.eye(2**i),np.kron(s,np.eye(2**(N-1-i)))) for s in spin] for i in range(N)])
Y = S-x[:,:,None,None]*identity
H = np.zeros_like(identity,dtype=complex)
for i,j,a in product(range(N),range(N),range(3)):
    H += (.5*J[i,j]-kappa/N*(classes[i]==classes[j])*(1+epsilon[i]*epsilon[j]))*(Y[i,a] @ Y[j,a])
n = (classes[:,None]==classes[None,:]).sum(axis=1)
P = np.einsum('i,icmn->cmn',J@epsilon-2*kappa*(n-2)*epsilon/N,Y)/N
comm = lambda A,B: A@B-B@A
errors = []
for a,b in product(range(3),repeat=2):
    X1 = sum(epsilon[i]*comm(H,Y[i,a])@Y[i,b] for i in range(N))/N
    M = sum(epsilon[i]*x[i,b]*S[i,a] for i in range(N))/N
    rhs = np.einsum('c,cmn->mn',np.cross(np.eye(3)[a],np.eye(3)[b]),P)/4+1j*comm(H,M)
    errors.append(np.linalg.norm((X1-X1.conj().T)/(2j)-rhs,2))
print('Max operator norm residual',max(errors))
assert max(errors) < 1e-11
