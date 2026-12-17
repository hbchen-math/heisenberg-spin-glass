"""Finite checks of the repeated-swap likelihood formula. Requires NumPy."""
from itertools import product
import numpy as np

def swap(n, i, j):
    perm = np.arange(1 << n)
    mask = ((perm >> i) ^ (perm >> j)) & 1
    perm = perm ^ (mask << i) ^ (mask << j)
    return np.eye(len(perm))[perm]

def check(n=4, beta=2.0):
    edges = [(0,1),(2,3),(1,2),(0,3),(0,2),(1,3)]
    b=len(edges)
    d=2*b//n
    eye=np.eye(2**n)
    swaps=[swap(n,*e) for e in edges]
    values=[]
    for m in [2,4,8,16,32,64]:
        theta=beta/(2*m*np.sqrt(d))
        results=[]
        for eps in product([-1,1],repeat=b):
            H=sum(s*U for s,U in zip(eps,swaps))/(2*np.sqrt(d))
            p=np.log(np.exp(beta*np.linalg.eigvalsh(H)).sum())/n
            F=eye.copy()
            for s,U in zip(eps,swaps):
                F=F@(np.cosh(theta/2)*eye+s*np.sinh(theta/2)*U)
            S=F@F.T
            R=np.linalg.matrix_power(S,m)
            z=np.trace(R)
            rho=R/z
            lam=np.linalg.eigvalsh(rho)
            var=(beta*np.trace(rho@H)-np.dot(lam,np.log(lam)))/n
            logQ=np.log(z)-n*np.log(2)-m*b*np.log(2*np.cosh(theta))
            KL=-b*np.log(2)-logQ
            likelihood=np.log(2)+d/2*((m-1)*np.log(2)+m*np.log(np.cosh(theta)))-KL/n
            assert abs(likelihood-np.log(z)/n)<1e-11
            if m==2:
                branch=eye.copy()
                for i in list(range(b))+list(reversed(range(b))):
                    kraus=(np.cosh(theta/2)*eye+eps[i]*np.sinh(theta/2)*swaps[i])/np.sqrt(2*np.cosh(theta))
                    branch=kraus@branch
                assert abs(np.log(np.trace(branch@branch.T)/2**n)-logQ)<1e-12
            assert p-var>=-1e-11
            results.append((p,likelihood,var))
        p,J,V=np.mean(results,axis=0)
        print('m=%2d  p=%.10f  J=%.10f  J-p=%9.3g  p-trial=%9.3g'%(m,p,J,J-p,p-V))
        values.append(J-p)
    assert all(3.8<x/y<4.2 for x,y in zip(values[2:],values[3:]))
if __name__=='__main__':
    check()
