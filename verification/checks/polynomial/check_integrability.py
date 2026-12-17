"""Check sign partitions against floating-point diagonalization at small sizes."""
from collections import Counter
from itertools import product, combinations
from functools import lru_cache
import math
import numpy as np


def words(k, prefix=(0,)):
    """Restricted-growth endpoint partitions, keeping endpoints disjoint."""
    if len(prefix)==4*k:
        edges = Counter(tuple(sorted(prefix[i:i+2])) for i in range(0,len(prefix),2))
        if all(num%2==0 for num in edges.values()):
            yield prefix
        return
    for nxt in range(max(prefix)+2):
        if len(prefix)%2 and nxt==prefix[-1]:
            continue
        yield from words(k,prefix+(nxt,))


def pauli_product(a,b):
    if not a or not b:
        return a+b,1
    if a==b:
        return 0,1
    return 6-a-b, 1j if b-a in (1,-2) else -1j


@lru_cache(None)
def table(k,weights):
    j=len(weights)
    positions=list(product(range(j),[1,2,3]))
    assignments=list(product(positions,repeat=2*k))
    result=Counter()
    for partition in words(k):
        v=max(partition)+1
        for labels in assignments:
            axes=[0]*(v*j)
            coeff=1
            for q,(color,axis) in enumerate(labels):
                coeff*=weights[color]
                for u in partition[2*q:2*q+2]:
                    idx=u*j+color
                    axes[idx],c=pauli_product(axes[idx],axis)
                    coeff*=c
            if not any(axes):
                assert coeff.imag==0
                result[v]+=int(coeff.real)
    return dict(result)


paulis = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])


@lru_cache(None)
def spectra(n):
    sites=np.array([[np.kron(np.eye(2**i),np.kron(s,np.eye(2**(n-i-1)))) for s in paulis]
                    for i in range(n)])
    bonds = np.array([sum(sites[i]@sites[j])/4/np.sqrt(n) for i,j in combinations(range(n),2)])
    return [np.linalg.eigvalsh(np.einsum('e,eij->ij',signs,bonds))
            for signs in product((-1,1),repeat=len(bonds))]


def verify(k,weights,n):
    def falling(n,v):
        return math.prod(n-i for i in range(v))
    ans=sum(c*falling(n,v) for v,c in table(k,weights).items())/(8**(2*k)*n**k)
    def moment(e):
        combined = np.zeros(1)
        for w in weights:
            combined=np.add.outer(combined,e*w).ravel()
        return np.mean(combined**(2*k))
    direct=np.mean([moment(e) for e in spectra(n)])
    return abs(ans-direct)


if __name__=='__main__':
    errors=[]
    for w in [(1,),(1,1),(1,2)]:
        for k in [1,2]:
            print('weights',w,'order',2*k,'partition sums',table(k,w))
            errors.extend(verify(k,w,n) for n in (2,3,4))
    print('Maximum raw moment error in',len(errors),'comparisons:',max(errors))
    assert max(errors)<1e-11
