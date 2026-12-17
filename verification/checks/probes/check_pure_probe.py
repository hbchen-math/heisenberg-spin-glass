"""Enumerate all contraction patterns of the deterministic block seed. Floating-point cross-checks follow."""
import itertools
import math
import numpy as np

# A lifted variable q represents z=sqrt(2)*q. The integer list repeats zero four times.
alphabet = (0,0,0,0,1,1j,-1,-1j)
def wick(q,a,b):
    if a == b == 0:
        return 1
    return sum((-1)**r * math.comb(a,r)*math.comb(b,r)*math.factorial(r)
               * 2.**((a+b-2*r)/2) * q**(a-r)*complex(q).conjugate()**(b-r)
               for r in range(min(a,b)+1))

def verify_chaos():
    sets = []
    for idx in itertools.product(range(4),repeat=4):
        if idx not in sets:
            pattern=tuple(list(dict.fromkeys(idx)).index(x) for x in idx)
            if pattern not in sets: sets.append(pattern)
    assert len(sets)==15
    max_abs=0
    for i,k,j,l in sets:
        mean=0
        for q in itertools.product(alphabet,repeat=1+max(i,k,j,l)):
            x=lambda a,b: 2*q[a]*complex(q[b]).conjugate()-(a==b)
            val=x(i,j)*x(k,l) - (i==l)*(k==j) - x(i,l)*(k==j) - x(k,j)*(i==l)
            fact=math.prod(wick(q[t],(i,k).count(t),(j,l).count(t)) for t in set((i,k,j,l)))
            assert abs(val-fact)<1e-12
            max_abs=max(max_abs,abs(val))
            mean+=val
        assert mean==0
    print("Exact centering on all",len(sets),"equality patterns. Max absolute Wick entry",max_abs)

def verify_collision():
    rng=np.random.default_rng(37734)
    for d in (2,4,8):
        a=rng.normal(size=(2*d,3*d))+1j*rng.normal(size=(2*d,3*d))
        a=a@a.conj().T
        a/=np.trace(a)
        r=np.einsum('ikjk->ij',a.reshape(d,2,d,2))
        p=np.trace(r@r).real
        def on_S(m,t):
            w,u=np.linalg.eigh(m)
            return np.kron((u*(w**t))@u.conj().T,np.eye(2))
        h=on_S(r,.5)
        rho=h@a@h/p
        sr=np.einsum('ikjk->ij',rho.reshape(d,2,d,2))
        assert np.linalg.norm(sr-r@r/p)<1e-10
        b=on_S(sr,-.25)
        cond=b@rho@b
        assert abs(np.trace(cond@cond)-np.trace(a@a)/p)<1e-10
    print("Collision-purity ratio at three small dimensions within 1e-10.")

verify_chaos()
verify_collision()
