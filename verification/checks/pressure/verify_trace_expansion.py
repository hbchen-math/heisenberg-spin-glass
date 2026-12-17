"""Independent floating point checks of the second-order shift and the oriented cycle derivative."""
import numpy as np
from scipy.special import logsumexp
from numpy.polynomial.hermite import hermgauss

def gaussians(cov, count=8):
    x,p=hermgauss(count)
    x=np.sqrt(2)*x
    p=p/np.sqrt(np.pi)
    rows=np.stack(np.meshgrid(x,x,x),axis=-1).reshape((-1,3))
    weights=np.prod(np.stack(np.meshgrid(p,p,p),axis=-1),axis=-1).reshape(-1)
    return rows@np.linalg.cholesky(cov).T, np.log(weights)

def shift_check():
    W=np.array([[.15,.04,.006],[.04,.19,-.02],[.006,-.02,.05]])
    A=np.array([[.1,.01,.02],[.01,.12,.008],[.02,.008,.09]])
    n=np.array([3.,-2.,5.]); n/=np.linalg.norm(n)
    P=np.eye(3)-np.outer(n,n)
    Y,Wweight=gaussians(W)
    Z,Aweight=gaussians(A)
    def B(X):
        return np.trace(P@X@P@X)
    for u in (0.,.37,1.):
        Lambda=W+u*A
        l0=-(n@Lambda@n)/2
        l1=np.trace(P@(W+A))
        l2=B(W+A)-(1-u)*B(A)
        errors=[]
        for r in (10.,30.,100.,300.):
            h=r*n-Lambda@n
            v=np.linalg.norm(h[None,None,:]+Y[:,None,:]+Z[None,:,:],axis=-1)
            step=logsumexp(np.logaddexp(v,-v)+Wweight[:,None],axis=0)
            f=logsumexp(Aweight+u*step)/u if u else np.exp(Aweight)@step
            errors.append(abs((2*r)**2*(f-r-l0-l1/(2*r))-l2))
        print("shift",u,errors)
        assert errors[-1]<.0002 and errors[-1]<.1*errors[0]

def cycle_check():
    S=np.array([[-.7,.14],[.14,1.3]])
    lam,mu=np.linalg.eigvalsh(S)
    J=np.array([[0.,-1.],[1.,0.]])
    for l in range(1,10):
        actual=sum(np.trace(J@np.linalg.matrix_power(S,j)@J@np.linalg.matrix_power(S,l-1-j)) for j in range(l))
        predicted=-2*sum(lam**j*mu**(l-1-j) for j in range(l))
        assert abs(actual-predicted)<1.e-10
    print("oriented cycle derivatives passed for lengths 1 to 9")
if __name__=="__main__":
    shift_check()
    cycle_check()
