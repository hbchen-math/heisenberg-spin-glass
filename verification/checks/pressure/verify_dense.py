"""Reproducible finite algebra checks. They do not test any asymptotic input."""
import numpy as np
from numpy.linalg import eigh, norm, inv

rng = np.random.default_rng(153163)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])
I = np.eye(2)

def adj(x):
    return x.conj().T

def rand(n):
    return rng.normal(size=(n,n)) + 1j * rng.normal(size=(n,n))

def faithful(n):
    a = rand(n)
    g = adj(a) @ a + np.eye(n)
    return g / np.trace(g)

def power(g,t):
    vals, U = eigh(g)
    return (U * vals**t) @ adj(U)

def filt(g,B,s):
    vals,U = eigh(g)
    return U @ ((adj(U) @ B @ U) * vals[:,None]/(vals[:,None]+s*vals[None,:])) @ adj(U)

def T(g,A,B,z):
    return np.trace(power(g,1-z) @ adj(A) @ power(g,z) @ B)

def check(err,tol,name):
    print(f"{name:45s} {err:.3e}")
    assert err < tol

dual = 0.
excess = 0.
mid = 0.
for i in range(60):
    n=4
    s = np.exp(rng.normal())
    g = faithful(n)
    V = power(g,.5)
    B = rand(n)
    F = filt(g,B,s)
    R = inv(V) @ F @ V
    dual = max(dual, norm(F @ V - V @ R),norm(adj(B-F) @ V - s*V @ adj(R)))
    d = rand(n)
    residual = norm((d-F) @ V)**2 + norm(adj(d-F) @ V)**2/s
    j = lambda w:norm(w @ V)**2 + norm(adj(B-w) @ V)**2/s
    excess = max(excess, abs(j(d)-j(F)-residual))
    A,B=np.kron(Y,I),np.kron(X,I)
    r=rng.normal()
    Vr=power(g,.5+1j*r)
    left=power(g,-1j*r)@A@power(g,1j*r)
    mid=max(mid, abs(T(g,A,B,.5+1j*r)-np.vdot(Vr,A@Vr@B)),
          abs(T(g,A,B,.5+1j*r)-np.vdot(V,left@V@B)))
check(dual, 1e-10, "Right and left witnesses")
check(excess,1e-10,"Quadratic excess")
check(mid,1e-10,"Two midpoint formulas with complex Pauli")

inverse=0.
for i in range(60):
    a0 = rng.normal(size=(3,3))
    La = .5*np.eye(3)+a0.T@a0/20
    A = La + .01*(a0.T+a0)
    U = rand(3).real * .05
    U = (U + U.T)/2.
    T0 = inv(inv(La)+U)
    d=inv(La)@(A-La)@inv(La)
    alt = T0 + T0 @ d @ inv(np.eye(3) - (T0-La) @ d) @ T0
    inverse=max(inverse,norm(alt-inv(inv(A)+U)))
check(inverse,1e-10,"Matrix inverse expansion before averaging")

h=.77
P=np.kron(np.kron(X,X),X)
mark=np.kron(np.kron(Z,I),I)
g=(np.eye(8)+np.tanh(h)*P)/8
red=np.trace(g.reshape(4,2,4,2),axis1=1,axis2=3)
parity=max(abs(T(g,mark,mark,z)-np.cosh((1-2*z)*h)/np.cosh(h)) for z in [.5,.5+.32j,.13,1j])
check(parity,1e-10,"Mesoscopic parity formula")
check(norm(red-np.eye(4)/4),1e-10,"One erased spin restores maximal mixing")
