"""Supplementary exact algebra tests for three analytic comparisons.

These finite checks illustrate the noncommuting identities. The proofs of the
identities, conditional estimates and approximation arguments are given in the corresponding proofs.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import factorial
from random import Random

if not __debug__:
    raise RuntimeError("Assertions required.")

def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))

def mult(a,x):
    return tuple(a*u for u in x)

def minus(x,y):
    return plus(x,mult(-1,y))

def mul(x,y):
    return tuple(sum(x[3*i+k]*y[3*k+j] for k in range(3))
                 for i in range(3) for j in range(3))
def tr(x):
    return sum(x[::4])

def tr3(x,y,z):
    return tr(mul(x,mul(y,z)))

def bracket(x,y):
    return minus(mul(x,y),mul(y,x))

def rotation():
    J=((0,0,0,0,0,-1,0,1,0),(0,0,1,0,0,0,-1,0,0),(0,-1,0,1,0,0,0,0,0))
    basis=((1,0,0,0,-1,0,0,0,0),(0,0,0,0,1,0,0,0,-1),
           (0,1,0,1,0,0,0,0,0),(0,0,1,0,0,0,1,0,0),(0,0,0,0,0,1,0,1,0))
    for X in basis:
        assert tuple(map(sum,zip(*(bracket(j,bracket(j,X)) for j in J))))==mult(-6,X)
    v=F('.92')
    assert F('.218')*(1+v/7)<F('.19')*(1+v/3)
    assert F('.343')*(1+v/9)<F('.294')*(1+v/3)
    assert F('.19')**2+F('.245')**2<F('.311')**2
    assert F('.294')**2+F('.211')**2<F('.363')**2
    assert 9*F('.2')**2<9*(F('.245')**2-F('.02'))<F('.601')**2
    assert 3*F('.363')==F('1.089')
    print("Casimir and mixed rotation constants passed.")

def ordered():
    rng=Random(20261215)
    matrices=[(0,)*9]
    for i in range(9):
        z=tuple(rng.randint(-5,5) for j in range(3))
        matrices.append(plus(matrices[-1],tuple(a*b for a,b in product(z,z))))
    count=0
    for X,Y,Z in combinations_with_replacement(matrices,3):
        assert tr3(X,X,Y)<=tr3(Y,Y,X)<=tr3(Y,Y,Y)
        assert tr3(minus(Y,X),minus(Y,X),minus(Z,Y))>=0
        T=3*tr3(Y,Y,Z)-tr3(Y,Y,Y)+tr3(X,X,Z)-3*tr3(X,X,Y)
        A=2*tr3(Y,Y,minus(Z,X))
        assert T>=A>=0
        assert T-A+2*tr3(X,X,Y)==2*tr3(X,Y,Z)+tr3(minus(Y,X),minus(Y,X),minus(Z,Y))
        count+=1
    for X,Y in combinations_with_replacement(matrices,2):
        lhs=plus(mul(Y,mul(minus(Y,X),Y)),plus(mul(X,mul(X,Y)),mul(Y,mul(X,X))))
        rhs=minus(plus(mul(X,mul(X,X)),mul(Y,mul(Y,Y))),mul(minus(Y,X),mul(X,minus(Y,X))))
        assert lhs==rhs
    print(count,"ordered tests allowing noncommuting matrices, and all two-cut identities, passed.")

if __name__=="__main__":
    rotation()
    ordered()
