"""Exact pair-law and triangle checks. No simulation or asymptotic approximations."""
from fractions import Fraction as R
from collections import defaultdict
from itertools import product
A,B,C,D=((-2,1),(-2,2),(-1,1),(-1,2))
def p(X):
    return R(X[1],X[1]-X[0])
def joint(X,Y,cross=False):
    m=defaultdict(R)
    for i,j in product(range(2),repeat=2):
        a,b=(0,p(X),1)[i:i+2]
        c,d=(0,p(Y),1)[j:j+2]
        m[tuple(sorted([X[i],Y[j]]))]+= (b-a)*(d-c) if cross else max(0,min(b,d)-max(a,c))
    return {x:k for x,k in m.items() if k}
def mix(terms):
    m=defaultdict(R)
    for k,law in terms:
        for x,y in law.items():
            m[x]+=k*y
    return dict(m)
u=mix([(8,joint(A,B)),(12,joint(A,C))])
v=mix([(3,joint(A,A,True)),(7,joint(A,A)),(6,joint(A,D)),(4,joint(B,C))])
assert u==v and sum(u.values())==20
print('common conditional distribution of the unordered pair')
for pair,weight in sorted(u.items()):
    print(pair,weight/20)
# Probability estimate from a specific order of creation of three new fine blocks
a,b=R(1,4),R(3,4)
alpha=a+(b-a)*p(A)
u=a/b
v=alpha/b
p3=b*b*(1-u)*(2-u)/2
split=(1-v)*(v-u)/((1-u)*(2-u))
lower=R(3,20)*p3*split**2
print('positive probability of specified crossing at a=1/4,b=3/4',lower)
assert lower>0
