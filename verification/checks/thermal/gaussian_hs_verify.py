# A067, Lemma 3.1. Certify the exponential polynomial bounds for the free radial Pauli Hessian.
"""Exact exponential polynomial verification for the free radial Pauli Hessian."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")
from collections import defaultdict
from fractions import Fraction as Fr
from math import factorial
class E:
 def __init__(self, value):
  if isinstance(value,E): self.P=value.P
  elif isinstance(value,dict):self.P={k:v for k,v in value.items() if v}
  else:self.P={(0,0,0,0,0,0):Fr(value)} if value else {}
 def __add__(self,other):
  Q=defaultdict(Fr,self.P)
  for k,v in E(other).P.items():Q[k]+=v
  return E(Q)
 __radd__=__add__
 def __neg__(self):return E({k:-v for k,v in self.P.items()})
 def __sub__(self,other):return self+(-E(other))
 def __rsub__(self,other):return E(other)+(-self)
 def __mul__(self,other):
  Q=defaultdict(Fr)
  for i,u in self.P.items():
   for j,v in E(other).P.items():Q[tuple(x+y for x,y in zip(i,j))]+=u*v
  return E(Q)
 __rmul__=__mul__
 def __pow__(self,n):
  assert isinstance(n,int) and n>=0
  if not n:return E(1)
  return self*(self**(n-1))
 def swap(self):
  return E({(a,c,b,m,l,n):v for (a,b,c,m,n,l),v in self.P.items()})
 def evalbound(self,i,j):
  """Set variable i equal to variable j, or to 0 if j is None."""
  Q=defaultdict(Fr)
  for k,v in self.P.items():
   if j is None and k[i]:continue
   new=list(k)
   if j is not None:
    new[j]+=k[i];new[j+3]+=k[i+3]
   new[i]=0;new[i+3]=0
   Q[tuple(new)]+=v
  return E(Q)
 def integrate(self,i,low,high):
  """Antiderivative of monomial times exponential and substitution."""
  Q=defaultdict(Fr)
  for k,v in self.P.items():
   a,z=k[i],k[i+3]
   if not z:
    new=list(k);new[i]+=1
    Q[tuple(new)]+=v*Fr(1,a+1)
   else:
    for d in range(a+1):
     new=list(k);new[i]-=d
     Q[tuple(new)]+=v*Fr((-1)**d*factorial(a),factorial(a-d)*z**(d+1))
  ant=E(Q)
  return ant.evalbound(i,high)-ant.evalbound(i,low)
 def terms(self):
  assert all(k[1]==k[2]==k[4]==k[5]==0 for k in self.P)
  return {(k[0],k[3]):v for k,v in self.P.items()}
def mon(i):
 return E({tuple(int(j==i) for j in range(6)):Fr(1)})
r,u,v=map(mon,range(3))
def exp(a,b=0,c=0):return E({(0,0,0,a,b,c):Fr(1)})
def cosh(a,b=0,c=0):return Fr(1,2)*(exp(a,b,c)+exp(-a,-b,-c))
def sinh(a,b=0,c=0):return Fr(1,2)*(exp(a,b,c)-exp(-a,-b,-c))
C,S=cosh(1),sinh(1)
D=r**2+2*C**2*S**2
G=(v-u)*C*cosh(1,1,-1)-(u+v)*C*cosh(1,-1,-1)+2*(v-u)*C*cosh(1,0,-1)+2*r*sinh(0,1)*sinh(0,0,1)
J=G.integrate(2,1,0)+G.swap().integrate(2,None,1)
V=(r-u)*C*sinh(1,-1)-r*S*cosh(1,-1)
A=2*r**2*(G**2).integrate(2,1,0).integrate(1,None,0)-2*r*(J**2).integrate(1,None,0)+J.integrate(1,None,0)**2
B=r*(V**2).integrate(1,None,0)-V.integrate(1,None,0)**2
def make(a,b,c):
 H=r**2*D**2*(a+b*r**2)**2-C**4*A
 K=c*r*(S*(C**2+r**2)-r*C)*D-C**3*B
 return H,K
def tay(T,n):
 return sum(c*Fr(factorial(n),factorial(n-i))*m**(n-i) for (i,m),c in T.items() if i<=n)
def certify(Z):
 T=Z.terms()
 M=max(m for i,m in T)
 assert M in [8,7] and max(i for i,m in T)<=10
 assert sum(map(abs,T.values()))<200
 assert all(T.get((i,-m),None)==c*(-1)**i for (i,m),c in T.items())
 for n in range(0,768,2):
  t=tay(T,n)
  assert (t==0 if n<6 else t>0)
 assert 200*768**10*7**768*128<8**768
 assert 7*769**10<8*768**10
 top={(i,m):c for (i,m),c in T.items() if m==M}
 if M==8:
  assert top=={(1,8):Fr(1,512),(2,8):Fr(619,57600),
             (3,8):-Fr(1,512),(4,8):Fr(1,12800),(6,8):Fr(1,1638400)}
 else:
  assert top=={(0,7):Fr(1,128),(1,7):Fr(1,12800)}
 print('certificate holds',M,'terms',len(T),'Taylor 6',tay(T,6),'abs sum',sum(map(abs,T.values())))

if __name__=='__main__':
 for Z in make(Fr(2,5),Fr(1,160),Fr(13,100)):certify(Z)
