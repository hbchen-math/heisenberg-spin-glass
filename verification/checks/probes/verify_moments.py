"""Exact rational checks for Lemma 2.2 in T062.
Run with Python 3 and SymPy, keeping assertions enabled.
The script uses q for r in T062 and u for the frequency vector alpha.
"""
import sympy as sp

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

p,q=sp.Rational(1,100),10
x=sp.Symbol('x'); a=sp.Rational(53,200)*(1+x)**2;b=sp.Rational(11,200)*(1-sp.Rational(3,2)*x)**2;d=a+b
u=sp.Matrix([sp.Rational(6,5),4,9])
W=sp.Matrix(sp.symbols('w0:3')); H=sp.Matrix(sp.symbols('v0:3')); J=sp.Matrix(sp.symbols('j0:3'))
w=W+x*H+x*x*J
L=sp.Matrix(3,3,lambda i,j:1/(u[i]+u[j]))
K=2*sum(w[i]/u[i] for i in range(3)); E=2*w.dot(L*w)
C=2*d*K+E+p*a*a+q*(d*d-a*a)
V=6*w.dot((L*w).applyfunc(lambda z:z**2))+3*d*K*K+3*K*(p*a*a+q*(d*d-a*a))+p*p*a**3+3*p*a*a*q*b+3*a*q*q*b*b+q*q*b**3
F=[sum(w)+d-1,w.dot(u)-4*C,w.dot(u.applyfunc(lambda z:z**2))-8*(1+V)]
Fp=[sp.Poly(f,x) for f in F]
vars=list(W)+list(H)+list(J)
Ffull=[f.nth(j) for j in range(3) for f in Fp]
c=list(map(sp.Rational,['.0962735028637055','.4975383016277909','.0861881955085037','-.1836871532303431','.0384097499408447','-.2197225967105015','.4362595855569181','-1.2075834839937750','.3825738984368569']))
R=sp.Rational(1,10**10)
P=sp.Matrix(Ffull)
U=dict(zip(vars,c))
DF=P.jacobian(vars).subs(U)
M=DF.inv()
B=max(sum(abs(a)*sum(m)*(sum(m)-1)*sp.Rational(2)**(sum(m)-2) for m,a in sp.Poly(f,*vars).terms()) for f in P)
nM=M.norm(sp.oo)  # sympy max abs row sum
assert nM == max(sum(abs(a) for a in M.row(i)) for i in range(M.rows))
e=(M*P.subs(U)).norm(sp.oo)
assert e < sp.Rational(1,10**14) and R*nM*B < sp.Rational(1,2)
assert nM <= 3 and B <= 3018
print('Center correction below 1e-14:',e<sp.Rational(1,10**14))
print('Bounds for inverse norm and 2nd derivative:',sp.ceiling(nM),sp.ceiling(B))
def bounds(expr,lo,hi):
    val=expr.subs(U) if hasattr(expr,'subs') else expr
    mag=sum(abs(a)*sum(m)*sp.Rational(2)**(sum(m)-1) for m,a in sp.Poly(expr,*vars).terms())
    assert val-R*mag>sp.Rational(lo) and val+R*mag<sp.Rational(hi)
for i in range(3):
    bounds(W[i],'.08','.51')
bounds(J[0],'.43','.44');bounds(J[1],'-1.21','-1.20');bounds(J[2],'.38','.39')
bounds(J.dot(u),'-.87','-.86')
bounds(2*sum(J[i]/u[i] for i in range(3)),'.208','.209')
z=2*sum((c[6+i]-R-(abs(c[3+i])+R)**2/(4*(c[i]-R)))/u[i] for i in range(3))
assert z>sp.Rational('.030')
bounds((K+p*a+q*b).subs(x,0),'.98','.982')
bounds((u.dot(W))/4,'.72','.721')
Wu=sp.Matrix([W[i]*u[i] for i in range(3)])
bounds(sp.Rational(2,7)*W.dot(u.applyfunc(lambda v:v**2))-2*Wu.dot(L*Wu),'2.55','2.56')
print('All rational certificate inequalities passed.')
