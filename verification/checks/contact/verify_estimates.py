"""Rational comparisons for the three bounds of O020, O042 and O075."""
from fractions import Fraction as F

# Contact. Upper roots and monotonicity bounds in the table.
def p(l, v):
    return v - 1 + F(".688")*l*v**2 - F(".08")*l**2*v**3 - F(".08")*l
assert p(F('1.65'), F('.67')) < 0 < p(1, F('.74'))
for row in """4.802 .693660 .999704 .693454 -.001284
4.85 .691329 1.016362 .702641 .071001
4.9 .688935 1.033834 .712244 .147328
5 .684254 1.069147 .731569 .303164
5.029 .682923 1.079482 .737203 .349151
5.13 .678380 1.115804 .756939 .512119""".splitlines():
    b,v,h,k,w=map(F,row.split())
    l=b*b/16
    assert p(l,v)>0 and l*v<h and l*v*v<k and 3*(l-1/v)<w
assert l*l*F(53,144)<1
x=F('.2565')
assert 1+x+x*x/2+x**3/(6*(1-x/4))<F('1.293')
assert (2*x)**2/(6*(1-(2*x)**2/20))<F('.045')
z=F('.757')*(1+2*F('.293')/3)+F('1.65')*F('.045')*(F(1,2)+2*F('.293')/5)
assert z<F('.951')
print('Upper bound for contact integral',float(z))

# Frequency. Scalar sums from the spectral inequality.
N = 17**2 * 27648 * 10**14
M = 4 * 100000 * 4 * 31415926**2
U = 10**10
S = T = 0
for j in range(1,33):
    l,h=0,U
    while h-l>1:
        k=(l+h)//2
        if M*j*j*k*U >= N*(U-k)**2:
            h=k
        else:
            l=k
    S+=h
    T+=h*h
assert (S,T)==(5468973704,8750958272496259130)
c=F(N,M)
u=(1+2*(F(S,U)+c/F('32.5')))/F('8.5')
v=(1+2*(F(T,U**2)+c**2/(3*F('32.5')**3)))/F('8.5')+u/2
assert u<F('.249993') and v<F('.263235')
print('Spectral upper bounds',float(u),float(v))

# Reality. The numerator is the output from the separate C++ certificate.
a=F(627906269796291287123,512**3*10**14)
assert a<F('.2163')**2 and F('.2163')*F('8.6')**2<16
print('Four-point bound',float(a)**.5)
