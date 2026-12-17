"""Exact moment checks for P230.
Assumes verify_two_loops.py has certified the row k over [1.2,1.7].
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions.")
k=(53,55,58,61,63,66,67,66,65,64,62,60,58,55,53,51,
   49,47,45,44,42,40,39,37,35,34,32,31,30,29,29,29)
assert len(k)==32 and min(k)==29
def moment(n):
    t=2*n+1
    return F(sum(c*((32-j)**t-(31-j)**t) for j,c in enumerate(k)),1000*32**t)
assert moment(0)>F('.05835')-F('.00015')-F('.01025')
m,n=min((moment(i)+F('.00015')*(2*i+1),i) for i in range(1,100))
assert m>F('.05835')
assert F('.029')+F('.00015')*201>F('.05835')
assert F('.00015')*(F('4.18')-F('1.20'))+F('.01025')*F('.005')<F('.00050')
print("Constant",moment(0),"minimum adjusted nonconstant moment",m,"at n",n)
print("All weighted two-loop checks passed.")
