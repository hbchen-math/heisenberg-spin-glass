if not __debug__:
    raise RuntimeError("Run with assertions enabled")
from mpmath import iv as I
I.dps = 24
s = I.mpf(0)
for k in range(1600):
    z = I.mpf(2*k+1-1600)/200
    x = (I.mpf('1.19568')*z+I.mpf('1.9'))/2
    s += I.log(I.exp(x)+I.exp(-x))*I.exp(-z*z/2)
assert s/(100*I.sqrt(2*I.pi)) < I.mpf('1.17522')
print("O115. Midpoint sum", s/(100*I.sqrt(2*I.pi)), "below 1.17522.")
