"""Exact rational checks for P087."""
from fractions import Fraction as F

for left, right, eta, gap, target in [
    (F("1.697"), F("1.75"), F("1.018"), F(".624") * F(".018")**3, F(".01448")),
    (F("1.75"), F("1.775"), F("1.027"), F(".0000138"), F(".02398")),
]:
    slack = target - (eta - 1) / left
    factor = F(3,4)*right**2 * (1 - F(".292")*right**2)
    assert slack > 0 and factor > 0 and factor * slack**2 > gap
    assert 1 / left + target < F(".604")
    assert target < F(".024")
    assert 2*F(".292")*left**2 > 1

g = F("1.775")
s = F("3.151")
D = F(".038")
h = F(".407")
M = F(".668")
u = F(".356")
assert g**2 < s and 7*s*D < 1
x = 2*s*D
assert 0 < x < 5
assert F(3,2)*(x+x**2/2+x**3/6+x**4/(24*(1-x/5))) < h
assert 1-2*F(5,9)*h > 0
assert M > F(".604") and M-F(5,9)*h*M**2 > F(".604")-D
assert h*M < 1
assert g**3/6*F(20,3)*M**4*h/(1+M*h/3)**4 < u
assert 13*s*D*u < 1
assert (1-u)*D == F(".024472") > F(".024")
print("All rational full-support comparisons verified.")

g = F("1.8")
s = g**2
D = F(".042")
h = F(".470")
M = F(".643")
u = F(".356")
slack = F(".0262") - F(".034") / F("1.775")
assert slack > 0 and F(3,4)*s*(1-F(".242")*s)*slack**2 > F(".0000258")
assert 1/F("1.775") + F(".0262") < F(".590")
assert 7*s*D < 1
x = 2*s*D
assert 0 < x < 5
assert F(3,2)*(x+x**2/2+x**3/6+x**4/(24*(1-x/5))) < h
y = M*h/3
assert M*(1+y/3)/(1+y)**2 > F(".590")-D
assert M*y/D*(5+y)/(3*(1+y)**3) > 1
assert h*M < 1
assert g**3/6*F(20,3)*M**4*h/(1+M*h/3)**4 < u
assert 13*s*D*u < 1
assert (1-u)*D == F(".027048") > F(".0262")
print("All additional rational comparisons through 7.2 verified.")
