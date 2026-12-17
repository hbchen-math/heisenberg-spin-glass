"""Rational checks for P162. Python 3, standard library."""
from fractions import Fraction as F
from math import isqrt

T0 = F("39.4784176043")
T1 = F("39.4784176044")
N = 24
A = F("1.047")
X0 = 8*A*A

def atan(q):
    p = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(16))
    return p, p+F(1,33*q**33)

def u(d,g,x):
    # Enclose the root and verify both rational endpoints directly.
    D = 10**12
    b = isqrt(int(D*D*d*(d+4*g*x)))
    l = F(int(2*x*D/(d+2*g*x+F(b+1,D))),D)
    h = F(1+int(2*x*D/(d+2*g*x+F(b,D))),D)
    assert 0 < l <= h <= 1/g
    assert d*l <= x*(1-g*l)**2 and d*h >= x*(1-g*h)**2
    return l,h

def table(g,x,k):
    J = range(1,N+1)
    lo = [u(T1*n*n+k,g,x)[0] for n in J]
    hi = [u(T0*n*n+k,g,x)[1] for n in J]
    R = sum(F(1,n*n) for n in J)
    S = 1/(3*T0**2*(N+F(1,2))**3)
    c = k+2*g*x
    a = x*(F(1,24)-R/T0-c*S)
    b = x*(F(1,24)-R/T1)
    assert 0 < a < b and c > g*g*x*x/(T0*(N+1)**2)
    E0 = 2*(sum(lo)+a)-1+A/g
    E1 = 2*(sum(hi)+b)-1+A/g
    H = sum(v*v for v in lo)-hi[0]*E1
    Y = x+2*sum(w*(c-g*g*x*v) for w,v in zip(lo,hi))
    Y += 2*a*(c-g*g*x*x/(T0*(N+1)**2))
    return E0,H,Y

def check():
    p,q = atan(5)
    r,s = atan(239)
    assert T0 < 4*(16*p-4*s)**2 < 4*(16*q-4*r)**2 < T1
    assert F(1,2)/(16*p-4*s) < F(".1592")
    previous = F("1.625")
    rows = [
        ("1.625","1.6875","52.62","8.991","57.64"),
        ("1.6875","1.7188","45.82","9.075","52.28"),
        ("1.7188","1.7344","42.73","9.121","49.92"),
        ("1.7344","1.7422","41.25","9.145","48.81"),
        ("1.7422","1.7461","40.52","9.157","48.26"),
        ("1.7461","1.75","39.81","9.162","47.58","9.174","47.83"),
    ]
    print("Floors in millionths for successive mass, square, and second moment tests")
    for row in rows:
        a,b,*vals = map(F,row)
        assert a == previous < b
        previous = b
        x = X0
        margins = []
        for k, y in zip(vals[::2],vals[1::2]):
            assert x < y and k >= 0
            margins.append(table(b,x,k)[0])
            _,H,_ = table(a,y,k)
            margins.append(X0+16*a*a*H-y)
            x = y
        k = vals[-1]
        margins.append(table(b,x,k)[0])
        margins.append(table(a,x,k)[2]-8*b*b*(1+A**3/b+F(".1592")*(x/8-A**2)))
        floors = [v*10**6//1 for v in margins]
        print(*row,*floors)
        assert min(floors)>0
    assert previous == F(7,4)

if __name__ == "__main__":
    check()
