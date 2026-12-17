#!/usr/bin/env python3
"""Verify the two elementary certificates in P031.

Run with Python 3.9 or higher, with optimization disabled. All inequalities
are checked with integers or fractions. Floats only choose real parameters
for universally valid inequalities. No third-party modules are needed.
"""
from fractions import Fraction as Fr
from math import isqrt, sqrt

# Slopes in the integral and left-end derivative constraints, in millionths.
SLOPES = [
    1594929, 59144, 1594562, 59091, 1593461, 58934, 1591623, 58672,
    1589045, 58304, 1585721, 57831, 1581646, 57251, 1576810, 56564,
    1571204, 55770, 1564818, 54866, 1557639, 53853, 1549653, 52729,
    1540847, 51493, 1531203, 50144, 1520704, 48681, 1509333, 47102,
    1497070, 45407, 1483895, 43593, 1469787, 41661, 1454724, 39609,
    1438683, 37437, 1421644, 35143, 1403581, 32727, 1384473, 30190,
    1364297, 27531, 1343029, 24752, 1316240, 21103, 1287145, 17347,
    1261732, 14342, 1235013, 11550, 1208890, 9125, 1192397, 7493,
    1168709, 5686, 1148357, 4913, 1127056, 4111, 1104761, 3276,
    1081440, 2406, 1057058, 1501, 1031580, 560, 1006642, 0, 982929, 0,
    958163, 0, 932309, 0, 905330, 0, 877187, 0, 847841, 0, 817252, 0,
    785377, 0, 752174, 0, 717598, 0, 681604, 0, 644145, 0, 605173, 0,
    564637, 0, 522488, 0, 478673, 0, 433138, 0, 385828, 0, 336686, 0,
    285654, 0, 232673, 0, 177680, 0, 120614, 0, 61409, 0, 0, 0,
]

def envelope():
    assert len(SLOPES) == 130 and min(SLOPES) >= 0
    squares = []
    for i in range(65):
        b, c = [Fr(x, 10**6) for x in SLOPES[2*i:2*i+2]]
        z = Fr(i, 64)
        values = []
        for j in range(0, 257, 2):
            den = 9**j + 7**j
            val = ((8+z)**j + (8-z)**j)/den
            integral = Fr(9**(j+1) - 7**(j+1), (j+1)*den)
            slope = Fr(j*(9**(j-1) - 7**(j-1)), den) if j else Fr(0)
            values.append(val - b*integral - c*slope)
        values.append(val - c*slope)  # all even j > 256
        upper = max(values) + b*Fr(4,7) + c*Fr(19,8)
        assert upper >= 0
        rounded = -(-upper * 10**8 // 1)
        squares.append(rounded**2)
    numerator = 2*sum(squares) - squares[0] - squares[-1]
    denominator = 128*10**16
    assert 1000*numerator < 382*denominator
    print("Squared envelope at most", numerator, "/", denominator)


# Fixed point arithmetic with denominator D. Division // rounds down.
D = 10**15
tl = 39478417604357434   # t_1 = 4*pi**2
th = 39478417604357435
L = 333*D//1000
T = 218*D//10000
C = 2868*D//10**7
N = 24

def ceildiv(a, b):
    assert b > 0
    return -((-a)//b)

def sqrtup(x):
    return isqrt(x) + 1

def rootup(t, g, x):
    """Upper bound for x times f_g(t,x)."""
    return ceildiv(2*x*D**2, t*D+2*g*x+isqrt(t*D*(t*D+4*g*x)))

def modes(lo, hi):
    # Initial bound from sum of squares of the positive-frequency bounds
    # 1/(2*pi*n). s1 and s2 majorize sums of 1/t_n and 1/t_n**2, n>N.
    s1 = ceildiv(2*D**2, (2*N+1)*tl)
    s2 = ceildiv(8*D**3, 3*(2*N+1)**3*tl**2)
    a = 12*D
    for _ in range(16):
        u = [0]+[rootup(tl*n*n, lo, a) for n in range(1,N+1)]
        square = sum(v*v for v in u) + ceildiv(s2*a*a,D)
        a = 8*D + ceildiv(16*hi*hi*square,D**3)
    assert 2*a <= 19*D
    u = [0]+[rootup(tl*n*n, lo, a) for n in range(1,N+1)]
    d = D*(lo-D)//(2*lo) - sum(u[2:]) - ceildiv(a*s1,D)
    assert d >= 78*D//1000
    assert u[1] * hi < D**2
    # k <= a(1-g*d)^2/d - t_1
    assert a*(D**2-lo*d)**2 <= (52*D+tl)*d*D**3
    return a,u,d,s1,s2


def coefficients(lo, hi):
    a,u,d,s1,s2 = modes(lo,hi)
    # ell and theta in the upper polynomial ell r^2 - theta r^3.
    ell = ceildiv(4*L*hi**2,D**2)
    theta = 8*T*lo**4//D**4
    p0 = D*D//lo + 1 - D + 4*L - 8*T*(lo*lo+lo*D)//D**2
    p0 -= 48*C*(lo-D)**2//D**2
    weights = []
    for n in range(2,N+1):
        # l_1 = d. The enlarged lower bound follows by scalar Jensen.
        l = d*D**2//(n*n*D**2-(n*n-1)*lo*d)
        r = u[n]
        assert 0 < l <= r and ell*D >= 3*theta*r
        slope = ceildiv(ell*(l+r)*D-theta*(l*l+l*r+r*r),D**2)
        b = (l*r*(ell*D-theta*(l+r)))//D**3
        p0 -= 2*b
        weight = T*(tl*n*n)//D-D-slope
        assert weight > 0
        weights.append((n, 2*weight))
    # M = sqrt((a/8)*((a/8)/4 + 3 hi^2*.382/4))
    M = sqrtup(ceildiv(a*(1000*a*D+24*382*hi**2),256000*D))
    J = ceildiv(hi**2*(84*D+20*M),3*D**2)
    base = -L//2+T+ceildiv(C*J,D)+2*N*T+2*s1+ceildiv(2*ell*s2*a,D**2)
    assert L % 2 == 0
    bx = ceildiv(4*T*hi*s1,D**2) - (2*C*lo)//D
    bv = C-ceildiv(2*T*s1,D)
    assert bv > 0
    c1 = D-T*tl//D
    assert c1 > 0 and ell*D >= 3*theta*u[1]
    return p0, base, bx, bv, c1, ell, theta, weights

def tangent(x, k, g, cap, weights):
    """A lower affine bound A - B*x - E*k - H*v for the subtracted sum."""
    # Floating point is used just to suggest multipliers.
    q = x/D
    r = k/D
    b = g/D
    def suggestions(v, save):
        slope = 0.0
        args = []
        for n,weight in weights:
            m = n*n
            eta = (m-1)*r/(v+(m-1)*r)
            d = (th/D)*m + m*r*v/(v+(m-1)*r)
            h = sqrt(1+4*b*q/d)
            z = 2/(d+2*b*q+d*h)
            slope += weight*z*z*(2+h+1/h)*.25*m/(m-1)*eta*eta
            if save:
                args.append((round(h*D),round(z*D),round(eta*D)))
        return slope,args
    left = 0.0
    right = 5000.0
    for _ in range(37):
        middle = (left+right)/2
        if suggestions(middle,False)[0] > cap-3000:
            left = middle
        else:
            right = middle
    args = suggestions(right,True)[1]
    # The proof starts here for ANY multipliers h>0, z, eta.
    A = B = E = H = 0
    for (n,weight),(h,z,eta) in zip(weights,args):
        assert h > 0
        m = n*n
        # wd = weight*z^2*(2+h+1/h)/4, rounded up
        wd = ceildiv(weight*z*z*(D+h)**2,4*h*D**3)
        A += (2*weight*z - wd*th*m)//D
        B += ceildiv(weight*z*z*g*(D+h),D**3*h)
        E += ceildiv(wd*m*(D-eta)**2,D**2)
        H += ceildiv(wd*m*eta**2,(m-1)*D**2)
    assert len(args)==len(weights) and H<=cap
    return A,B,E

def cell(lo,hi,coeff,x0,x1,k0,k1):
    p0, base, bx, bv, c1, ell, theta, weights = coeff
    x = (x0+x1)//2
    k = (k0+k1)//2
    A,B,E = tangent(x,k,hi,bv,weights)
    # The first frequency is kept exactly in a basis diagonalizing R_1.
    worst = -1000*D
    for z in [x0,x1]:
        for y in [k0,k1]:
            r = rootup(tl+y,lo,z)
            assert ell*D >= 3*theta*r
            # r is an upper bound for the first Fourier coefficient
            poly = c1*r*D**2+ell*r*r*D-theta*r**3
            val = base - A + ceildiv((bx+B)*z+E*y,D)
            val += ceildiv(p0*D**3+2*poly,z*D**2)
            worst = max(worst,val)
    # Absolute allowance from the lower bound for the second x derivative.
    M = ceildiv((16*lo*ell+4*theta*D)*D**2,(tl+k0)**3)
    M += ceildiv(2*max(0,-p0)*D**3,x0**3)
    return worst + ceildiv(M*(x1-x0)**2,8*D**2)

def band(lo,hi,depth=16):
    co = coefficients(lo,hi)
    # Bisect the rectangle, using a finer subdivision in x near small k.
    a,u,d,s1,s2=modes(lo,hi)
    pending = [(5*D,a,0,52*D,0)]
    count = 0
    worst = -100*D
    while pending:
        x0,x1,k0,k1,dep = pending.pop()
        if x1*(D**2-lo*d)**2 < (tl+k0)*d*D**3:
            continue
        top = cell(lo,hi,co,x0,x1,k0,k1)
        if top<0:
            count += 1
            worst=max(worst,top)
            continue
        if dep>=depth:
            return False,(x0/D,x1/D,k0/D,k1/D,top/D,count)
        if (x1-x0)*13>k1-k0:
            m=(x0+x1)//2
            pending.extend([(x0,m,k0,k1,dep+1),(m,x1,k0,k1,dep+1)])
        else:
            m=(k0+k1)//2
            pending.extend([(x0,x1,k0,m,dep+1),(x0,x1,m,k1,dep+1)])
    return True,(count,worst)


def high():
    # Direct check of the last two sums at g=17/8.
    g = 17*D//8
    d = 442368*D//100000
    m = 128
    r = [rootup(tl*j*j,g,g*d//D) for j in range(1,m+1)]
    s1 = ceildiv(2*D**2, (2*m+1)*tl)
    s2 = ceildiv(8*D**3, 3*(2*m+1)**3*tl**2)
    M = ceildiv(D**2,g) + 2*sum(r) + ceildiv(2*s1*g*d,D**2)
    P = ceildiv(D**2,g) + ceildiv(2*g*sum(v*v for v in r),D**2)
    P += ceildiv(2*g**3*d**2*s2,D**5)
    assert M < D and 8*P+4*M < d+4*D
    print("High g bounds for M and P in units of 1/D",M,P)

def main():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    envelope()
    high()
    j = 0
    count = steps = 0
    worst = -100*D
    while j<3750:
        k = min(3750, j+12+j//10)
        lo,hi = 7*D//4+j*(D//10000), 7*D//4+k*(D//10000)
        ok,res = band(lo,hi)
        assert ok,(j,k,res)
        step,top = res
        steps+=step
        worst=max(worst,top)
        count+=1
        j=k
    print("Temperature intervals",count,"terminal rectangles",steps)
    print("Largest certified upper bound", worst, "/", D)
    assert worst<0
    print("All checks passed")

if __name__=='__main__':
    main()

