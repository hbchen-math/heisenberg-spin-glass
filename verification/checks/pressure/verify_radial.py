"""Independent integer check for P139.

Run with Python 3.9 or newer, without -O. No nonstandard libraries required.
Uses exp(9s), 1100 coefficients and a Bernstein test by interpolation.
"""
from math import comb, factorial, lcm
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("use Python without -O")
N, D, COUNT = 24, 9, 1100
SCALE = 10**22
TAIL = SCALE // 10**15
# At r = 1 + 1/(2D), sum_{k>=COUNT} W_k A_k <= 25*2^26*r^(24-COUNT).
assert 25*2**26*F(2*D,2*D+1)**(COUNT-24) <= F(TAIL, SCALE)

def rounded_up(a, b):
    return -(-a//b)

def make_row(x, y, j):
    # Average a monomial x^l over sampling l endpoints without replacement.
    raw = []
    for l in range(N+1):
        top = sum(comb(j,i)*comb(N-j,l-i)*y**i*x**(l-i) for i in range(l+1))
        raw.append(F(top*4**l*factorial(l), comb(N,l)*factorial(2*l)))
    den = lcm(*(r.denominator for r in raw))
    c = [int(r*den) for r in raw]
    assert all(c[l+1] <= 48*c[l] for l in range(N))
    z = sum(c)
    mean = F(sum(k*q for k,q in enumerate(c)), z)
    fourth = F(sum(comb(k,4)*q for k,q in enumerate(c)), z)
    # Coefficientwise Cauchy. Factor D^(k-N) out of each row after k=N.
    powers = [D**(N-j) for j in range(N+1)]
    col0 = [a*b for a,b in zip(c, powers)]
    col1 = [a*b for a,b in zip(c[1:]+[0], powers)]
    down, up = [], []
    num, den = SCALE, z*D**N
    for k in range(COUNT):
        line = [comb(k,i) for i in range(min(k,N)+1)]
        a = sum(t*l for t,l in zip(line,col0))
        b = sum(t*l for t,l in zip(line,col1))
        down.append(num*a//den)
        up.append(rounded_up(num*b,den))
        num *= D
        den *= D+1
    return mean, fourth, down, up

def bound(left, right, k, n):
    # Upper bound at weight k/n. Keep denominator n*SCALE through the sum.
    assert 0 <= k <= n
    total = 0
    l = n-k
    for i,(a,b,c,d) in enumerate(zip(left[2],left[3],right[2],right[3]),1):
        low = l*a + k*c
        high = l*b + k*d
        q = min(48*high, rounded_up(high**2,low)) if low else 48*high
        total += i*q
    return F(rounded_up(total, n*(D+1)**2) + TAIL, SCALE)

def interpolator():
    a = [[F(comb(5,j)*i**j*(5-i)**(5-j),5**5) for j in range(6)]
         + [F(int(j==i)) for j in range(6)] for i in range(6)]
    for i in range(6):
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(6):
            if i != j:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    out = []
    for row in a:
        den = lcm(*(x.denominator for x in row[6:]))
        out.append([int(x*den) for x in row[6:]])
    return out

MATRIX = interpolator()

def positive(l,r):
    # Interpolate the product by 8u(1+u)^2(3+2u), of degree at most five.
    z = lcm(*(x.denominator for x in l+r))
    L,R = [[int(x*z) for x in t] for t in [l,r]]
    den = 5*z
    values = []
    for j in range(6):
        m, h, w = ((5-j)*a+j*b for a,b in zip(L,R))
        values.append((3*den+2*m)*(h*den**3-m**4)
                      + 8*m*(den+m)**2*(3*m**2-w*(3*den+2*m)))
    return all(sum(a*b for a,b in zip(row,values)) > 0 for row in MATRIX)

def main():
    grid = [0,1,3,7,14,24]
    rows = [make_row(x,y,j) for x,y in zip(grid,grid[1:])
            for j in range(N + int(y==24))]
    ends = [(u,h,bound(row,row,0,1)) for row in rows for u,h in [row[:2]]]
    assert all(a[0]<=b[0] for a,b in zip(ends,ends[1:]))
    pure, pairs, leaves, maxdepth = 0,0,0,0
    for i,(u,h,w) in enumerate(ends):
        if u > 3:
            continue
        if u > 0:
            assert positive((u,F(0),w),(u,F(0),w))
            pure += 1
        for j in range(i+1,len(rows)):
            if ends[j][0]*8 < 1:
                continue
            pairs += 1
            todo = [(0,0,ends[i],ends[j])]
            while todo:
                k,depth,left,right = todo.pop()
                if left[0]>3 or right[0]*8<1:
                    continue
                if positive(left,right):
                    leaves += 1
                    maxdepth=max(maxdepth,depth)
                    continue
                assert depth < 32
                mid = ((left[0]+right[0])/2,(left[1]+right[1])/2,
                       bound(rows[i],rows[j],2*k+1,2**(depth+1)))
                todo.extend([(2*k,depth+1,left,mid),(2*k+1,depth+1,mid,right)])
    print("Verified",len(rows),"rows,",pure,"positive small rows,",
          pairs,"pairs,",leaves,"positive intervals, max depth",maxdepth)

if __name__ == "__main__":
    main()

