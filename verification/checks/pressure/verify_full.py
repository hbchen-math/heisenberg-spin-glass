"""Exact box verification for the stopping inequality in P084.

Run python3 verify_full.py. All fixed-point numerators have denominator N.
Only integer operations occur. For each coordinate the lower and upper
endpoints describe a closed interval. Logarithms use a rational upper bound.
"""
N = 1 << 22


def ceil_div(k, d=N):
    """Return the integer ceiling of k/d, including for negative k."""
    return (k + d - 1) // d


def log_upper(z):
    """Upper numerator for log(1+z/N) by the atanh series."""
    y = ceil_div(N*z, z + 2*N)
    h = ceil_div(y*y)
    return 2*(y + ceil_div(y*h, 3*N) + ceil_div(y*ceil_div(h*h), 5*(N-h)))


def verified(a, b, c, d, q, r):
    """Check the box [a,b] x [c,d] x [q,r] in x, c, q, in numerator units."""
    # m, n bound x^2 + 2 (x - 3/16)_+^2
    m = a*a//N + 2*(max(0, a-3*N//16)**2 // N)
    n = ceil_div(b*b) + 2*ceil_div(max(0, b-3*N//16)**2)
    # u, v bound the e variance parameter
    u = max(0, N - ceil_div(2*d, 3) - ceil_div(2*(N-a), 25)
            + 4*c*m//(25*N) + q)
    v = N - 2*c//3 - 2*(N-b)//25 + ceil_div(4*d*n, 25*N) + r
    if v < 0:
        return True
    # Two lower bounds on the target t. The second substitutes u.
    ell = ceil_div((N-a)**2)
    t = c - ceil_div(2*c*ell, 25*N) + 3*u//2
    t = max(t, 3*(25*(N+q)-2*(N-a))//50
            + min(2*c*(3*m-ell), 2*d*(3*m-ell))//(25*N))
    if t > 7*N//2:
        return True
    w = min(b, r)  # upper numerator for xi
    # f, g are upper and lower bounds for the normalized e gain
    S = d + 2*v
    f = min(N, ceil_div(12*N*S, 7*(S+3*N)))
    if u > 0:
        J = ceil_div(d*(N-a)) + ceil_div(ceil_div(d*d)*b, 2*N)
        f = min(f, ceil_div(3*v*N, 3*N+2*v) + ceil_div(2*N*J, 9*u))
    g = N*u//(N+u)
    if N + w + ceil_div(3*f, 2) < t:
        return True
    z = ceil_div(b*d)
    h = log_upper(z) + v + log_upper(v)
    # Regression version of the entropy inequality
    if (h + ceil_div(z*N, N+z)
            + ceil_div((N-2*u)*(f if N >= 2*u else g), 2*N) < t):
        return True
    # Matrix versions with the eight test parameters i/8
    for i in (8, 6, 4, 2, 7, 5, 3, 1):
        p = 8*N + i*c
        s = 8*N + i*d
        e = 3*s - 16*(N+u)
        D = (p*t)//(8*N) - z - h - ceil_div(e*(f if e >= 0 else g), 16*N)
        if D <= 0:
            continue
        tr = i*(N+w) - 8*a
        if 64*N*D*D > 8*d*D*tr + d*d*i*(8-i)*w:
            return True
    return False


def check():
    boxes = [(0, N, 0, 4*N, 0, 2*N)]
    tested = terminal = 0
    minimum = 4*N
    while boxes:
        tested += 1
        p = boxes.pop()
        if verified(*p):
            terminal += 1
            minimum = min(minimum, *(p[j+1]-p[j] for j in (0, 2, 4)))
            continue
        i = max((0, 2, 4), key=lambda j: p[j+1]-p[j])
        m = (p[i]+p[i+1])//2
        if m <= p[i]:
            raise ArithmeticError(("unresolved box", p))
        boxes.append(p[:i] + (m,) + p[i+1:])
        boxes.append(p[:i+1] + (m,) + p[i+2:])
    print(f"PASS. {tested} boxes tested, {terminal} terminal boxes.")
    print(f"Minimum side length {minimum}/{N}.")


if __name__ == "__main__":
    check()
