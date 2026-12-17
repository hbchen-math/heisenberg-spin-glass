"""Integer certificate for the row bound in P155.

Run with Python 3.10 or later next to rotation_weights.txt. No third-party
packages or floating-point operations are used. The table lists values of
(w_d, w_s, w_l, w_c, q, r) at consecutive knots in units of 10**(-7).
The table can come from any source. Its admissibility is checked here.
"""
from pathlib import Path

N = 256                    # number of intervals for x=2u and y=2v
SUB = 48                   # subintervals used only for bounding a row
M = 96                     # last individually integrated even degree
S = 10**11                 # scale of fixed-point upper and lower bounds
U = 10**6                  # scale of moment costs (lower bounds)
BUDGET = 117 * U // 2      # 58.5 in the moment-cost scale
KNOTS = range(N + 1)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def ceil(a, b):
    """Ceiling of a/b for integers, b positive."""
    return -((-a) // b)


def read_weights():
    path = Path(__file__).with_name("rotation_weights.txt")
    rows = [[int(v) * (S // 10**7) for v in l.split()]
            for l in path.read_text(encoding="ascii").splitlines()]
    require(len(rows) == N + 1 and all(len(row) == 6 for row in rows),
            "wrong table size")
    for row in rows:
        require(all(0 < z <= S for z in row[:4]), "invalid Schur weights")
        require(all(0 <= z <= S for z in row[4:]), "invalid tangents")
    return list(zip(*rows))


def hat_integrals(w):
    """6*N*S times the exact integrals of a linear weight times each hat."""
    return [((w[j-1] + 2*w[j]) if j > 0 else 0)
            + ((2*w[j] + w[j+1]) if j < N else 0) for j in KNOTS]


def nested(l):
    """Upper bound times S for (z/4)*2**(-z/2), z=l/N."""
    # log(2)/2 >= 0.3465. Use the fourth Taylor polynomial at -0.3465*z.
    a, b = 3465 * l, 10000 * N
    p = 24*b**4 - 24*a*b**3 + 12*a**2*b**2 - 4*a**3*b + a**4
    return ceil(S*l*p, 4*N*24*b**4)


def cross_factor(j):
    """Upper bound times S for (5/4)**((1-j/N)/2)."""
    t = N - j
    return S + ceil(S * (11158*t*N + 650*t*t), 100000*N*N)


def nested_coefficient(a, b):
    """Upper bound times S for (2-x)*2**x/x at x=a/b>0."""
    # Use log(2) < 0.694. For z<=0.694 the tail from degree 5
    # is bounded by z**5/(120*(1-0.694/6)) <= z**5/106.
    p, q = 694*a, 1000*b
    num = 106*(24*q**5 + 24*p*q**4 + 12*p*p*q**3
               + 4*p**3*q*q + p**4*q) + 24*p**5
    return ceil(S*(2*b-a)*num, a*24*106*q**5)


def other_integrals(wd, ws, wl):
    """Knot numerators of the disjoint and two nested terms, times S."""
    hd, hs, hl = map(hat_integrals, (wd, ws, wl))
    nk = [nested(i) for i in KNOTS]
    dlo, dhi, ehi, fhi = [], [], [], []
    for i in KNOTS:
        a = sum((2*N-i-j)*hd[j] for j in KNOTS)
        dlo.append(a // (12*N*N))
        dhi.append(ceil(a, 12*N*N))
        ehi.append(ceil(sum(nk[i-j]*hs[j] for j in range(i)), 6*N*S))
        fhi.append(ceil(sum(nk[j-i]*hl[j] for j in range(i+1, N+1)), 6*N*S))
    return dlo, dhi, ehi, fhi


def correlation(m, a, b):
    """Floor of S*d_m(a/b), d_m(s)=((3-2s)^m+(1+2s)^m)/(3^m+1)."""
    return S * ((3*b-2*a)**m + (b+2*a)**m) // ((3**m+1) * b**m)


def primitive(m, a, b):
    """Floor of S times the integral of d_m from 0 to a/b."""
    p = m + 1
    num = (3**p - 1)*b**p - (3*b-2*a)**p + (b+2*a)**p
    return S*num // (2*p*(3**m + 1)*b**p)


def crossed(m, hc, fac):
    """Upper bounds at the knots for the integrated crossing term."""
    half = correlation(m, 1, 2)
    # T(i/N) is the primitive of d_m(min(s,1/2))-d_m(1/2).
    # tlo, thi are in units 1/(N*S), including the truncation at one half.
    tlo, thi = [], []
    for i in range(2*N+1):
        k = min(i, N//2)
        val = primitive(m, k, N)
        tlo.append(N*val - k*(half+1))
        thi.append(N*(val+1) - k*half)
    full = primitive(m, 1, 1)+1
    rows = []
    for i in KNOTS:
        total = 0
        for j in range(1, N+1):
            z = min(i, j)
            # Upper bound N*S*J for the integral of d_m on the long side.
            J = (z*(half+1) + thi[i] - tlo[i-z]
                 + thi[2*N-i-j+z] - tlo[2*N-i-j])
            I = full if i >= j else primitive(m, i, j)+1
            # The bracket is in units 1/(5*N*N*S), without the factor 1/2.
            bracket = 4*S*(N-j)*z + 5*N*J + 5*j*j*I
            total += hc[j]*fac[j]*bracket
        rows.append(ceil(total, 60*N**3*S**2))
    return rows


def degree_groups():
    """Triple (low, high, lower cost). A negative high denotes infinity."""
    out = []
    for m in range(0, M+1, 2):
        cost = (4*m*(m-1)*(3**(m-2)+1)*U // (3**m+1)) if m else 0
        out.append((m, m, cost))
    m = M
    while m < 3000:
        k = 2 * (56*m // 100)
        require(k > m, "bad degree subdivision")
        out.append((m, k, 4*m*(m-1)*U//9))
        m = k
    out.append((m, -1, 4*m*(m-1)*U//9))
    return out


def moment_vertices(costs):
    # Single degrees below budget and all pairs straddling it suffice.
    return [(a, b, BUDGET-ca, cb-ca)
            for a, ca in enumerate(costs) if ca <= BUDGET
            for b, cb in enumerate(costs) if cb > BUDGET]


def verify():
    wd, ws, wl, wc, q, r = read_weights()
    dl, du, e, f = other_integrals(wd, ws, wl)
    hc = hat_integrals(wc)
    fac = [cross_factor(i) for i in KNOTS]
    # The crossing and nesting interpolation errors are for the whole
    # mixture. They may be included identically in every column.
    cross_error = ceil(5*S, N*N)
    nest_error = ceil(S, 4*N*N)
    e = [z+nest_error for z in e]
    f = [z+nest_error for z in f]
    groups = degree_groups()
    costs = [g[2] for g in groups]
    pairs = moment_vertices(costs)
    small = [j for j, c in enumerate(costs) if c <= BUDGET]
    X, A, B = [], [], []
    for lo, hi, _ in groups:
        if lo == hi:
            last = [v+cross_error for v in crossed(lo, hc, fac)]
        X.append(last)
        # Upper D_m(x/2) and lower D_m(x), at knots only.
        A.append([S-correlation(hi, i, 2*N) if hi >= 0 else S for i in KNOTS])
        B.append([max(0, S-1-correlation(lo, i, N)) for i in KNOTS])
    maxrow = -1
    checks = 0
    for i in range(N):
        for j in range(SUB):
            def blend(v, h):
                return (SUB-h)*v[i]+h*v[i+1]

            def ratio_up(v, w):
                return max(ceil(S*blend(v, h), blend(w, h)) for h in (j, j+1))

            def tangent(v):
                return (blend(v, j)+blend(v, j+1)) // (2*SUB)

            dmax = ratio_up(du, wd)
            dmin = min(S*blend(dl, h)//blend(wd, h) for h in (j, j+1))
            emax, fmax = ratio_up(e, wl), ratio_up(f, ws)
            q0, r0 = tangent(q), tangent(r)
            # q and r are arbitrary choices in [0,1] on this subinterval.
            a, b = SUB*i+j, SUB*N
            if not a:
                require(r0 == 0, "coefficient at zero")
            c = nested_coefficient(a, b) if a else 0
            coef = ceil(2*(S-q0)*dmax*S + emax*r0*c, S*S)
            const = (ceil(dmax*q0*q0, S*S) + ceil(emax*(S-r0), S)
                     + fmax + ceil(coef*117, 64*N*N))
            values = []
            for av, bv, xv in zip(A, B, X):
                # Bound an affine combination by its two endpoint values.
                lin = max(coef*blend(av, h) - dmin*blend(bv, h)
                          for h in (j, j+1))
                values.append(ceil(lin, SUB*S)+ratio_up(xv, wc))
            best = max(values[k] for k in small)
            best = max(best, max(ceil((den-num)*values[p] + num*values[l], den)
                                 for p, l, num, den in pairs))
            upper = const + best
            if upper > maxrow:
                maxrow, arg = upper, a
            checks += 1
    print(f"{checks} intervals, {len(groups)} degree groups, "
          f"{len(small)} singleton and {len(pairs)} two-point tests per interval")
    print(f"Largest row upper bound {maxrow}/{S} on interval {arg} (zero-based)")
    require(maxrow*1000 <= 443*S, "row certificate exceeds 443/1000")
    require(9*443 < 4000, "temperature check failed")
    print("Verified the upper bound 443/1000 and strict contraction through beta = 6.")


if __name__ == "__main__":
    verify()

