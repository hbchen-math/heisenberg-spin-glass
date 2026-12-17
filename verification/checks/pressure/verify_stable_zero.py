"""Verify the stable zero-field restriction in P203.

Run next to verify_rotation_spectrum.py from P163,
or put that file on the Python module path. All bounds use integer arithmetic.
"""
from fractions import Fraction as F
import verify_rotation_spectrum as spectral


def stable_boxes():
    unit = spectral.D
    spectral.Zstar = unit // 5
    pending = [((3*unit//2, 0, 0, 0), (7*unit//4, unit, unit, unit), 0)]
    count = [0]*5
    deepest = 0
    while pending:
        lo, hi, depth = pending.pop()
        lo = (lo[0], lo[1], max(lo[1:3]), max(lo[1:]))
        # m_3 <= 1/g. Round the upper endpoint up before sorting the box.
        last = min(hi[3], spectral.ceil(unit**2, lo[0]))
        hi = (hi[0], hi[1], hi[2], last)
        hi = (hi[0], min(hi[1:]), min(hi[2:]), hi[3])
        if any(x > y for x, y in zip(lo, hi)):
            continue
        result = spectral.cell(lo, hi)
        if result >= 0:
            count[result] += 1
            deepest = max(deepest, depth)
            continue
        if depth >= 60:
            raise ArithmeticError(("unresolved", lo, hi, result))
        i = max(range(4), key=lambda j: (hi[j]-lo[j])*(27 if j == 0 else 20))
        mid = (lo[i]+hi[i])//2
        if not lo[i] < mid < hi[i]:
            raise ArithmeticError(("bad subdivision", lo, hi))
        pending.extend([(lo, hi[:i]+(mid,)+hi[i+1:], depth+1),
                        (lo[:i]+(mid,)+lo[i+1:], hi, depth+1)])
    print("Terminal boxes by test", count, "maximal depth", deepest)


def closing():
    lam, Q = F(49,16), F(1965,1000)
    p, d = lam/10, F(1633,1000)
    a = F(379,1000)*Q + F(27,1000)*lam
    assert d*d > F(8,3)
    assert F(91,100)*Q/4 > 2*a*p/lam
    value = (a*(1-p*p/lam) + F(91,100)*Q*p/4
             + F(184,100)*Q*p*p/12
             + F(46,100)*lam*d**5*p**3/(48*(1-d*p/5)))
    assert value < F(979,1000)
    print("Stationarity bound", value, "< 979/1000")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O or -OO")
    spectral.constants()
    spectral.scalar_inequalities()
    stable_boxes()
    closing()
    print("All checks passed")
