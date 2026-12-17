"""Independent numerical cross-check of the cap derivative and endpoint expansions."""
import math

def critical_root(r, theta, C):
    """The variable C is c squared."""
    gauss = r*r/(8*C) if r <= 2*C else (r-C)/2
    if theta >= gauss:
        return gauss
    lo, hi = 4*r/(9*C), 1.0
    if lo >= 1:
        return r - math.sqrt(r*C + theta*theta)
    for _ in range(75):
        x = (lo+hi)/2
        if 2.25*C*C*x**4-r*C*x**3 < theta*theta:
            lo = x
        else:
            hi = x
    x = hi
    return r*x-math.sqrt(r*C*x**3+theta*theta)

def integrate(rule, end, n=4000):
    return sum(rule((i+.5)*end/n) for i in range(n))*end/n

def check_critical():
    worst = 0
    for C in (.15,1,2.2):
        for ratio in (.02, .3, .9, 1.7, 2, 2.05, 2.2, 2.25, 2.4, 4, 10):
            r = C*ratio
            g = r**5/(640*C**3) if r<=2*C else C*C/20+(r-2*C)*(r-C)/8
            w = 32*r**5/(98415*C**3) if r<=2.25*C else 27*C*C/40+3*r*C/8-C**1.5*math.sqrt(r)
            h = critical_root(r, math.inf, C)
            val = integrate(lambda v:3*v*(critical_root(r,v,C)-v), h)
            err = abs(val/(r*(g-w))-1)
            worst = max(worst,err)
    print("Critical profile, 33 parameter pairs, maximum relative integration error", worst)
    assert worst < 1e-6

def fixed_profile(b):
    lo, hi = 4/9, .5
    for _ in range(74):
        q = (lo+hi)/2
        if q**3*(2.25*q-1)<b*b:
            lo = q
        else:
            hi = q
    P = lambda q: 1.5*(2.7*q**5-.75*q**4-2.25*q**6)
    return P(.5)-P(hi)-1/512+b**3

def check_fixed():
    worst = 0
    for b in (0,.001,.01,.04,.06,.1,.11,.12,.124):
        # Set r=c^2=1. In this range the upper overlap constraint is inactive.
        val=integrate(lambda y: 3*(b+y)*(critical_root(1,b+y,1)-b-y), .125-b)
        worst=max(worst,abs(val-fixed_profile(b)))
    print("Fixed-temperature profile, 9 heights, maximum absolute integration error",worst)
    assert worst < 1e-9
    print("Edge coefficient in units (g/rho_g)^3",27*fixed_profile(0))
    assert abs(27*fixed_profile(0)-27/640+32/3645)<1e-15

if __name__=="__main__":
    check_critical()
    check_fixed()
