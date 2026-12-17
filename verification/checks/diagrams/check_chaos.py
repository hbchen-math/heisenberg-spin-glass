"""Finite tests of the Gaussian polynomial compression in N004.

Usage: python3 check_chaos.py --workers 4 --output chaos_checks.tsv
Requires mpmath, numpy and scipy. Matrix calculations are high precision.
Quadrature for two and three spins and for a two-level field is independent.
No extrapolation to the thermodynamic limit is performed.
"""
from argparse import ArgumentParser
import csv
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import sqrt, exp, cosh, log, pi
from pathlib import Path
import time
import mpmath as mp
import numpy as np
from scipy.integrate import quad

def shift(a, d):
    """B_ij = E h_i(X) h_j(X) exp(aX), orthonormal probabilists' Hermite."""
    u = mp.matrix(d+1)
    for i in range(d+1):
        for k in range(i+1):
            u[i,k] = mp.sqrt(mp.factorial(i)/mp.factorial(k))*a**(i-k)/mp.factorial(i-k)
    return mp.exp(a*a/2) * (u * u.T)

def radial(g, d):
    """E L_i(U)L_j(U) cosh(2g sqrt(U)), U unit exponential."""
    u = mp.matrix(d+1)
    for j in range(d+1):
        for k in range(j+1):
            u[j,k] = (-1)**k * mp.binomial(j,k)/mp.factorial(k)
    q = [mp.factorial(k)*mp.hyp1f1(k+1,mp.mpf('0.5'),g*g) for k in range(2*d+1)]
    return u * mp.matrix([[q[i+j] for j in range(d+1)] for i in range(d+1)]) * u.T

def norm_weight(x):
    return exp(-x*x/2)/sqrt(2*pi)

def logcosh(x):
    return abs(x) + np.log1p(exp(-2*abs(x))) - log(2.)

def accurate_integral(f,lo,hi):
    return quad(f,lo,hi,epsabs=2e-12,epsrel=2e-12,limit=240)[0]

@lru_cache(None)
def reference(kind, param):
    if kind == 'n2':
        a = param/(4*sqrt(2))
        def f(x):
            return np.logaddexp(log(3)+a*x,-3*a*x) - log(4)
        return log(2) + accurate_integral(lambda x:f(x)*norm_weight(x), -13,13)/2
    if kind == 'n3':
        g = param/4
        def f(x):
            def integrand(r):
                return 2*r*exp(-r*r)*(np.logaddexp(g*x, -g*x+logcosh(2*g*r))-log(2))
            return norm_weight(x)*accurate_integral(integrand,0,10)
        return log(2)+accurate_integral(f,-13,13)/3
    if kind == 'field':
        m,a,b=param,0.7,1.1
        def f(x):
            v = accurate_integral(lambda y:norm_weight(y)*exp(m*logcosh(a*x+b*y)), -14,14)
            return norm_weight(x)*log(v)/m
        return accurate_integral(f,-13,13)
    if kind == 'cusp':
        return accurate_integral(lambda x:2*norm_weight(x)*logcosh(param*x),0,13)
    raise ValueError(kind)

def spectral_mean(A, func):
    E,V = mp.eigsy(A)
    if E[0] < 1-mp.mpf('1e-20'):
        raise ArithmeticError('minimum eigenvalue below 1')
    return mp.fsum(V[0,j]**2*func(E[j]) for j in range(len(E)))

def run(task):
    kind, par, D, digits = task
    mp.mp.dps=digits
    v=mp.mpf(str(par))
    if kind=='n2':
        a=v/(4*mp.sqrt(2))
        B=(3*shift(a,D)+shift(-3*a,D))/4
        z=mp.log(2)+spectral_mean(B,mp.log)/2
        dim=D+1
    elif kind=='n3':
        g=v/4
        xp,xm=shift(g,D),shift(-g,D)
        U=radial(g,D//2)
        indices=[(i,j) for j in range(D//2+1) for i in range(D-2*j+1)]
        dim=len(indices)
        B=mp.matrix([[(xp[i,k]*int(j==l)+xm[i,k]*U[j,l])/2
                      for k,l in indices] for i,j in indices])
        z=mp.log(2)+spectral_mean(B,mp.log)/3
    elif kind=='field':
        # Under global sign reversal the even subspace contains the constant.
        a,b=mp.mpf('0.7'),mp.mpf('1.1')
        xa,yb=shift(a,D),shift(b,D)
        indices=[(i,j) for j in range(D+1) for i in range(D-j+1) if (i+j)%2==0]
        dim=len(indices)
        B=mp.matrix([[xa[i,k]*yb[j,l] for k,l in indices] for i,j in indices])
        E,V=mp.eigsy(B)
        assert E[0] >= 1-mp.mpf('1e-20')
        # Restrict to Hermite indices with y degree 0 AFTER taking the matrix power.
        W=V[:D//2+1,:]
        C=(W*mp.diag([ei**v for ei in E]))*W.T
        z=spectral_mean(C,mp.log)/v
    elif kind=='cusp':
        # The odd subspace is orthogonal to the constant.
        B=shift(v,D)[::2,::2]
        dim=B.rows
        z=spectral_mean(B,mp.log)
    else:
        raise ValueError(kind)
    ref=reference(kind,par)
    if float(z)<ref-1e-10:
        raise ArithmeticError((kind,par,D,'reference failed',z,ref))
    return (kind,par,D,dim,digits,mp.nstr(z,18),format(ref,'.15g'),format(float(z)-ref,'.9g'))

if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--output',type=Path,default=Path('chaos_checks.tsv'))
    ap.add_argument('--quick',action='store_true')
    args=ap.parse_args()
    todo=[('n2',[4,8.2,12,20],[0,2,4,8,16,32,64,96]),
          ('n3',[4,8.2,12,20],[0,2,4,6,8,10,12,14,16,18]),
          ('field',[.25,.5,.75],[0,2,4,6,8,10,12,16,18]),
          ('cusp',[2,4,8],[0,4,8,16,32,64,96,128])]
    jobs=[(kind,par,d,110 if par>=16 or kind=='cusp' else 82)
          for kind,pars,ds in todo for par in pars for d in ds if d<=6 or not args.quick]
    start=time.time()
    prev={}
    with args.output.open('w') as f, ProcessPoolExecutor(max_workers=args.workers) as pool:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(['model','parameter','degree','dimension','digits','matrix_value','quadrature','difference'])
        for row in pool.map(run,jobs):
            k=row[:2]
            assert float(row[5])<=prev.get(k,float('inf'))+1e-12,(k,row,prev.get(k))
            prev[k]=float(row[5])
            out.writerow(row)
            f.flush()
            print(row,flush=True)
    print(len(jobs),'spectral lower and monotonicity tests passed. Seconds',round(time.time()-start,2))
