"""Supplementary audits of the 7.65, 7.70 and 7.75 finite spectral and oscillator tests.

Uses the alternate oscillator domain, quadrature and integer verifier of
verify_audit_oscillators.py, and the independent rational spectral inequalities
of verify_audit_spectrum.py. See the respective files for requirements.
"""
from fractions import Fraction as R
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

import verify_audit_spectrum as s
import verify_audit_oscillators as o

if not __debug__:
    raise RuntimeError("Assertions required")


def spectra():
    from collections import Counter
    s.constants()
    L=R('1.9375')**2
    assert R('.596')>R('.112')*L
    for n in s.MODES:
        h=10 if n==1 else 7*n
        assert s.TAU0*n*n+3*h*h>8*h*L
    for idx,(l,u,z,b,Q) in enumerate([('1.9','1.9125','.52','.21','2.34'),
                                      ('1.9125','1.925','.54','.22','2.38'),
                                      ('1.925','1.9375','.55','.22','2.40')]):
        l,u,z,b,Q=map(R,(l,u,z,b,Q))
        m=R(0)
        M=R(1)
        boxes=[((l,R(0),R(0),R(0)),(u,R(1),R(1),R(1)),0)]
        depth=0
        counts=Counter()
        while boxes:
            a,c,j=boxes.pop()
            a=(a[0],)+tuple(max(a[1:i+1]) for i in (1,2,3))
            c=(c[0],)+tuple(min(c[i:]) for i in (1,2,3))
            if any(x>y for x,y in zip(a,c)): continue
            code=s.test(a,c,z,b,Q)
            if code:
                counts[code]+=1
                depth=max(depth,j)
                if code=='valid':
                    assert sum(a[1:])>=R('1.44') and sum(c[1:])<=R('1.95')
                continue
            weights=(27,20,20,20)
            i=max(range(4),key=lambda i: weights[i]*(c[i]-a[i]))
            mid=(a[i]+c[i])/2
            assert a[i]<mid<c[i] and j<54
            boxes.append((a,c[:i]+(mid,)+c[i+1:],j+1))
            boxes.append((a[:i]+(mid,)+a[i+1:],c,j+1))
        print('Spectral thresholds',z,b,Q,'verified at mean interval [.48,.65], codes',counts,'max depth',depth,flush=True)


def oscillators(exe,extended,projected):
    if extended==2:
        grid=(3850,3862,3870,3874,3875) if projected else tuple(range(3850,3876,5))
        P0=(427,233,171,86,50,26,10,4)
        alpha=R('1.0776')
        d=(10245,5558,2419,846,452)
        p=(505,247,95,85,96)
        K=(8211,3668,920,58) if projected else (2500,)*5
        tol,mid,lower,upper=map(R,('.000115','.4238','.5560','.5577'))
    elif extended:
        grid=(3825,3837,3845,3849,3850) if projected else tuple(range(3825,3851,5))
        P0=(429,235,171,85,50,26,10,4)
        alpha=R('1.074')
        d=(10949,6284,3160,1594,1202)
        p=(640,440,318,262,249)
        K=(7991,3565,893,56) if projected else (2250,)*5
        tol,mid,lower,upper=map(R,('.001234','.4257','.5579','.5595'))
    else:
        grid=(3800,3812,3820,3824,3825) if projected else tuple(range(3800,3826,5))
        P0=o.coeff
        alpha=R('1.0698')
        d=(10176,5521,2404,842,451)
        p=(530,303,164,107,96)
        K=(7856,3505,878,55) if projected else (2200,)*5
        tol,mid,lower,upper=map(R,('.000965','.4272','.55947','.5611'))
    data=[]
    for i,j in enumerate(grid):
        g=R(j,2000)
        mass=g*(alpha if projected else R('1.066')+R('.32')*(g-R('1.9')))
        params=None
        if extended==2:
            mass=g*(alpha if projected else R('1.07355')+R('.31')*(g-R('1.925')))
            start=(27948229895833,9700026983852,93897954681444,242134531970078)
            t=R(j-3800,50)
            params=[(w+t*(w-v)+t*(t+1)*(w-2*v+u)/2)//1
                    for u,v,w in zip(start,o.first,o.last)]
        q,eq,v,err,et=o.evaluate(exe,j,mass,params)
        if projected:
            m=o.mean(v)-err
            n=o.norm(v,True)+err
            assert 10**6*m>d[i] and 10**6*n<p[i] and d[i]>4*p[i]
            results=int(10**6*m),1+int(10**6*n)
        else:
            assert lower<mass/g**2<upper
            assert q[0]-eq>mid*g**2 and q[1]-eq>R('.23')*g**2
            assert (mass-q[0]+eq)/g**2<R('.1324')
            n=o.norm(v)+err
            assert n<tol
            parts=[abs(z) for z in q[:7]]+[sum(map(abs,q[7:]))]
            for z,t in zip(parts,P0):
                assert R('1.000001')*(z+eq)<g*g*R(t,1000)
            results=(1+int(10**6*n),)
        print('Projection' if projected else 'Full',j,'error T (1e-9)',1+int(10**9*et),
               'data (1e-6)',*results,flush=True)
        data.append((g,q,eq))
    for i,((g,q,eq),(h,r,er)) in enumerate(zip(data,data[1:])):
        delta=o.norm([v-w for v,w in zip(q,r)])+eq+er
        k=R('6.75')*h*h*delta**2+(h-g)**2+(h*h-g*g)*delta
        assert (5 if projected else 4)*10**6*k<K[i]
        if projected:
            assert K[i]<d[i]+d[i+1]-4*(p[i]+p[i+1])
    print('All node and interpolation bounds checked.',flush=True)


if __name__=='__main__':
    spectra()
    o.fock.check_exp_constant()
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'independent_nodes'
        src=Path(o.fock.__file__).with_suffix('.cpp')
        subprocess.run(['g++','-std=c++17','-O2','-fsanitize=undefined',
            '-fno-sanitize-recover=all',str(src),'-o',str(exe)],check=True)
        for extended in (0,1,2):
            for projected in (True,False):
                oscillators(exe,extended,projected)
    print('Alternate spectral and oscillator checks passed for 7.65, 7.70 and 7.75.')
