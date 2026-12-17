"""Fresh SP and SX oscillator enclosures at larger cutoff and new nodes.

Requires verify_scalar_fock.py and verify_scalar_fock.cpp. The two files
must be in this directory. A g++ build
with -fsanitize=undefined is used. Run without -O. Python 3.10+.
"""
from fractions import Fraction as R
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Assertions required")
sys.dont_write_bytecode=True
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[v]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0, str(here))

import verify_scalar_fock as fock

D=2**44
assert fock.Q==D
first=(28662703153688,10130612037868,94703138167101,244524449555935)
last=(29382382605593,10573481704695,95505728502166,246909937913034)
# One more shell than SU. The occupation set is n1 + 2 n2 <= 8.
cutoff=[(i,j) for j in range(5) for i in range(9-2*j)]
assert len(cutoff)==25
coeff=(431,236,171,85,49,25,10,4)


def mean(poly):
    return sum(a/(2*i+1) for i,a in enumerate(poly))


def norm(poly,projected=False):
    square=sum(c*d/(2*i+2*j+1) for i,c in enumerate(poly) for j,d in enumerate(poly))
    if projected:
        square-=mean(poly)**2
    assert square>=0
    return R(1+isqrt((square*10**28)//1),10**14)


def evaluate(exe,k,m,params=None):
    if params is None:
        params=[((3800-k)*u+(k-3750)*v)//50 for u,v in zip(first,last)]
    B=params[:2]
    W=params[2:]
    b=[R(i,D) for i in B]
    w=[R(i,D) for i in W]
    s=m-2*sum(t/r for t,r in zip(b,w))
    assert s>0 and min(params)>0
    q,eq=fock.input_polynomial(m,B,W)
    assert eq<R(1,10**38) and abs(mean(q)-m)<eq
    Zabs,tail=fock.scalar_tail(cutoff,b,w,s)
    nodes,gap,_=fock.quadrature(s,count=10)
    blocks=fock.matrices(cutoff,B,W)
    assert sum(t[0] for t in blocks)==1484
    lower=upper=R(0)
    P=[R(0)]*51
    for h,r,_ in nodes:
        lo,hi,p,_=fock.node_result(exe,blocks,h)
        assert lo>0 and hi>=lo and min(p)>=0
        lower+=lo*r
        upper+=hi*r
        P=[v+r*u for u,v in zip(p,P)]
    total=tail+2*Zabs*gap+2*fock.ETA*upper
    errorZ=total+upper-lower
    errorP=total+5*fock.DELTA*upper+(1+fock.DELTA)**2*upper-sum(P)
    assert lower>errorZ and errorP>=total
    errorT=(errorZ+errorP)/lower
    assert errorT<R(1,10**7)
    residual=[x-(R(k,2000)**2)*p/lower for x,p in zip(q,P)]
    err=eq+R(k,2000)**2*errorT
    return q,eq,residual,err,errorT


def nodes(exe,sx,projected):
    if sx:
        g0=R('1.8875')
        ks=(3775,3787,3795,3799,3800) if projected else tuple(range(3775,3801,5))
        alpha=R('1.066')
        d=(10435,5794,2687,1130,740)
        p=(529,276,123,71,68)
        I=(6181,2758,691,44) if projected else (2145,)*5
        midpoint,low,high,tol=map(R,('.4286','.561','.5627','.000749'))
    else:
        g0=R('1.875')
        ks=(3750,3762,3770,3774,3775) if projected else tuple(range(3750,3776,5))
        alpha=R('1.062')
        d=(10238,5610,2511,957,569)
        p=(555,276,108,67,72)
        I=(6077,2711,680,43) if projected else (2102,)*5
        midpoint,low,high,tol=map(R,('.4303','.5626','.5643','.000579'))
    data=[]
    for i,k in enumerate(ks):
        g=R(k,2000)
        m=g*(alpha if projected else R('1.058')+R('.32')*(g-R('1.875')))
        q,eq,Dg,err,errorT=evaluate(exe,k,m)
        if projected:
            lower=mean(Dg)-err
            upper=norm(Dg,True)+err
            assert 10**6*lower>d[i] and 10**6*upper<p[i]
            assert d[i]-3*p[i]>0
            extra=(int(10**6*lower),1+int(10**6*upper))
        else:
            assert low<m/(g*g)<high
            assert (q[0]-eq)/(g*g)>midpoint
            assert (m-q[0]+eq)/(g*g)<R('.1324')
            assert norm(Dg)+err<tol
            if sx:
                parts=[abs(x) for x in q[:7]]+[sum(map(abs,q[7:]))]
                for actual,limit in zip(parts,coeff):
                    assert R('1.000001')*(actual+eq)/(g*g)<R(limit,1000)
            extra=(1+int(10**6*(norm(Dg)+err)),)
        print('Projected' if projected else 'Full', k, 'T upper error (1e-9)', 1+int(errorT*10**9),
              'mean and centered norm' if projected else 'norm', 'in 1e-6', *extra,flush=True)
        data.append((g,q,eq))
    errors=[]
    for i,((g,q,eq),(h,r,er)) in enumerate(zip(data,data[1:])):
        diff=norm([x-y for x,y in zip(q,r)])+eq+er
        K=R('6.75')*h*h*diff*diff+(h-g)**2+(h*h-g*g)*diff
        assert 4*K*10**6<I[i]
        if projected:
            assert I[i]<d[i]+d[i+1]-3*(p[i]+p[i+1])
        errors.append(1+int(4*K*10**6))
    print("4K upper in 1e-6", *errors, flush=True)
    if not projected:
        assert tol+R(I[0],16*10**6)<(R('.000884') if sx else R('.000711'))
        assert 1+R('.0025')**2/(4*g0*g0)<R('1.000001')


if __name__=='__main__':
    fock.check_exp_constant()
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'independent_nodes'
        src=Path(fock.__file__).with_suffix('.cpp')
        subprocess.run(['g++','-std=c++17','-O2','-fsanitize=undefined',
            '-fno-sanitize-recover=all',str(src),'-o',str(exe)],check=True)
        for sx in (False,True):
            for projected in (True,False):
                nodes(exe,sx,projected)
    print('The larger occupation and quadrature calculations confirm both sets of node bounds.')
