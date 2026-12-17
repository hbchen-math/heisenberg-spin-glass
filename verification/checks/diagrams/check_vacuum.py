"""Compare finite Gaussian quadrature and finite oscillator truncation.
Run python3 check_vacuum.py --workers 4 in this directory after check_chaos.py.
A finite-dimensional test, not a thermodynamic extrapolation.
"""
from concurrent.futures import ProcessPoolExecutor
from argparse import ArgumentParser
import csv
from itertools import product
from math import log
import mpmath as mp
from check_chaos import reference

def exp_sym(K):
    E,V=mp.eigsy(K)
    # Orthogonality error for a diagonalization is harmless at this precision.
    return V*mp.diag([mp.exp(z) for z in E])*V.T

def xyz(D):
    inds=[(a,b,c) for a,b,c in product(range(D+1),repeat=3) if a+b+c<=D]
    inv={t:i for i,t in enumerate(inds)}
    matrices=[mp.matrix(len(inds)) for _ in range(3)]
    for k,m in enumerate(matrices):
        for i,a in enumerate(inds):
            if a[k]:
                b=tuple(x-int(k==j) for j,x in enumerate(a))
                j=inv[b]
                m[i,j]=m[j,i]=mp.sqrt(a[k])
    return matrices

def two(g,D):
    K=mp.matrix(D+1)
    for i in range(D):
        K[i,i+1]=K[i+1,i]=g*mp.sqrt(mp.mpf(i+1)/2)
    return (3*exp_sym(K)+exp_sym(-3*K))/4,0

def three(g,D):
    # Orthogonal rotation of the three creation/annihilation pairs.
    # The symmetric spin sector is scalar. The multiplicity-two standard
    # representation acts on the other four spin states, with a common
    # twofold degeneracy. The two traceless exchanges form a real Pauli pair.
    x,y,z=xyz(D)
    h=x.rows
    K=mp.matrix(2*h)
    s=mp.sqrt(2)*g
    K[:h,:h]=-g*x+s*y
    K[h:,h:]=-g*x-s*y
    K[:h,h:]=s*z
    K[h:,:h]=s*z
    V=exp_sym(K)
    B=exp_sym(g*x)/2+(V[:h,:h]+V[h:,h:])/4
    C=y*z-z*y
    # The commutator is supported on the maximal-occupation sector.
    if D:
        assert mp.norm(C)>0
        assert mp.norm(C[:,0])==0
    return B,mp.norm(C)

def test(task):
    n,beta,D=task
    mp.mp.dps=64
    g=mp.mpf(str(beta))/4
    B,comm=(two if n==2 else three)(g,D)
    E,V=mp.eigsy(B)
    assert min(E)>=1-mp.mpf('1e-35')
    logmean=mp.fsum(mp.log(E[j])*V[0,j]**2 for j in range(B.rows))
    meanlog=mp.log(B[0,0])
    q=mp.log(2)+logmean/n
    annealed=mp.log(2)+meanlog/n
    ref=reference('n'+str(n),beta)
    assert meanlog>=logmean-mp.mpf('1e-42')
    if D==0:
        assert abs(q-mp.log(2))<mp.mpf('1e-40')
    if n==2:
        a=g/mp.sqrt(2)
        exact=mp.log(2)+mp.log((3*mp.exp(a*a/2)+mp.exp(9*a*a/2))/4)/2
    else:
        exact=mp.log(2)+(g*g/2+mp.log((1+mp.hyp1f1(1,mp.mpf('0.5'),g*g))/2))/3
    return (n,beta,D,B.rows,mp.nstr(q,16),format(ref,'.15g'),mp.nstr(annealed,16),mp.nstr(exact,16),mp.nstr((meanlog-logmean)/n,12),mp.nstr(comm,8))

if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--workers',type=int,default=4)
    args=ap.parse_args()
    jobs=[(n,b,d) for n in [2,3] for b in [4,8.2,12] for d in ([0,1,2,4,8,16,32,64] if n==2 else [0,1,2,3,4,5,6])]
    with open("vacuum_checks.tsv","w") as f,ProcessPoolExecutor(max_workers=args.workers) as pool:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(['sites','beta','D','oscillator_dimension','vacuum_log','quenched_reference','log_vacuum','annealed_reference','loss_per_site','commutator_Frobenius'])
        for row in pool.map(test,jobs):
            out.writerow(row)
            f.flush()
            print(row,flush=True)
    print(len(jobs),'cases completed')
