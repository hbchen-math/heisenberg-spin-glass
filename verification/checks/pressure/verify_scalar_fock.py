"""Certify the scalar crossing using finite oscillator matrices.

Requires Python 3.10+, NumPy, SciPy and g++ with __int128.
Run python3 verify_scalar_fock.py with assertions enabled.  Only the
trial quadrature and eigensystem proposals use floating point arithmetic.
Integer tests in this file and verify_scalar_fock.cpp certify both.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt, prod
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_genlaguerre

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

Q, U, OUT = 1 << 44, 1 << 52, 1 << 76
SCALE = 1 << 136
DEG = 50
DELTA = F(1, 1<<42)
EPSILON = F(1, 1<<35)
ETA = F(12,Q) + EPSILON + 256*DELTA
EXPLOSS = F(1,10**12)
assert ETA < F(1,1<<33)

# Maximal elements of the respective downward-closed occupation sets.
SMALL = [(0,0,3),(0,2,2),(0,5,0),(1,3,1),(2,1,2),(2,4,0),(3,0,2),
         (3,2,1),(4,3,0),(5,1,1),(6,0,1),(6,2,0),(7,1,0),(9,0,0)]
LARGE = [(0,1,3),(0,4,1),(1,0,3),(1,2,2),(1,5,0),(2,3,1),(3,1,2),
         (3,4,0),(4,2,1),(5,0,2),(5,3,0),(6,1,1),(7,0,1),(7,2,0),
         (8,1,0),(10,0,0)]

def floor(x, d=SCALE):
    return F((d*x)//1,d)

def ceil(x, d=SCALE):
    return -floor(-x,d)

def downset(maximal):
    return sorted(set().union(*(set(product(*(range(t+1) for t in u)))
                                for u in maximal)))

def exps(x):
    """Enclose exp(x) for a rational x."""
    if x < 0:
        a,b=exps(-x)
        return floor(1/b), ceil(1/a)
    m=0
    while x > F(1,2):
        x/=2
        m+=1
    term=total=F(1)
    for i in range(1,41):
        term*=x/i
        total+=term
    a,b=floor(total),ceil(total+term*x/41/(1-x/42))
    for _ in range(m):
        a,b=floor(a*a),ceil(b*b)
    return a,b

def scalar_tail(D, amp, omega, s):
    """Upper bound on weights of all paths discarded in the cutoff."""
    Z=exps(sum(3*b/w for b,w in zip(amp,omega)))[1]
    pminus=[]; pplus=[]; up=[]
    for j,(b,w) in enumerate(zip(amp,omega)):
        # Occupation and jump generating functions, enclosed by positivity.
        r,R=exps(-w)
        Z=ceil(Z/(1-R)**3)
        L,U=3*b/w**2*(1-R),3*b/w**2*(1-r)
        nmax=max(t[j] for t in D)
        pl=[floor((1-R)**3*exps(-U)[0])]
        pu=[ceil((1-r)**3*exps(-L)[1])]
        ju=[ceil(w*U*pu[0])]
        for n in range(1,nmax+1):
            pl.append(floor(sum(pl[n-i]*(3*r**i+L*(1-R)*i*r**(i-1))
                                for i in range(1,n+1))/n))
            pu.append(ceil(sum(pu[n-i]*(3*R**i+U*(1-r)*i*R**(i-1))
                               for i in range(1,n+1))/n))
            ju.append(ceil(w*U*pu[-1]+R*ju[-1]))
        pminus.append(pl); pplus.append(pu); up.append(ju)
    theta=1
    for t in D:
        theta-=prod(pminus[j][v] for j,v in enumerate(t))
        for j,v in enumerate(t):
            if t[:j]+(v+1,)+t[j+1:] not in D:
                theta+=up[j][v]*prod(pplus[i][t[i]] for i in range(len(t)) if i!=j)
    assert theta>0
    return Z, ceil(2*(1+s)*exps(s/2)[1]*Z*theta)

def quadrature(s, count=9):
    """Propose positive radial nodes, then compare exact moments."""
    x,w=roots_genlaguerre(count, .5)
    nodes=[(round(float(np.sqrt(2*float(s)*u))*Q),F(round(float(v)*(1<<64)),1<<64))
           for u,v in zip(x,w/w.sum())]
    assert all(0<=h<=16*Q and v>0 for h,v in nodes)
    K=30
    gap=sum(abs((2*k+1)*(s/2)**k/factorial(k)-
                sum(v*F(h,Q)**(2*k) for h,v in nodes)/factorial(2*k))
            for k in range(K+1))
    rho=(s/2)*(2*K+5)/(2*K+3)/(K+2)
    tau=max(F(h,Q)**2 for h,v in nodes)/((2*K+3)*(2*K+4))
    assert 0<=rho<1 and 0<=tau<1
    gap+=(2*K+3)*(s/2)**(K+1)/factorial(K+1)/(1-rho)
    gap+=sum(v*F(h,Q)**(2*K+2) for h,v in nodes)/factorial(2*K+2)/(1-tau)
    def score(h):
        return (F(h,Q)**2/s-3)/(2*s)
    gap1=sum(abs(k/s*(2*k+1)*(s/2)**k/factorial(k)-
                 sum(v*score(h)*F(h,Q)**(2*k) for h,v in nodes)/factorial(2*k))
             for k in range(K+1))
    rho1=rho*(K+2)/(K+1)
    assert rho1<1
    gap1+=(K+1)/s*(2*K+3)*(s/2)**(K+1)/factorial(K+1)/(1-rho1)
    gap1+=sum(v*abs(score(h))*F(h,Q)**(2*K+2) for h,v in nodes)/factorial(2*K+2)/(1-tau)
    return [(h,v,score(h)) for h,v in nodes],ceil(gap),ceil(gap1)

def triples(n):
    return [(a,b,n-a-b) for a in range(n+1) for b in range(n-a+1)]

def matrices(D, amps, freqs):
    """Construct integer Hermitian matrices. Frequencies and b are in units 1/Q."""
    group={}
    for t in D:
        for v in product(*(triples(n) for n in t)):
            w=sum(v,())
            k=2*(sum(w[1::3])-sum(w[2::3]))
            for a in (-1,1):
                group.setdefault(k+a,[]).append((a,w))
    assert sorted(group)==list(range(min(group),max(group)+1,2))
    blocks=[]
    previous=[]
    for k,basis in sorted(group.items()):
        basis.sort()
        assert [w for a,w in basis if a==1]==previous
        previous=[w for a,w in basis if a==-1]
        neg=len(previous)
        idx={v:i for i,v in enumerate(basis)}
        n=len(basis)
        assert n==len(idx)<=4096
        diag=[]
        edges=[]
        for i,(a,w) in enumerate(basis):
            diag.append(-sum(f*sum(w[3*j:3*j+3]) for j,f in enumerate(freqs)))
            for j,m in enumerate(w):
                if j%3==0:
                    aa,sign,factor=a,a,m+1
                elif (j%3==1)==(a>0):
                    aa,sign,factor=-a,1,2*(m+1)
                else:
                    continue
                col=idx.get((aa,w[:j]+(m+1,)+w[j+1:]))
                if col is not None:
                    edges.append((i,col,sign*isqrt(amps[j//3]*factor*Q)))
        assert len({(min(i,j),max(i,j)) for i,j,v in edges})==len(edges)
        blocks.append((n,neg,diag,edges))
    assert not previous
    return blocks

def node_data(blocks,h):
    words=[np.array([len(blocks)],dtype=np.int64).tobytes()]
    for n,neg,diag,edges in blocks:
        diag=[v+(-h if i<neg else h) for i,v in enumerate(diag)]
        assert all(abs(v)<=128*Q for v in diag)
        assert all(abs(v)<=128*Q for i,j,v in edges)
        H=np.diag(np.array(diag,dtype=float))
        for i,j,v in edges:
            H[i,j]=H[j,i]=v
        # Only this eigensystem proposal is in floating point.
        H/=Q
        E,W=eigh(H,driver="evd",check_finite=False,overwrite_a=True)
        words.extend([np.array([n,neg,*diag,len(edges)],dtype=np.int64).tobytes(),
                      np.array(edges,dtype=np.int64).tobytes(),
                      np.rint(E*Q).astype(np.int64).tobytes(),
                      np.rint(W.T*U).astype(np.int64).tobytes()])
    return b"".join(words)

def check_exp_constant():
    # The alternating sum ending with the 19th power bounds exp(-1/4) below.
    c=sum(F(-1,4)**j/factorial(j) for j in range(20))
    f=3591584682430698960
    assert f==(c*(1<<62))//1
    assert c+F(1,4)**20/factorial(20)<F(f+1,1<<62)
    # Check the accumulated relative losses in 18 Taylor terms and normalization.
    u=F(1,1<<62)
    tail=F(1,2)**19/factorial(19)/(1-F(1,40))
    loss=36*u+tail+2*u+u
    for _ in range(9):
        loss=2*loss+u
    assert loss<EXPLOSS

def node_result(exe,blocks,h):
    output=subprocess.check_output([str(exe)],input=node_data(blocks,h))
    z,*p=map(int,output.split())
    assert z>0 and len(p)==DEG+1 and min(p)>=0
    dim=sum(block[0] for block in blocks)
    lower=F(z,OUT)
    upper=(lower+F(dim,OUT))/(1-EXPLOSS)
    poly=[F(v,3*OUT) for v in p]
    mass=(1+DELTA)**2*upper-sum(poly)
    assert mass>=0
    return lower,upper,poly,mass

def compile_checker(exe):
    check_exp_constant()
    src=Path(__file__).with_suffix(".cpp")
    subprocess.run(["g++","-std=c++17","-O3",str(src),"-o",str(exe)],check=True)

# Polynomial coefficients are in the basis (1-2t)^(2j).
def mark_polynomial(exe,mass,amps,freqs,maximal):
    assert min(amps)>0 and min(freqs)>0
    omega=[F(u,Q) for u in freqs]
    amp=[F(v,Q) for v in amps]
    s=mass-2*sum(b/w for b,w in zip(amp,omega))
    assert s>0
    D=downset(maximal)
    Zabs,tail=scalar_tail(D,amp,omega,s)
    nodes,gap,gap1=quadrature(s)
    blocks=matrices(D,amps,freqs)
    lower=upper=missing=F(0)
    z1=k1=ez1=ek1=F(0)
    poly=[F(0)]*(DEG+1)
    print("occupations",len(D),"dimension",sum(t[0] for t in blocks),
          "maximum block",max(t[0] for t in blocks),flush=True)
    for h,v,W in nodes:
        lo,hi,p,m=node_result(exe,blocks,h)
        z1+=v*W*lo
        k1+=v*W*mean(p)
        ez1+=v*abs(W)*(hi-lo+2*ETA*hi)
        ek1+=v*abs(W)*(m+(2*ETA+5*DELTA)*hi)
        lower+=v*lo
        upper+=v*hi
        missing+=v*m
        poly=[x+v*y for x,y in zip(poly,p)]
        print(".",end="",flush=True)
    # exp(eta)<=2. This estimate is used for the Duhamel difference only.
    trace_err=tail+2*Zabs*gap+2*ETA*upper
    errZ=trace_err+upper-lower
    errK=trace_err+5*DELTA*upper+missing
    p=[floor(x/lower) for x in poly]
    err=ceil((errZ+errK)/lower+F(DEG+1,SCALE))
    print(" trace lower numerator",int(lower*10**9),"in units 1e-9")
    print("upper bounds in units 1e-15 for cutoff, moment, mark-mass, total T",
          *(int(ceil(a,10**15)*10**15) for a in (tail,2*Zabs*gap,missing,err)),
          flush=True)
    assert 2*Zabs*gap<F("2e-13") and missing<F("2.2e-11")
    if maximal==LARGE:
        assert tail<F("5.45e-9") and err<F("1.12e-9")
    else:
        assert tail<F("8.24e-8") and err<F("1.18e-8")
    L=lower-errZ
    H=lower+errZ
    assert L>0
    for w in omega:
        r,R=exps(-w)
        L*= (1-R)**3
        H*= (1-r)**3
    # Derivative in the constant direction, via the Gaussian score.
    tail1=tail*((3+s)/(2*(1+s))+3/s)
    ez1+=tail1+2*Zabs*gap1
    ek1+=tail1+2*Zabs*gap1
    b=(k1-mean(p)*z1)/lower
    eb=(ek1+ez1+err*abs(z1)+errZ)/lower
    return p,err,(floor(L),ceil(H),floor(b-eb),ceil(b+eb))

def input_polynomial(mass,amps,freqs):
    """Enclose s+sum b_j C_j. For a test direction the b_j may be signed."""
    p=[F(0)]*(DEG+1)
    eps=F(0)
    s=mass
    for B,W in zip(amps,freqs):
        b=F(B,Q)
        x=F(W,2*Q)
        s-=b/x
        a,A=exps(x)
        c,C=exps(-x)
        assert a>C
        lower=[floor(2*x**(2*i)/(A-c)/factorial(2*i)) for i in range(DEG+1)]
        err=(A+C)/(a-C)-sum(lower)
        assert err>=0
        p=[v+b*w for v,w in zip(p,lower)]
        eps+=abs(b)*err
    p[0]+=s
    return [floor(v) for v in p],ceil(eps+F(DEG+1,SCALE))

def inner(f,g):
    # Exact integral from t=0 to 1 by convolution of coefficients.
    c=[F(0)]*(2*DEG+1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            c[i+j]+=x*y
    return sum(x/(2*i+1) for i,x in enumerate(c))

def mean(f):
    return sum(x/(2*i+1) for i,x in enumerate(f))

def norm(f,center=False):
    v=inner(f,f)
    if center:
        v-=mean(f)**2
    assert v>=0
    return F(isqrt((v*SCALE**2)//1)+1,SCALE)

def certificate_inputs(exe):
    mass=F("6.78835963")/4
    amps=[20130876043247,10863025883586,824492143490]
    freqs=[75632519221099,180784535646711,352293712105019]
    step=F(1,1000)
    shift=[-4665984923,8872815318,784277951]
    print("integers",amps,freqs,shift,flush=True)
    q,eq=input_polynomial(mass,amps,freqs)
    u,eu=input_polynomial(F(1),[1000*a for a in shift],freqs)
    assert max(eq,eu)<F("2e-39")
    t,et,extra=mark_polynomial(exe,mass,amps,freqs,LARGE)
    plus,ep,_=mark_polynomial(exe,mass+step,[a+b for a,b in zip(amps,shift)],freqs,SMALL)
    minus,em,_=mark_polynomial(exe,mass-step,[a-b for a,b in zip(amps,shift)],freqs,SMALL)
    return mass,step,q,eq,u,eu,t,et,plus,ep,minus,em,extra

def sign(inputs,beta,sign):
    mass,h,q,eq,u,eu,t,et,plus,ep,minus,em,extra=inputs
    g=beta/4
    lam=g*g
    c=1-F(".326")*lam
    assert c>0
    d=[lam*x-y for x,y in zip(t,q)]
    ed=lam*et+eq
    residual=norm(d)+ed
    distance=residual/c
    nu=norm(u)+eu
    test=[v-lam*(x-y)/(2*h) for v,x,y in zip(u,plus,minus)]
    ec=eu+lam*((ep+em)/(2*h)+F("87.75")*h*h*nu**3/6+F("13.5")*distance*nu/2)
    dual_error=norm(test,True)+ec
    assert mean(test)>F("1.29")
    value=inner(u,d)-mean(test)*(g-mass)
    error=nu*ed+eu*residual+dual_error*distance
    print("beta",beta,"sign",sign)
    print("upper bounds in units 1e-12 for residual, distance, dual, final error",
          *(int(ceil(v,10**12)*10**12) for v in (residual,distance,dual_error,error)))
    print("lower bounds in units 1e-12 for signed value and margin",
          *(int(floor(v,10**12)*10**12) for v in (sign*value,sign*value-error)),flush=True)
    assert sign*value>error
    assert residual<F("1.66e-7") and distance<F("2.72e-6")
    assert dual_error<F(".000302") and error<F("4.04e-9")
    assert sign*value>(F("5.84e-9") if sign<0 else F("1.255e-8"))

def logbounds(x):
    a,b=F(0),F(8)
    assert 1<x<exps(b)[0]
    for _ in range(50):
        h=(a+b)/2
        l,u=exps(h)
        if l>x:
            b=h
        elif u<x:
            a=h
        else:
            # The logarithm is 1-Lipschitz on [1,infinity).
            assert l>1
            return h-(u-l),h+(u-l)
    return a,b

def report_interval(name,a,b):
    assert a<b
    print(name,"interval in units 1e-12",
          int(floor(a,10**12)*10**12),int(ceil(b,10**12)*10**12),flush=True)

def constants(inputs,beta_lo,beta_hi):
    mass,h,q,eq,u,eu,t,et,plus,ep,minus,em,extra=inputs
    zlo,zhi,blo,bhi=extra
    assert F("13.81135333")<zlo<=zhi<F("13.81135336")
    assert F("-.10550131")<blo<=bhi<F("-.10550129")
    a,b=beta_lo/4,beta_hi/4
    assert a<mass<b
    l,L=a*a,b*b
    l0=mass*mass
    c=1-F(".326")*L
    d=1-F(".272")*L
    assert 0<c<d
    residual=lambda w:[w*x-y for x,y in zip(t,q)]
    D=max(norm(residual(w)) for w in (l,L))+L*et+eq
    Dp=max(norm(residual(w),True) for w in (l,L))+L*et+eq
    shift=max(mass-a,b-mass)
    projected=(Dp+L*shift)/d
    distance=projected+shift
    # Strong concavity bounds the difference in the value.
    n=norm(q)
    assert n>1>eq+F(1,SCALE)
    penalty_lo=3*(n-eq-F(1,SCALE))**2/(4*L)
    penalty_hi=3*(n+eq)**2/(4*l)
    p_lo=logbounds(zlo)[0]-penalty_hi
    p_hi=logbounds(zhi)[1]-penalty_lo+3*D**2/(4*l*c)
    report_interval("pressure",p_lo,p_hi)
    assert F("1.83099151")<p_lo<=p_hi<F("1.83099154")
    # The mean of the exact q_* at the crossing is g_c.
    n0=norm(q,True)
    rlo=n0-F(1,SCALE)-eq-projected
    rhi=n0+eq+projected
    assert rlo>0
    dp_lo=3*(l+rlo*rlo)/(8*b**3)
    dp_hi=3*(L+rhi*rhi)/(8*a**3)
    report_interval("slope",dp_lo,dp_hi)
    assert F(".2340769")<dp_lo<=dp_hi<F(".2340771")
    # Critical slope of the scalar susceptibility via the Schur complement.
    nu=norm(u)+eu
    test=[v-l0*(x-y)/(2*h) for v,x,y in zip(u,plus,minus)]
    ec=eu+max(l0-l,L-l0)*nu+l0*((ep+em)/(2*h)+F("87.75")*h*h*nu**3/6
                               +F("13.5")*distance*nu)
    v=norm(test,True)+ec
    h0=inner(u,test)
    eh=eu*norm(test)+nu*ec
    sigma_lo=h0-eh-v*v/d
    sigma_hi=h0+eh
    u0=inner(u,q)
    e0=eu*n+nu*(eq+distance)+v*rhi/d
    assert sigma_lo>0 and u0>e0
    ylo=(u0-e0)/sigma_hi
    yhi=(u0+e0)/sigma_lo
    eps_lo=(2*ylo/b-1)/(4*b)
    eps_hi=(2*yhi/a-1)/(4*a)
    assert eps_lo>0
    report_interval("susceptibility slope",eps_lo,eps_hi)
    report_interval("cubic coefficient",eps_lo**3/2,eps_hi**3/2)
    assert F(".08349")<eps_lo<=eps_hi<F(".08369")
    assert F(".000291")<eps_lo**3/2<=eps_hi**3/2<F(".000294")
    # Field fourth derivative from the constant thermal derivative.
    B_lo=blo-F("13.5")*distance
    B_hi=bhi+F("13.5")*distance
    assert B_hi<0
    rho_lo=F(6,5)*a**5*(1/L-B_hi)**2
    rho_hi=F(6,5)*b**5*(1/l-B_lo)**2
    report_interval("density coefficient",rho_lo,rho_hi)
    assert F("3.4619")<rho_lo<=rho_hi<F("3.4624")

if __name__=="__main__":
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"checker"
        compile_checker(exe)
        inputs=certificate_inputs(exe)
    sign(inputs,F("6.7883596"),-1)
    sign(inputs,F("6.7883597"),1)
    constants(inputs,F("6.7883596"),F("6.7883597"))
    print("Certified 6.7883596 < beta_c < 6.7883597.")
