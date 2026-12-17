"""Exact certificate for P131.
Run python3 verify_pauli.py in the same directory as verify_fjump.py.
"""
from verify_fjump import r, R, P, U, upperDerivative, S

def ceil(x):
    return -(-x.numerator//x.denominator)

def exp_bounds(x):
    """Enclose e^x by range reduction, Taylor bounds and squaring."""
    if x<0:
        lo,hi=exp_bounds(-x)
        return 1/hi,1/lo
    y=x/1024
    assert 0<=y<=r(1,2)
    l=h=L=H=S
    for j in range(1,26):
        d=j*y.denominator
        l=l*y.numerator//d
        h=-(-h*y.numerator//d)
        L+=l
        H+=h
    H+=h
    for _ in range(10):
        L=L*L//S
        H=-(-H*H//S)
    return r(L,S),r(H,S)

def exponential(x):
    return exp_bounds(x)[1]

def cap_upper(t,u):
    """Upper bound for exp(Gamma) on [t,u]."""
    z=3*u/2
    a,b=exp_bounds(z)
    return (b-1/b)/(2*z)*exponential(z*(a*a+1)/(a*a-1)-1-t*t/2)

def certify_laplace(osc=False):
    # In t: [0,8] at width 1/64. In D: width 1/100, covering [0,7/10] or [0,8/3].
    grid=[(r(i,64),r(i+1,64)) for i in range(512)]
    E=[cap_upper(t,u) for t,u in grid]
    accepted=0
    depth=0
    scale=10**12
    base=2**20
    for j in range(267 if osc else 70):
        l,h=r(j,100),r(j+1,100)
        theta=r(9,10)+4*h/3
        coeff=[]
        for (t,u),e in zip(grid,E):
            if osc:
                z=r(8,3)
                w=min(u,max(t,z))
                B=1+theta*h
                e=exponential((theta*h*w*w-B*max(0,w-z/B)**2)/2)
            q=h*max(theta*t*t/2-t,theta*u*u/2-u)
            f=(exponential(q)-1)/h
            g=(e*exponential(-h*t)-1)/h
            if not l and e>=1:
                c=f
            else:
                if l:
                    g=max(g,(e*exponential(-l*t)-1)/l)
                c=min(f,g)
            coeff.append(ceil(scale*c))
        assert coeff[0]==0 and coeff[1]<0
        neg=[min(0,a) for a in coeff[:0:-1]]
        pos=[max(0,a) for a in coeff[:0:-1]]
        # Divide polynomial by its indeterminate. Upper Horner bounds.
        todo=[(0,base,0)]
        while todo:
            a,b,n=todo.pop()
            L=H=0
            for x,y in zip(neg,pos):
                L=x-((-L*a)//base)
                H=y-((-H*b)//base)
            if L+H<0:
                accepted+=1
                depth=max(depth,n)
            else:
                assert b-a>1,(j,a,b)
                c=(a+b)//2
                todo.extend([(a,c,n+1),(c,b,n+1)])
    print("Laplace intervals",accepted,"depth",depth,flush=True)

if __name__=='__main__':
    certify_laplace()
    certify_laplace(True)

def positive_quartic(a,b,c,d,e,u):
    """Strict positivity of a+bD+...+eD^4 on [0,u] via Bernstein form."""
    if a<=0:
        return False
    scale=10**12
    A,B,C,D,E=[(12*v*u**i*scale).__floor__() for i,v in enumerate((a,b,c,d,e))]
    # Scale Bernstein controls by 12 (already in A,...,E).
    values=(A,A+B//4,A+B//2+C//6,A+3*B//4+C//2+D//4,A+B+C+D+E)
    todo=[(values,0)]
    while todo:
        (a,b,c,d,e),n=todo.pop()
        if min(a,b,c,d,e)>0:
            continue
        if n>=12 or min(a,e)<=0:
            return False
        m=a+4*b+6*c+4*d+e
        todo.append(((16*a,8*(a+b),4*(a+2*b+c),2*(a+3*b+3*c+d),m),n+1))
        todo.append(((m,2*(b+3*c+3*d+e),4*(c+2*d+e),8*(d+e),16*e),n+1))
    return True

def quartic(l,h,pmin,pmax,H,J,C,limit):
    dl,dh=1-h,1-l
    q=dl*dl
    a,b=r(9,10),r(4,3)
    v=2*H/dh
    p=pmin
    w=max(C,0)
    q0=R(l)+q*q+v*q*p+J*p**3-w*pmax**2
    q1=2*q*a+v*(q+a*p)+3*J*p*p-2*w*pmax
    q2=a*a+2*q*b+v*(a+b*p)+3*J*p-w
    q3=2*a*b+v*b+J
    q4=b*b
    return positive_quartic(q0,q1,q2,q3,q4,limit)

def region(l,h,x,y,tail):
    dl,dh=1-h,1-l
    cl,ch=1-dh*dh,1-dl*dl
    limit=r(8,3)
    C=6*ch+2*upperDerivative(l,h)**2
    if tail:
        # r=1/P(X) in [0,1/5] when X>=5.
        pmin,pmax=dl*x,dh*y
        H=dl*(1+dl)*x/(1+1/(25*dl))
        J=H*(1+2*dh)/(dh*(1+dh))
        C+=dh*(1+dh)
    else:
        pmin=dl/P(y)[1]
        pmax=dh/P(x)[0]
        W=y+P(-y)[1]
        if ch*W<=2*dl*pmin:
            return True
        u=U(h,y)
        limit=min(limit,u-pmin)
        if limit<=0:
            return True
        B=P(-x)[1]
        H=max(2*dl*dl/W,min(dl*ch,dh*cl)/u)
        X=max(0,(cl/u-dh*B)/(dh+B*u))
        z=P(-y)[0]
        L=max(1/h,(x+z/(dh*(dh+z*u)))/u)
        J=H*((1+2*dh)/(dh*(1+dh))+max(0,L-1/l))
        assert x+P(-x)[0]>0
        C+=min(0,y-X)*H+max(0,y-X)*dh*(1+dh)/(x+P(-x)[0])
    return quartic(l,h,pmin,pmax,H,J,C,limit)

def certify_quartic():
    assert R(r(4,5))>r(49,8)*r(20,17)**2
    assert R(r(83,100))>r(49,8)*r(4,3)**2
    # d<=3/20, p<=min(1/(d|X|), d|X|+3/20+D) in the p bound for X<0.
    from math import isqrt
    for i in range(267):
        a,b=r(i,100),r(i+1,100)
        v=b+r(3,20)
        root=r(1+isqrt((100*v.numerator//v.denominator)**2+40000),100)
        assert root**2>v*v+4
        q=r(9,10)*a+r(4,3)*a*a
        assert R(r(85,100))+q*q>(6+r(1,8)+r(3,20)*r(23,20))*((v+root)/2)**2
    for tail in [True,False]:
        count=depth=0
        x,y,scale=(r(0),r(1,5),1) if tail else (r(-5),r(5),10)
        for l,h in [(r(0) if tail else r(1,100),r(1,10)),(r(1,10),r(2,5)),(r(2,5),r(85,100))]:
            todo=[(l,h,x,y,0)]
            while todo:
                a,b,c,d,n=todo.pop()
                if region(a,b,c,d,tail):
                    count+=1
                    depth=max(depth,n)
                else:
                    assert n<42,(a,b,c,d)
                    if (b-a)*scale>d-c:
                        m=(a+b)/2
                        todo.extend([(a,m,c,d,n+1),(m,b,c,d,n+1)])
                    else:
                        m=(c+d)/2
                        todo.extend([(a,b,c,m,n+1),(a,b,m,d,n+1)])
            print("tail",tail,"k",l,h,"cumulative boxes",count,"depth",depth,flush=True)

if __name__=='__main__':
    certify_quartic()
