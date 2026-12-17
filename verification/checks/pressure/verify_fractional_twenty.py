"""Fractional-power auxiliary certificates through 8.20. Requires the seven verify_eight_*.py
files in configs and their dependencies, plus verify_scalar_endpoint.py.
No arguments checks all intervals. Optional positional arguments select keys in configs.
The last interval can also be run separately as twenty-low and twenty-high.
All decisions use integers or fractions. Run with assertions enabled.
"""
from pathlib import Path
from functools import lru_cache
import sys
if not __debug__:
    raise RuntimeError("Assertions required.")
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from verify_eight_twenty import (R,sqrt_up,up7,down7,up,c2,envelopes,log_box,pr)
from importlib import import_module
configs={
 'five':('1.26','.5468','.549','.421','.4148','.224'),
 'ten':('.945','.5452','.547','.420','.4134','.223'),
 'twelve':('.99','.5445','.546','.420','.4128','.223'),
 'edge':('.99','.5443','.5451','.418','.4124','.223'),
 'sixteen':('.84','.5435','.5446','.418','.41175','.2225'),
 'eighteen':('.84','.5429','.5437','.417','.41115','.2221'),
 'twenty':('.85','.5423','.5431','.416','.4106','.2217')}
def run(key):
    key,_,part_name=key.partition("-")
    assert not part_name or (key=="twenty" and part_name in ("low","high"))
    print('Testing',key,part_name,flush=True)
    fact,meanlo,meanhi,central,mid,q1=map(R,configs[key])
    mod=import_module("verify_eight_"+key)
    g0,g1,lo,L,alpha,gamma,eps,cap,z0,base,afun,bound=(
        mod.g0,mod.g1,mod.lo,mod.L,mod.alpha,mod.gamma,mod.eps,
        mod.cap,mod.z0,mod.base,mod.A,mod.bound)
    kappa1=mod.kappa if key=='five' else mod.kappa1
    def vlo(h):
        b=R('.4')
        return lo*(mid+q1*b*b/3+R('.17')*b**4/5-meanhi*b*b-h*sqrt_up(1/b-2*b*b+b**4))/(1-b*b)-R('.005')
    def gainend(e,f,v,a,b,l):
        delta=R('.125')
        T=min(e,pr(v,a)*(e+f*a+(1+delta*a)*(b*a*a-l*a)))
        assert 0<=a<=R('1.5') and 0<e
        assert 2*b+6*b*delta*a<=R('2.24')*T,(e,v,a,b,l,T)
        return lo*T
    @lru_cache(maxsize=5000)
    def localcoeff(v,a,h,extra=0,shift=0):
        assert 0<=shift<=R('.011')
        assert threshold<=v<R('1.70') and 0<a<R('1.00')
        e,f=R('.02855'),R('.05835')
        if v>=R('1.30'):e=R('.02960')
        if v>=R('1.40'):e=R('.03053')
        if v>=R('1.50'):e=R('.03130')
        if v>=R('1.60'):e=R('.03210')
        A0=L*(meanhi+h+shift)-R('1.70')
        b0=max(0,L*(central+h*sqrt_up(R(25,6))+shift)-R('1.70'))
        est=R('.0328')+extra-R('.00015')*R('2.55')-R('.01025')*b0
        ell=R('.000126')*R('2.55')+R('.00552')*b0
        cov=R('.187')
        return up7(c2(v)),down7(min(gainend(e+extra-R('.00052'),f,v,a,R(".01068"),R(".00045")),gainend(est,f,R('1.70'),A0,R('.01068'),ell))),down7(pr(v,a,cov))

    def local_table(n):
        data=[]
        for j in range(n):
            G=gamma*(j+1)/n
            y=up7(base+L*sqrt_up(fact*G))
            h=up7(eps+sqrt_up(G/kappa1))
            a=up7(max(afun(h),L*(meanhi+h+R('.011'))-R('1.70')))
            v=down7(vlo(h))
            c,delta,prob=localcoeff(v,a,h,R('.00154'))
            z=z0
            for step in range(3):
                P=up7(bound(z,y,c,delta))
                zz=sqrt_up(4*gamma*(1-R(j,n))/(lo*(1-P)))
                assert zz<z
                z=zz
            P=up7(bound(z,y,c,delta))
            coeff=up7(4/(lo*(1-P)))
            assert y/lo<R('.634') and v>=threshold
            data.append((gamma*j/n,coeff,y,h,a,v))
        return data

    threshold=R('1.20' if key=='five' else '1.25')
    theta=R('.244')
    N=120
    cut=R('2.15')
    slope=R('.379')
    u=2/L
    ph=(R('.435')+u)/R('1.393')
    K=(u/R('1.393'))**2
    twothirds=sqrt_up(R(2,3))
    sqrt3=sqrt_up(3)
    limit=R('.30')
    low=R('.125' if key=='twenty' else '.14')
    dmax=R('.64')
    iminmax=R('.064')
    p0,r0,s0,u0=map(R,('.055','.028','.068','.025'))
    B,C=u0*r0/2,p0*s0/2
    K0,J0=u0*u0*r0/6,p0*p0*s0/6
    d0=p0-p0*p0/2
    P,Q=(1-p0)*B-K0,(1-p0)*C+J0
    D=d0*(R(1,2)-d0)
    A=(1-2*d0)*P+2*d0*Q
    L0=sqrt_up(p0**4/2+max(R(0),p0*p0/2-A)**2)
    C0=p0*(C-B)-K0-J0-(1-p0)*(B*r0+C*s0)/3+(K0*r0-J0*s0)/4-P**2-Q**2

    def setup():
        assert limit**3>8*gamma*(sqrt3+5*limit/2)
        assert 0<low<limit and r0+s0<=low and p0+u0<=1 and 2*limit*(p0+u0)<1
        assert D>0 and 2*D*low>L0 and D*low*low+C0>L0*low
        assert 2*(p0*sqrt3*limit+B)/(3*g0)<R('.011')
        assert sqrt3<R('1.733') and theta*g1*limit<1
        assert L*R('1.011')<R('4.25')
        assert R('.000126')*R('3.05')+R('.00552')*R('.005')<R('.00045')
        assert R('.00015')*R('3.05')+R('.01025')*R('.005')<R('.00052')
        assert 8*gamma*(dmax+1+4*(dmax-R('.5'))**2)<lo*iminmax**2
        assert cut/L*threshold>R('.62')
        t=R('.82')
        a0=t*(1+t/3)/(R('1.20')*(1+t))
        k=R('1.5')-R(5,6)*(1+t/5)*(1+t)/(1+t/3)**2
        assert 3*lo/(4*(1+L*max(2*a0*a0/3,k*R('.634')**2)))>R('1.77')
        assert 0<1-R('.216')*L
        assert cut/L*9*(1+R('1.20')/3)>5*(1+R('1.20')/5)
        assert c2(R('1.70'))>=slope

    @lru_cache(None)
    def trace(x0,x,l,h):
        if x0==0:
            assert x==low
            return 0,0,0,0,sqrt3*x,x,0
        t0,t1=l*x0,h*x
        radius=twothirds*sqrt_up(x*x-t0*t0/3)
        top=up7(t0/3+radius) if t0>x else x
        bot=max(0,down7(t0/3-radius))
        em=down7(2*(d0*t0+P-Q)/(3*g1))
        ep=up7(2*(p0*sqrt3*x+B)/(3*g0))
        assert 0<em<ep<R('.011')
        shift=up7(2*twothirds*(p0*x+B)/g0)
        return shift,em,ep,t0,t1,top,bot

    @lru_cache(None)
    def eta(x0,x,i0,h1):
        if x0==0:return gamma
        Z=max(0,(i0-x*x/lo)*g0/R('.64'))
        loss=Z**3/(3*s0*s0) if Z<=s0 else Z-2*s0/3
        return up7(gamma-(D*x0*x0-min(L0,p0*p0*h1/2)*x0+C0)-(R(1,2)-x*(p0+u0))*p0**2*loss)

    @lru_cache(maxsize=20000)
    def binary(c0):
        qh=(R('.435')+c0*u)/R('1.393')
        assert 0<c0<1 and 0<qh<ph<1
        return ph*log_box(ph/qh)[0]+(1-ph)*log_box((1-ph)/(1-qh))[0]

    @lru_cache(None)
    def group(j0,j1):
        G0=tables[j0][0]
        G1=gamma*j1/N
        _,_,y,h,a,v=tables[j1-1]
        return G0,G1,max(row[1] for row in tables[j0:j1]),y,h,a,v,sqrt_up(G1/R('1.77'))

    def test(box):
        (x0,x),(l,h1),(i0,i1),(j0,j1)=box
        gap=eta(x0,x,i0,h1)
        g,G,coef,y,h,a,v,correction=group(j0,j1)
        if gap<g or i1<x0*x0/L:return True
        shift,emin,emax,t0,t1,top,bot=trace(x0,x,l,h1)

        z=up7(sqrt_up(coef*(gap-g))+shift)
        m=down7(meanlo-h-twothirds*z)
        b=up7(min(R('.64'),meanhi+h+emax+twothirds*z))
        d=up7(min(b,central+(h+twothirds*z)*sqrt_up(R(25,6))+emax))
        d=min(d,R('.64'))
        assert 0<d<=b<=1 and cut<=y<=cap
        I=up7(sqrt_up(8*gamma*(b+2*(R('.5')+2*max(0,d-R('.5'))**2))/lo))
        if I<i0:return True
        I=min(i1,I)

        out=[]
        for mp,mi in zip((0,'.65','.8','.88','.94'),('.65','.8','.88','.94',1)):
            M0,M1=R(mp),R(mi)
            f=part(x0,x,i0,I,t0,t1,top,bot,y,emin,z,m,b,d,g,G,correction,h,a,v,emax,M0,M1)
            if f is False:return False
            if f is not True:out.append(f)
        if not out:return True
        return tuple(min(v) if j in (1,3,4,5) else max(v) for j,v in enumerate(zip(*out)))

    def part(x0,x,i0,I,t0,t1,top,bot,y,emin,z,m,b,d,g,G,correction,h,a,v,emax,M0,M1):
        # eta >= 1+(M-d)^2/(d*(1-d)) 
        shape=1+4*max(0,M0-d)**2
        if (M0*i0>d*top/g0 or i0*shape>top/g0):return True
        den=1+theta*lo*i0*shape
        k=up7(theta*L*(b/den+d/(2*den*den)))
        if not (0<k<=1 and m-k*top/g0>0):return False
        extra=down7(theta*lo**2*(1-k)*max(0,i0**2*shape-top*x*x/g0**3)/2)
        A0=up7(1+theta**2*L-2*theta*lo*(m-k*top/g0))
        mean=down7(y/L-correction+emin)
        m2=down7(mean-twothirds*z-k*top/g0)
        assert m2>0
        A=up7(1+theta**2*L-2*theta*lo*max(m-k*top/g0,m2))
        assert 0<A<=A0
        qdet=2*theta**3*g0**3/(3*(t1+3*theta*g0*x*x/4))
        if A>2*qdet*x*x:extra+=qdet*x**4/4
        tr=theta*L*I/(1+theta*L*I)
        op=min(theta*g1*d*top/(1+theta*g1*top), d*theta*L*I*M1/(d+theta*L*I*M1))
        small=theta*bot*bot/(1+theta*g1*x)
        e=up7(min(theta*g1*sqrt_up(d)*x,tr)/3)
        if min(op,tr)<small:return True
        S=up7(twothirds*(min(op,tr)-small))
        t=max(0,e-emin)
        V=down7(v-L*t)
        if V<threshold:return False
        upper=up7(max(0,emax-theta*lo*i0/(3*(1+theta*g1*x))))
        c,delta,prob=localcoeff(V,a,h,0,upper)
        assert 1-R('.4')*y*t>0
        Y=up7(y/(1-R('.4')*y*t))
        if R('.035')+R('.145')*Y/lo>R('.36')**2:return False
        p=L*z/2
        q=L*S/2
        w=R('1.633')*(p+q)
        assert w<4
        third=cubic(Y*p/4,lo*prob)+Y*q*R('.311')/4
        fourth=Y*(R('1.84')*(p*p+2*p*q)+R('1.089')*q*q)/12
        tail=L*R('1.633')**5/12*(R('.36')*((p+q)**3-R('.75')*(p**3+3*p*p*q))+R('.46')*(p+q)**3*(w/4)/(1-w/4))
        f1=Y/lo*(R('.91')*(p+q)**3/6+R('1.84')*(p+q)**4/24)+R('.46')*w**5/(120*(1-w/6))
        f0=1-R('.406')*Y/lo*(p+q)**2-f1
        f=1-(R('.406')*Y)**2*q*q/(R('.5')*lo)-f1
        assert 0<f0<1 and 0<f<1
        smallbranch=up7((R('.5')+Y*(R('.91')*p+R('.311')*q)/4+fourth+tail)/f0)
        if smallbranch>R('.80'):return False
        lowmargin=binary(R('.80'))-gamma-x*x*A0/4+extra
        c0=up7((c*Y-delta+third+fourth+tail)/f)
        if c0>=1:return False
        H=binary(c0)
        loss=max(0,x*x*2*theta*lo/(4*L)-4*K*(1-c0)*slope)**2/(8*K*slope*slope)
        assert cut<=y and c0>slope*(y-cut)
        low_y=H-gamma+extra-x*x*A0/4+4*K*(1-c0)*slope*(y-cut)+2*K*slope*slope*(y-cut)**2
        margin=H-gamma+extra-x*x*A/4-loss
        if min(lowmargin,low_y,margin)<=R('.000001'):return False
        return z,V,k,lowmargin,low_y,margin,loss,c0

    def main():
        setup()
        nonlocal tables,cubic
        tables=local_table(N)
        assert max(meanhi+h+twothirds*sqrt_up(k*(gamma-g)) for g,k,y,h,a,v in tables)<R('.64')
        cubic=envelopes()
        stack=[]
        roots=[(R(0),low),(low,limit)]
        if key=='twenty':
            roots=[(R(0),low),(low,R('.14')),(R('.14'),limit)]
            if part_name=='low':roots=roots[:2]
            if part_name=='high':roots=roots[2:]
        for x0,x in roots:
            box=((x0,x),(R(1),R('1.733')),(R(0),iminmax),(0,N))
            stack.append((box,0))
        counts=[0,0,0]
        maxima=[0]*8
        depth=0
        while stack:
            box,level=stack.pop()
            depth=max(level,depth)
            result=test(box)
            if result is True:
                counts[0]+=1
            elif result is False:
                a,b,c,d=box
                weights=[(v-u)*factor for (u,v),factor in zip(box,(600,12,200,1))]
                if a[0]==0:weights[0]=weights[1]=0
                if d[1]-d[0]==1:weights[3]=0
                i=weights.index(max(weights))
                left,right=box[i]
                middle=(left+right)//2 if i==3 else (left+right)/2
                assert level<29 and left<middle<right,box
                for interval in ((middle,right),(left,middle)):
                    stack.append((box[:i]+(interval,)+box[i+1:],level+1))
                counts[1]+=1
            else:
                counts[2]+=1
                z,V,k,l,y,m,loss,c=result
                args=[z,-V,k,-l,-y,-m,loss,c]
                if counts[2]==1 or args[5]>maxima[5]:winning=box
                maxima=[max(u,v) for u,v in zip(maxima,args)] if counts[2]>1 else args
            if sum(counts)%4000==0:print('Progress',counts,box[0],flush=True)
        print('Empty, split and verified boxes, maximum depth',counts,depth)
        print('Bounds in 1e-9 for z, V, k, low angular, low response, margin, loss, c',
              *[s*up(v*10**9) for s,v in zip((1,-1,1,-1,-1,-1,1,1),maxima)])
        print('Least margin cell',winning)
        assert counts[0]+counts[2]==counts[1]+len(roots) and maxima[5]<-R('.000001')
        print('All entropy checks passed.')

    tables=cubic=None
    main()
if __name__=='__main__':
    import verify_scalar_endpoint as se
    d=R(1,3)
    for target in (R('.308753'),R('.304969')):
        actual=se.bound(R('4.2025')*d)
        assert actual<target
        print('Endpoint upper',up(actual*10**6),'in 1e-6',flush=True)
        d=target
    for key in sys.argv[1:] or configs:run(key)
