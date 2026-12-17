"""Usage: python loop_check.py 128 50000. NumPy required.
Columns are mesh, sample count, beta, normalized real trace,
estimated standard error, effective sample size and normalized imaginary trace.
"""
import numpy as np,sys
M=int(sys.argv[1]); n=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 92375+M
rng=np.random.default_rng(seed)
w=8.; m=np.tanh(w/2)/(2*w); D=.9*m
t=np.arange(M)/M
a=np.fft.rfft(.25*np.cosh(w*(.5-t))/np.cosh(w/2)-D).real/M
lam=a[1]
assert lam>max(a[0],a[2:].max()) and a.min()>0
a[1]=0
sd=np.sqrt(M*a/(1-a/lam))
for beta in [20.,40.,60.,80.,100.,140.]:
    acc=[]
    r0=beta*lam/2
    for start in range(0,n,512):
        k=min(n-start,512)
        V=rng.normal(size=(k,2,3))
        V*=np.sqrt(2/np.sum(V*V,axis=(1,2)))[:,None,None]
        r=rng.normal(r0,np.sqrt(lam),size=k)
        G=np.fft.irfft(np.fft.rfft(rng.normal(size=(k,3,M)),axis=-1)*sd,n=M,axis=-1)
        norm=np.sum(G*G,axis=(1,2))/M
        G+=r[:,None,None]*(V[:,0,:,None]*np.cos(2*np.pi*t)+V[:,1,:,None]*np.sin(2*np.pi*t))
        radii=np.sqrt(np.sum(G*G,axis=1))
        logwt=5*np.log(np.maximum(1.e-100,r)/r0)+beta/2*(radii.mean(axis=1)-r)-norm/(2*lam)
        v=.5*np.expm1(-beta*radii/M)
        X,Y,Z=G.transpose(1,0,2)*(-v/radii)[None,:,:]
        h=1+v
        H=np.stack((h+Z,X-1j*Y,X+1j*Y,h-Z),axis=0).transpose(2,0,1).copy()
        a1,b1,c1,d1=1.,0.,0.,1.
        for a0,b0,c0,d0 in H:
            a1,b1,c1,d1=a0*a1+b0*c1,a0*b1+b0*d1,c0*a1+d0*c1,c0*b1+d0*d1
        acc.append((np.where(r>0,logwt,-np.inf),a1+d1))
    logs,tr=map(np.concatenate,zip(*acc))
    wts=np.exp(logs-logs.max());wts/=wts.sum()
    mu=np.dot(wts,tr)
    se=np.linalg.norm(wts*(tr.real-mu.real))*np.sqrt(n/(n-1))
    print(M,n,beta,round(mu.real,7),round(se,7),round(1/(wts@wts)),round(mu.imag,7),flush=True)

