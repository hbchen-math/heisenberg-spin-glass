from math import isqrt

n = 512
U = 10**12
p = 3141592653589

def ceil(a, b):
    return (a + b - 1)//b

def trig(a, b):
    l, h = p*a//b, ceil((p+1)*a,b)
    lo, hi = lo0, hi0 = l, h
    for k in range(1,10):
        d = U*U*2*k*(2*k+1)
        l, h = l*lo0*lo0//d, ceil(h*hi0*hi0,d)
        if k%2: lo,hi=lo-h,hi-l
        else: lo,hi=lo+l,hi+h
    return lo,hi+1

def m(a):
    return ceil(a*max(12*U*U+3*a*a,11*U*U+7*a*a),18*U*U)

def E(d,h):
    return ceil((U-h-isqrt((U-2*h)*(U*U-d*d)//U))*U,d)

S=0
for i in range(1,n+1):
    s, s0 = i*U//n, (i-1)*U//n
    den = [trig(16*i+k*(n-i),16*(n+i))[0] for k in range(9)]
    for j in range(1,n+1):
        x,x0=j*U//n,(j-1)*U//n
        num = trig(i*j,n*(n+i))[1]
        t=ceil(s*x,U)
        L=s0*x0*(3*U-x0)//(2*U*U)
        v=0
        for k in range(9):
            d=min(U,ceil(U*num,den[k]))
            if k==0:
                e=max(E(d,x//2),E(d,x0//2))
            v+=(1 if k==0 or k==8 else 2)*ceil(U*d,U+isqrt(U*U-d*d))
        A=ceil(s*(U-x0)*e,U*U)+ceil((U-s0)*v,16*U)+ceil((U-L)*m(s)*m(t),U*U)
        S+=(2*i-1)*A*A
print(S)
