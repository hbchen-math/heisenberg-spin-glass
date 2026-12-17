"""Rational arithmetic for P142, Python 3.10+."""
from fractions import Fraction as R
from math import factorial as fac, isqrt

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')

u,theta,c,t=map(R,('.126','.254','5.34','.14'))
lo,L=R('1.8875')**2,R('1.9')**2
base=R('1.066')*R('1.9')
defect=R('1.73')
gamma=R('.000215')


def sqrt_up(x):
    assert x>=0
    return R(1+isqrt((x*10**24)//1),10**12)


def exp_up(t):
    assert 0<t<2
    return sum(t**i/fac(i) for i in range(16))+t**16/(fac(16)*(1-t/17))


def constants():
    assert 1-R('.242')*L>=u
    assert R('.811')*R('3.14159')**2>8
    assert theta*(1+R('.811')*L)<1
    assert c<R('1.5')*lo
    a,A,s=map(R,('.234','.240','.166'))
    assert R('1.066')/R('1.8875')<R('.565')
    envelope=[R(j,1000) for j in (431,236,171,85,49,25,10,4)]
    norm2=sum(x*y/(2*i+2*j+1) for i,x in enumerate(envelope) for j,y in enumerate(envelope))
    assert norm2<R('.341536')
    assert sqrt_up(norm2-R('.561')**2)+R('.002')<s
    det=lambda b:theta*b+2*t*theta*theta*b*b-t*t
    C=lambda b:(theta+(1-theta)**2*b-2*t*(1-b))/det(b)
    b0,b1=u+c*a*a,u+c*(A*A+s*s)
    assert 0<det(u)<det(b0)<det(b1)
    assert theta-t-theta*(1-theta)*b1>0
    assert theta-(1+theta)*t>0
    energy=C(u)+c*a*a*(C(b1)-C(u))/(b1-u)
    shift=c*A*(theta-(1-theta)*t-2*t*t+2*theta*theta*t*b1)/det(b0)
    assert energy<R('4.44') and shift<R('1.725')
    target=sqrt_up(4*R('4.44')/(3*lo))+R('1.725')*2*sqrt_up(R('.006'))/(3*lo)
    assert target**2<defect
    assert (R('2.30')-base)**2/(defect*L**2)<R('.006')
    print("Energy coefficient, shift coefficient, squared factor upper in 1e-6",
          *(1+int(x*10**6) for x in (energy,shift,target**2)))


def response():
    # Keep the angular coefficients, spectral input and local losses of SX.
    kappa=3*lo*(1-R('.242')*L)/4
    def Y(G):
        assert 0<=G<R('.006')
        return base+L*sqrt_up(defect*G)
    def local(z,y,delta,derivative=False):
        p=L*z/2
        w=R('1.633')*p
        second=R('.406')*y-delta
        third=R('.91')*y*p/6
        fourth=R('1.84')*y*p*p/24
        tail=R('.46')*L*w**5/(120*p*p)
        if derivative:
            return (second+3*third/2+2*fourth+5*tail/(2*(1-w/5)))/(1-w*w/(2*(1-w/3)))
        return second+third+fourth+tail/(1-w/6)
    z0=R('.06')
    assert local(z0,L,0)<R('1.53')
    assert Y(gamma+R('.53')*L*z0*z0/4)<R('2.30')
    assert local(z0,R('2.30'),0)<R('.98')
    worst_z=worst_c=0
    for j in range(50):
        y=Y(gamma*(j+1)/50)
        h=R('.002')+sqrt_up(gamma*(j+1)/(50*kappa))
        a=L*(R('.133')+h*sqrt_up(R(25,6)-1)+R('.0192')*R('.64'))+R('.01')
        delta=lo*R('.042')/exp_up(2*a)
        z=z0
        for step in range(2):
            v=sqrt_up(4*gamma*(1-R(j,50))/(lo*(1-local(z,y,delta))))
            assert v<z
            z=v
        worst_z=max(z,worst_z)
        worst_c=max(local(z,y,delta,True),worst_c)

    # Continuous elimination of lambda M.
    margin=1
    for i in range(60,510):
        a,b=R(i,1000),R(i+1,1000)
        s=min(R(1),R('.205')/a)
        r=sqrt_up(1-s*s)
        h3,h4=R('.91'),R('1.84')
        if s*s<=R(4,5):
            h3=min(h3,R('.19')*r**3+R('.3')*r*r*s+R('.735')*r*s*s+h3*s**3)
        if s*s<=R(1,2):
            h4=min(h4,R('.294')*r**4+R('.524')*r**3*s+R('1.266')*r*r*s*s+4*h4*r*s**3+h4*s**4)
        lower,upper=lo*a*a/4,L*b*b/4
        p=L*b/2
        w=R('1.633')*p
        assert 0<w<2 and 0<lower<upper<R(5,2)
        tail=R('.36')*w**6/fac(6)
        tail+=R('.46')*sum((k-5)*w**k/fac(k) for k in range(7,11))
        tail+=R('.46')*6*w**11/(fac(11)*(1-w/10))
        H=3+lower/2-upper**2/6-upper**3/3
        A=(1-gamma)*H-5*gamma/lower+3*R('.025')-tail*L/(p*p)
        B=3*R('.406')+h3*p/3+h4*p*p/24
        E=(H+5/upper)/(defect*L**2)
        assert B>0 and E>0
        y=min(R('2.30'),base+B/(2*E))
        margin=min(margin,A-B*y+E*max(0,y-base)**2)
    print("Radius upper, rotation upper, remote margin lower in 1e-6",
          1+int(worst_z*10**6),1+int(worst_c*10**6),int(margin*10**6))
    assert worst_z<R('.03468') and worst_c<R('.82830') and margin>R('.032')


if __name__=='__main__':
    constants()
    response()
