# A185, Section 9. Verify the conditional static transfer margins and alternate cutoff.
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")
from gaussian_hs_verify import E,Fr,C,S,r,V,tay

def dif(f):
 ans=E(0)
 for (i,j,k,l,m,n),c in f.P.items():
  assert not(j or k or m or n)
  if i:ans+=E({(i-1,0,0,l,0,0):i*c})
  if l:ans+=E({(i,0,0,l,0,0):l*c})
 return ans
def heat(t):
 D=r*C+t*S
 N=(r*C-S)*(2*r**2*S+t*(r*C-S))
 U=(r*C-S)**2
 R,Dp=dif(N),dif(D)
 return r**2*D**2*(N+2*U)-2*r**2*D*S*N-D**2*(r**2*dif(R)-8*r*R+20*N)+2*r**2*D*Dp*R-8*r*N*D*Dp+r**2*N*D*dif(Dp)-2*r**2*N*Dp**2
def coeffs():
 h=heat(0);h1=heat(1);hm=heat(-1);h2=heat(2)
 f2=Fr(1,2)*(h1+hm)-h
 f3=Fr(1,6)*(h2-3*h1+3*h-hm)
 f1=h1-h-f2-f3
 assert not (heat(3)-h-3*f1-9*f2-27*f3).P
 return [h,f1,f2,f3]
def bounds():
 I=(V**2).integrate(1,None,0)
 M=2*C**2*S*(r*C-S)-r*I
 H=C**2*(r*C*S+r**2-2*S**2)
 return [M-Fr(1,2)*r*C*S**3, S*(M-Fr(3,100)*r*C*S**3)-Fr(42,25)*H*C]
def verify_thermal_source():
 from gaussian_hs_verify import exp
 U=coeffs()+bounds()
 U[4]+=Fr(1,100)*r*C*S**3
 for j,(P,m) in enumerate(zip(U,[3,3,3,3,16,1])):
  Z=(P*exp(m)).terms()
  M=max(k for i,k in Z)
  assert M in (6,7,20)
  assert sum(abs(c)for c in Z.values())<100
  assert max(i for i,k in Z)<=6
  assert max(abs(k) for i,k in Z if k<M)<=Fr(9,10)*M
  # positive leading coefficient dominates all lower powers at the largest exponent.
  top={i:c for (i,k),c in Z.items()if k==M}
  d=max(top)
  ratio=Fr(1024-d,M)
  assert top[d]>0
  assert top[d]*ratio**d>Fr(1,1000)+sum(max(0,-c)*ratio**i for i,c in top.items() if i<d)
  assert 100*1024**6*9**1024*1000<10**1024
  assert 9*1025**6<10*1024**6
  T=[tay(Z,n) for n in range(1024)]
  assert min(T)>=0
  print(j,'shift',m,'M',M,'terms',len(Z),'sumabs',sum(map(abs,Z.values())),'zeros',T.count(0),'first direct',next(x for x in T if x),'lead',top)

def verify_free():
 def q(t):
  x=t*t
  return 500*(6*x*x-13*x+1)**2/((x+1)**4*(4999*x*x+8848*x+49))
 def p(t):
  x=t*t
  return 29994*x**4-133424*x**3-237171*x**2+83406*x+5159
 def peak(a,b):
  # numerator of the square bounded by one endpoint since bracket is monotone here
  X=Fr(a,1000)**2;Y=Fr(b,1000)**2
  assert (12*X-13)*(12*Y-13)>0
  assert p(Fr(a,1000))*p(Fr(b,1000))<0
  return 500*max(abs(6*t*t-13*t+1) for t in (X,Y))**2/((X+1)**4*(4999*X*X+8848*X+49))
 assert peak(591,592)<Fr(33,100)
 assert peak(2395,2396)<Fr(2,100)
 # q(t)<4/t^4 on t>=10
 grid=200
 integ=sum(q(Fr(n,grid))for n in range(10*grid))/grid
 # rational sum may have large denominator
 total=integ+Fr(35,100)/grid+Fr(4,3000)
 assert Fr(2,3)*total<Fr(2,3)
 print('integral',float(integ),'upper',float(total))
def verify_cut():
 def W(u):return 1-Fr(3,2)*u
 # unbounded positive a, 0<=u<=.1. After harmless rescaling, P=L+Ba
 # and R=P [w(38-5a)+8uP] / 152
 for i in range(100):
  l,h=Fr(i,1000),Fr(i+1,1000)
  W1,W0=W(h),W(l)
  L=3+W0*Fr(121,40)/(1-h)**2; B=W0*Fr(6,5)
  Q=38*W0+8*h*L
  G=5*W1-8*h*B
  assert G>0
  assert L*Q+max(0,B*Q-G*L)**2/(4*B*G) < 152*Fr(42,25)
 # .1<=u<=2/3. Here a<=.25.
 for i in range(100,667):
  l,h=Fr(i,1000),Fr(i+1,1000)
  P=3+W(l)*(Fr(3,10)+Fr(121,40)/(1-h)**2)
  assert P*(38*W(l)+8*h*P)<152*Fr(42,25)
 print('cut checked')
def verify_small():
 # On r>=3 positivity of factor implies s>=1-.1*(7.6+1.6r)/r^2>=.86.
 # X<=1.2 a+3.4, delta<= X/30. For r<=1 use X<=1.2a+10/3, delta<=1.
 def quadratic(L,A,B):
  # (1.2 a+L)(A-B a)
  assert A>0 and B>0
  assert A*L+max(0,Fr(6,5)*A-B*L)**2/(4*Fr(6,5)*B)<152*Fr(42,25)
 quadratic(Fr(10,3),46,5)
 assert (1/Fr(86,100)+2)*Fr(30,29)**2<Fr(34,10)
 quadratic(Fr(34,10), 38+8*Fr(34,300),5-8*Fr(6,150))
 for i in range(100,300):
  r=Fr(i,100);R=Fr(i+1,100)
  for j in range(125):
   a=Fr(j,10);A=Fr(j+1,10)
   s=1-A/(10*r**2)
   L=Fr(10,3)*R**3
   if s>0:L=min(L,(1/s+2)*(r/(r-Fr(1,10)))**2)
   X=Fr(6,5)*A+L
   assert X*(38+8*min(R,X/(10*r))-5*a)<152*Fr(42,25)
 print('small checked')
if __name__=='__main__':
 verify_cut()
 verify_small()
 verify_free()
 verify_thermal_source()
