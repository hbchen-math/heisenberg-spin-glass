// Rectangles and directed-rounding code from O075, Section 4, with a Schur bound added here.
// g++ -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all verify_magnetic.cpp -o verify_magnetic
#ifdef NDEBUG
#error Compile without NDEBUG so every arithmetic check remains active.
#endif
#include <limits>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include <cassert>
using namespace std;
using I=long long;
using B=__int128_t;
const I N=512, J=12, U=10000000, V=32768, M=20000;
I lo[20*M+1], hi[20*M+1];
vector<I> rr;
I up(I a,I b){return (a+b-1)/b;}
I root(I a){
 assert(a>=0);
 I b=sqrt((double)a);
 assert(b<3000000000LL);
 while(b*b>a)--b;
 while((b+1)*(b+1)<=a)++b;
 return b;
}
I rt(I a){return root(a*U)+1;}
I mult(I a,I b){return up(a*b,U);}
void init(){
 const I C=6*M*M*M;
 I f=C-6*M*M+3*M;
 I l=C,h=C;
 for(int i=0;i<=20*M;i++){
  lo[i]=B(l)*U/C;hi[i]=(B(h)*U+C-1)/C;
  l=B(l)*(f-1)/C;h=(B(h)*f+C-1)/C;
 }
 for(I r=V/8;r<256*V;r+=r/16)rr.push_back(r);
}
I top(I a,I b){
 I j=a*M/b;
 return j>20*M?1:hi[j];
}
I bot(I a,I b){
 I j=up(a*M,b);
 return j>20*M?0:lo[j];
}
I mag(I t,I b){
 if(t==b)return U;
 I z=top(8*(b-t),b);
 for(I r=V;r<=8*V;r+=V/64)
  z=max(z,up(top(r*(b-t),V*b)*(U-bot(2*r*t,V*b)),U+bot(2*r,V)));
 return min(U,up(10001*z,10000));
}
I sine(I a,I b,bool upper){
 const I C=1000000000000LL;
 I l=a*3141592653589LL/b,h=up(a*3141592653590LL,b);
 I low=l,high=h,L=l,H=h;
 for(I k=1;k<=10;k++){
  B d=B(C)*C*2*k*(2*k+1);
  l=B(l)*L*L/d;h=(B(h)*H*H+d-1)/d;
  if(k%2){low-=h;high-=l;}else{low+=l;high+=h;}
 }
 return upper?high:low-1;
}
I env(I d,I h){
 return up((U-h-root(B(U-2*h)*(U*U-d*d)/U))*U,d);
}
I alt(I i,I j,I k){
 const I T=N*N*J;
 I t=i*j;
 I p=U/2+min(15*U/32,U*(N-i)*(2*J-2*k-1)*(3*i+4*N)/(32*N*J*i));
 I K[2][192],C[2][192],m[2]={};
 int end=rr.size();
 assert(end+2<=192);
 for(int h=0;h<2;h++){
  I y=k+h;
  auto A=[&](I l){
   return min(2*i*(N-j)*J+(N-i)*N*l,
           2*(i-1)*(N-j)*J+(N-i+1)*N*l);
  };
  I a=A(y), b=A(2*J-y);
  for(int z=0;z<=end+1;z++){
   I r=rr[min(end-1,max(0,z-1))];
   I e=z>end?0:bot(2*r*i,V*N);
   I den=z>end?U:U+bot(2*r,V);
   I f=z>end?U:U-bot(2*r*t,V*N*N);
   I e1=z==0?U:top(a*r,T*V);
   I e2=z==0?U:top(b*r,T*V);
   I g=up(U*e1,p+(U-p)*e/U)+up(U*e2,U-p+p*e/U);
   K[h][z]=mult(g,up(f*f,4*den));
   C[h][z]=z==0?U:up(U*(top(r*y,V*J)+top(r*(2*J-y),V*J)),den);
   m[h]=max(m[h],K[h][z]);
  }
 }
 I R=1+3*(m[0]+m[1])/4, S=0;
 for(int h=0;h<2;h++){
  I w=0;
  for(int z=0;z<=end+1;z++)
   w=max(w,K[h][z]*N+(N-i)*mult(R,C[h][z]));
  S+=up(w,2*N-i);
 }
 I d=up(1006*S,2000);
 I x=up(d*U,R),out=rt(d);
 for(I h=N;h;h/=2){
  x=rt(x);
  if((N-i)&h)out=mult(out,x);
 }
 return out;
}
// Integer upper bounds on (z,x) cells, later replaced by symmetric (z,t) bounds.
I mat[N][N];
int main(){
 init();
 B S=0;
 #pragma omp parallel for reduction(+:S)
 for(I i=1;i<=N;i++){
  I den=sine(i,N+i,false),ms=mag(i,N);
  for(I j=1;j<=N;j++){
   I d=min(U,(I)((B(U)*sine(i*j,N*(N+i),true)+den-1)/den));
   I E=max(env(d,(j-1)*U/(2*N)),env(d,up(j*U,2*N)));
   I a=up(i*(N+1-j)*E,N*N),b=0;
   for(I k=0;k<J;k++) b+=alt(i,j,k);
   b=up((N+1-i)*b,N*J);
   I L=(i-1)*(j-1)*(3*N+1-j)*U/(2*N*N*N);
   I c=mult(U-L,mult(ms,mag(i*j,N*N)));
   mat[i-1][j-1]=a+b+c;
   S+=B(2*i-1)*(a+b+c)*(a+b+c);
  }
 }
 cout<<(I)(S/1000000000)<<" "<<(I)(S%1000000000)<<" "<<sqrt((double)S/(N*N*N)/U/U)<<"\n";

 assert(S==B(627906269796LL)*1000000000+291287123LL);
 // A row is copied before replacing it. Earlier rows occupied only earlier columns.
 I init[N],next[N];for(int i=0;i<N;i++)init[i]=U;
 for(int i=1;i<=N;i++){
  I A[N];for(int j=0;j<N;j++)A[j]=mat[i-1][j];
  for(int j=1;j<=i;j++){
   int a=(j-1)*N/i, b=(i<=1)?N:min(I(N),up(j*N,i-1));
   assert(0<=a&&a<b&&b<=N);
   I k=0;
   for(int l=a;l<b;l++)k=max(k,A[l]);
   mat[i-1][j-1]=mat[j-1][i-1]=k;
  }
 }
 for(int q=1;q<=7;q++){
  I m=0;
  for(int i=0;i<N;i++){
   B S=0;for(int j=0;j<N;j++) S+=B(mat[i][j])*init[j];
   assert(init[i]>0 && init[i]<1000000000LL);
   I D=I(N)*init[i];
   assert(0<=S && S<B(1000000000LL)*D);
   m=max(m,I((S+D-1)/D));
   assert(S*5/(N*U)<std::numeric_limits<I>::max()-1);
   next[i]=1+I(S*5/(N*U));
  }
  for(int i=0;i<N;i++)init[i]=next[i];
  cout<<"Weight exponent "<<q-1<<", scaled Schur bound "<<m<<endl;
  if(q==7) assert(m==2151562 && m<2152000);
 }
}
