// A086, Section 6. Verify the quadratic loop bound on the 2,145-point loop grid.
// Exact dyadic enclosure with C++20 signed shifts and GCC/Clang 128-bit products.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <fstream>
#include <limits>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions are required.
#endif
using std::min;
using std::max;
using Z=int64_t;
using Big=__int128;
constexpr int bits=34;
constexpr Z B=Z(1)<<bits;
Z checked(Big a){
    assert(a>=-Big(1LL<<61) && a<=Big(1LL<<61));
    return Z(a);
}
Z mullo(Z a,Z b){ return checked((Big(a)*b)>>bits); }
Z mulhi(Z a,Z b){ return -mullo(-a,b); }
Z divlo(Z a,Z b){ assert(b>0); return checked((Big(a)*B-(a<0? b-1:0))/b); }
Z divhi(Z a,Z b){ return -divlo(-a,b); }
Z sqlo(Z a){
    assert(a>=0);
    Big r=Big(a)*B;
    Z u=Z(std::sqrt((long double)r));
    while (Big(u)*u>r) --u;
    while (Big(u+1)*(u+1)<=r) ++u;
    assert(Big(u)*u<=r && Big(u+1)*(u+1)>r);
    return u;
}
struct I{
    Z l,h;
    I(int i=0):l(Z(i)*B),h(l){}
    I(Z a,Z b):l(a),h(b){ assert(a>=-(1LL<<61) && b<=(1LL<<61)); }
    bool empty()const{return l>h;}
    Z width()const{return max(Z(0),h-l);}
    I lo()const{return {l,l};}
    I hi()const{return {h,h};}
    double left()const{return double(l)/B;}
    double right()const{return double(h)/B;}
};
I pt(Z a){return {a,a};}
I frac(Z a,Z b){return {divlo(a,b),divhi(a,b)};}
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a,I b){return {a.l-b.h,a.h-b.l};}
I operator-(I a){return {-a.h,-a.l};}
I operator*(I a,I b){
    if(a.l>=0 && b.l>=0)return {mullo(a.l,b.l),mulhi(a.h,b.h)};
    if(a.l>=0 && b.h<=0)return {mullo(a.h,b.l),mulhi(a.l,b.h)};
    if(b.l>=0 && a.h<=0)return {mullo(a.l,b.h),mulhi(a.h,b.l)};
    Big t=Big(a.l)*b.l,u=Big(a.l)*b.h,v=Big(a.h)*b.l,w=Big(a.h)*b.h;
    return {checked(min(min(t,u),min(v,w))>>bits),-checked((-max(max(t,u),max(v,w)))>>bits)};
}
I operator*(int a,I b){return a<0?I(checked(Big(a)*b.h),checked(Big(a)*b.l)):I(checked(Big(a)*b.l),checked(Big(a)*b.h));}
I operator*(I a,int b){return b*a;}
I operator/(I a,I b){
    assert(b.l>0);
    return {divlo(a.l,a.l>=0?b.h:b.l),divhi(a.h,a.h>=0?b.l:b.h)};
}
I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
I range(I a,I b){return {a.l,b.h};}
I cut(I a,I b){return {max(a.l,b.l),min(a.h,b.h)};}
I pos(I a){return mx(a,0);}
I ab(I a){return pos(mx(a,-a));}
I sq(I a){a=ab(a);return {mullo(a.l,a.l),mulhi(a.h,a.h)};}
I cube(I a){return a*sq(a);}
I rt(I a){a=pos(a);return {sqlo(a.l),sqlo(a.h)+1};}
I rup(I a){return pt(sqlo(max(Z(0),a.h))+1);}
I lowerdiv(I a,I b){return b.h>0?pt(divlo(max(Z(0),a.l),b.h)):I(0);}
I pin(I x,I a,I b){return mn(mx(x,a),b);}
const I half=frac(1,2),third=frac(1,3),two3=frac(2,3),three2=frac(3,2);
const I one=1,zero=0,unit=range(0,1),four10=frac(4,10);
const I D=frac(271,1000),K=frac(1464,1000),rowC=frac(139,1000);
const I piC=frac(20265,100000),fourC=frac(597,1000),is2=rt(half);
const I gammaGoal=frac(1594,10000);
struct LossPar{I l,u;};
std::vector<LossPar> losses;
std::vector<std::pair<I,I>> dual;
void setup(){
    for(int n:{8,16,4,32,2,64,1,128,256,512}){
        I l=frac(n,8),z=one/(2*l+1),t=z,sum;
        for(int i=0;i<80;i++) {sum=sum+t/(2*i+1); t=t*sq(z);}
        I logbound=2*(sum+t/(161*(one-sq(z))));
        I u=2*((1+l)*logbound-1);
        losses.push_back({l,u.hi()});
    }
    for(int n:{8,6,4,12,10,7,9,5,16,24,32,48,64}){
        I g=frac(n,4),sum;
        for(int i=1;i<=48;i++)sum=sum+2*one/((i*i)*(one+g*(i*i)));
        dual.push_back({g,(sum+2*one/(331776*g)).hi()});
    }
}
struct Shape{
    I a,p,q,P,Q,L2,M2,L,c,goal;
    Shape(int ai,int pi,int ci){
        int qi=64-ai-pi;assert(qi>=0 && ai>=0 && pi>=0 && std::abs(ci)<65536);
        a=frac(ai,64);p=frac(pi,64);q=frac(qi,64);c=frac(ci,65536);
        P=p*is2;Q=q*is2;L2=sq(p)+sq(q);M2=mx(sq(p),sq(q));L=rt(L2);
        goal=(gammaGoal*(sq(a)+L2)).lo();
    }
};
struct Geometry{
    I x,b,y,s,m,var,W,w,T,h,t,st,mt,vt,alpha,x2,dust;
    bool small=false;
    bool start(I r,I u,bool sm){
        small=sm;
        I xp;
        if(sm){
            x=four10;xp=half;b=1-x;s=r;
            I v0=r*(four10-r);
            var=pos(u*v0);
            m=sq(s)+var;
            m=cut(m,range(0,four10*s));
            if(m.empty())return false;
            var=cut(var,pos(m-sq(s)));
        }else{
            x=r;b=1-x;xp=mx(x,half);y=u;
            if((b*y).l>x.h)return false;
            if(b.l>0)y=cut(y,range(0,x/b));
            I r2=y.l>=half.h?(one+rt(2*y-1))*half:y;
            I rooty=rt(y);
            x2=cut(b*range(r2,rooty),range(0,x));
            if(x2.empty())return false;
            dust=pos(b-x2);
            I z=mn(x,b);
            I H=cube(z)*(two3-z);
            I Ttail=cube(b)*y*(two3-b*y);
            h=rup(H);t=rup(Ttail);
            st=sq(b)*y;
            I s0=sq(x)+st;
            I sl=sq(x.lo())+sq(b.hi())*y.lo();
            if(x.l<(b*y.lo()).h)sl=y.lo()/(1+y.lo());
            I sh=mx(sq(x.lo())+sq(b.hi())*y.hi(),sq(x.hi())+sq(b.lo())*y.hi());
            s=cut(s0,range(sl,mn(x,sh)));
            if(s.empty())return false;
            I min3=mx(sq(y),(3*y-1)*half);
            mt=cut(cube(b)*range(min3,y*rooty),range(0,st*x2));
            if(mt.empty())return false;
            I m0=cube(x)+mt;
            I mh=mx(cube(x.lo())+cube(b.hi())*y*rooty,cube(x.hi())+cube(b.lo())*y*rooty);
            I ml=zero;
            if((sq(b.hi())*min3.lo()).h<=sq(x.lo()).l)
                ml=cube(x.lo())+cube(b.hi())*min3.lo();
            m=cut(m0,range(mx(ml,sq(s)),mn(x*s,mh)));
            if(m.empty())return false;
            alpha=pos(x-b*y);
            vt=mn(cube(b)*mn(frac(27,256),pos(y*rooty-sq(y))),pos(mt-cube(b)*sq(y)));
            var=cut(pos(m-sq(s)),range(0,x*b*sq(alpha)+vt));
            var=cut(var,range(x*b*sq(alpha),1));
            if(var.empty())return false;
        }
        I star=pin(third,s.lo(),s.hi());
        I W1=star*(two3-star)-two3*var/xp+third*cube(2*xp-1);
        W=W1.hi();
        if(!sm){
            W=mn(W,sq(h+t)).hi();
            if(x.l>=half.h){
                I W2=sq(h)+cube(b)*((frac(8,3)-2*b)*y-(b+two3)*sq(y));
                W=mn(W,W2).hi();
            }
        }
        if(W.h<0)return false;
        w=rup(W);
        T=(two3*s-m+third*cube(2*xp-1)/xp).hi();
        return T.h>=0;
    }
};
I loss1(I j,I x,I M2){
    I r=mn(x,1-x);
    if(r.l<=0)return zero;
    I h=zero,rr=sq(r);
    for(auto [l,u]:losses){
        I z=rr*((1+l)*u/(1+r*u)-1);
        I f=lowerdiv(sq(j),z)-l*r*M2;
        h=mx(h,f);
    }
    return (sq(x)*h).lo();
}
I lossall(I U,const Geometry &g,I M2){
    I h=zero;
    if(!g.small && g.x.l<half.h && g.x.h>half.l)return zero;
    for(auto [l,u]:losses){
        auto f=[&](I x){return (1+l)*u/(1+x*u)-1;};
        I z,mr;
        if(g.small || g.x.h<=half.l){ z=g.s*f(g.s);mr=g.m; }
        else{ z=sq(g.b)*f(g.b)+g.st*f(g.b*g.y);mr=g.mt+sq(g.x)*g.b; }
        h=mx(h,lowerdiv(sq(U),z)-l*mr*M2);
    }
    return h.lo();
}
I quad(I c,I u,I r,I l,I h){
    I z=pin(u/(2*r),l,h);
    return c+u*z-r*sq(z);
}
I support_op(I x){
    I w=mn(half,half*(x+frac(31831,100000)));
    return rup(mn(w,2*sq(mx(w,frac(1,4)))+2*sq(pos(half-mx(w,frac(1,4))))));
}
I firstdual(I mu,I P,I Q){
    I a=quad(sq(Q),4*mu+2*Q,2,-Q,half*(P-Q));
    I b=quad(sq(P),4*mu-2*P,2,half*(P-Q),P);
    return mx(a,b);
}
I blockdual(I mu,I x,const Shape&z){
    I best=100;
    for(int n:{20,40,62,75}){
        I eps=frac(n,100),t=three2-2*eps;
        I v=frac(165,1000)*sq(mu)/eps+(frac(1,4)+eps)*x*z.L2+t*z.P*z.Q;
        v=v+quad(0,4*mu+t*(z.P-z.Q),4,-z.Q,z.P);
        best=mn(best,v);
    }
    return best.hi();
}
struct Box{I r,u,j,k;int deep=0;};
struct Bound{
    const Shape& z;
    bool small;
    long long count=0,leaves=0;
    int depth=0;
    Box fail{};
    I failT{},failJ{},failRatio{};
    Bound(const Shape&z_,bool sm):z(z_),small(sm){}
    bool minor(const Geometry&g,I J,I V)const{
        I a=z.a,q=z.q,s=g.s,m=g.m,v=g.var;
        I base=sq(a*s)+(1-D)*V+D*z.L2*m;
        I X0=2*a*z.P*v;
        I M=z.M2*g.T;
        auto raw=[&](I t){
            return std::array<I,4>{base+three2*sq(a*s-z.c+t),sq(a*m+s*t),M-sq(t),2*a*s*(t+q*g.w)};
        };
        auto A=raw(J.lo()),B=raw(J.hi());
        for(int e:{25,40,70,160,640}){
            I eta=frac(e,10);
            I R=s+eta*v;
            if((K*(s+one/eta)).h>three2.l)continue;
            auto val=[&](auto f){return (f[0]-K*lowerdiv(f[1],R)+K*f[2]/eta).hi();};
            I a0=val(A),b0=val(B);
            if((mx(a0,b0)+X0).h<=z.goal.l)return true;
            if(mx(a0+A[3],b0+B[3]).h<=z.goal.l)return true;
            if((mx(2*a0+A[3],2*b0+B[3])+X0).h<=2*z.goal.l)return true;
        }
        return false;
    }
    bool assess(const Geometry&g,const Box&o,I&js,I&ks,I&J){
        I s=g.s,m=g.m,w=g.w,x=g.x,b=g.b,y=g.y;
        I a=z.a,p=z.p,q=z.q,P=z.P,Q=z.Q;
        I M2=z.M2,L2=z.L2,c=z.c;
        J=range(-q*w,p*w);
        if(small)J=cut(J,o.j);
        else{
            js=cut(o.j,range(-q*g.h,p*g.h));
            ks=cut(o.k,range(-q*g.t,p*g.t));
            if(js.empty() || ks.empty())return true;
            I rho=rup(L2*cube(b)*(1-y)*pos(mn(1,2*(1-y))-b*(1-y)));
            J=cut(J,js+ks);
            if(J.empty())return true;
            js=cut(js,half*(J+range(-rho,rho)));
            ks=cut(ks,half*(J+range(-rho,rho)));
            if(js.empty() || ks.empty())return true;
            js=cut(js,J-ks);
            if(js.empty())return true;
            ks=cut(ks,J-js);
            if(ks.empty())return true;
            J=cut(J,js+ks);
        }
        if(J.empty())return true;
        I V=mn(mn(M2*g.W,L2*m),frac(231,1000)*L2*s);
        V=mn(V,x*w*rup(half*(sq(sq(p))+sq(sq(q)))));
        V=mn(V,sq(J)+p*q*mn(g.W,half*pos(1-3*s+2*m))).hi();
        I X=mn(P*g.var,s*(J+q*w));
        if(!small && g.dust.h<frac(1,5).h){
            I d=g.dust,r=rup(two3*cube(d));
            I j2=ks+range(-p*r,q*r);
            I t=range(-q*r,p*r);
            I V2=sq(js)+sq(j2)+half*sq(2*t-J)+L2*sq(d)+M2*sq(r);
            V=mn(V,V2).hi();
            I diff=pos(x-g.x2);
            I X2=diff*(x*js-g.x2*j2)+x*g.x2*t
                 +2*z.L*sq(d)*(diff*rup(x*b)+g.x2*rup(d*(1-d)))+P*cube(d);
            X=mn(X,X2);
        }
        I A=sq(a*s)+three2*sq(a*s-c+J);
        I B0=A+(1-D)*V+D*L2*m;
        if((B0+2*a*X).h<=z.goal.l)return true;
        if(minor(g,J,V))return true;
        I R,mu,F,duT,tailQ,tailF,tailX,v,H;
        if(!small){
            R=pos((P-Q)*js+P*Q*b*x-lowerdiv(sq(js),x*b)).hi();
            I U=rup(b)*g.vt;
            I Xsplit=sq(g.alpha)*js+2*g.alpha*rup(R*g.vt)+P*g.vt;
            I Xold=sq(g.alpha)*js+z.L*(2*g.alpha*rup(g.h*U)+U);
            X=mn(X,mn(Xsplit,Xold));
            F=a*sq(x)+js;mu=a*x+js/x;
            v=pos(x*L2-lowerdiv(sq(js),sq(x))).hi();
            H=mn(half*v,mn(R/x,sq(b)*L2/x)).hi();
            I Ttail=two3*g.st-g.mt;
            duT=rup(g.vt*pos(M2*Ttail-lowerdiv(sq(ks),b)));
            I Ut=b*y*ks+range(-duT,duT);
            tailQ=lowerdiv(sq(Ut),g.st);
            tailF=lowerdiv(sq(a*g.mt+Ut),g.st);
            tailX=lowerdiv(sq(pos(b*y*ab(js)-rup(g.vt*R))),x*b);
        }
        I du=rup(g.var*pos(M2*g.T-sq(J)));
        I U=s*J+range(-du,du);
        I Fmin=lowerdiv(sq(a*m+U),s);
        I Qmin=lowerdiv(sq(U),s);
        if(!small){
            Fmin=mx(Fmin,sq(F)+tailF).lo();
            Qmin=mx(Qmin,sq(js)+tailQ).lo();
        }
        I base=A+2*a*X;
        if((base+(1-D)*V+D*L2*m-K*Fmin).h<=z.goal.l)return true;
        if(small || x.h<=frac(74,100).h){
            I loss=lossall(U,g,M2);
            if((base+V+D*(L2*m-Qmin-loss)-K*Fmin).h<=z.goal.l)return true;
        }
        if(small){
            failT=a*s+J;failJ=J;failRatio=base+(1-D)*V+D*L2*m-K*Fmin;
            return false;
        }
        I d=g.dust,x2=g.x2;
        I dr=rup(two3*cube(d));
        I j2=ks+range(-p*dr,q*dr);
        I F2=a*sq(x2)+j2;
        tailQ=mx(tailQ,sq(j2)).lo();
        tailF=mx(tailF,sq(F2)).lo();
        Fmin=mx(Fmin,sq(F)+tailF).lo();
        I r1=sq(x)*v;
        I r2=pos(L2*g.mt-tailQ);
        I smallC=D*(r2-tailX)-K*tailF;
        I bigC=D*r1-K*sq(F);
        I part=base+V;
        if((part+bigC+smallC).h<=z.goal.l)return true;
        I hz=mn(H,frac(1,4)*v);
        I row=mn(rowC*v,frac(46,100)*rup(hz*(v-2*hz)));
        I shiftF=-frac(5,3)*sq(F);
        I Sx=support_op(x);
        I Y=firstdual(mu,p*Sx,q*Sx)+half*v+frac(235,1000)*sq(mu);
        bigC=mn(bigC,shiftF+sq(x)*(piC*Y+row));
        if((part+bigC+smallC).h<=z.goal.l)return true;
        if(x.h>=frac(62,100).l){
            I Y0=blockdual(mu,x,z);
            bigC=mn(bigC,shiftF+sq(x)*(piC*Y0+row));
            if((part+bigC+smallC).h<=z.goal.l)return true;
            if(mu.l>=0){
                I pen=fourC*q*rup(x)*pos(p*Sx-mu);
                for(auto [lambda,A0]:dual){
                    I Y1=lambda*x*sq(p)+A0*sq(mu);
                    bigC=mn(bigC,shiftF+sq(x)*(piC*Y1+row+pen));
                    if((part+bigC+smallC).h<=z.goal.l)return true;
                }
            }
        }
        I ell1=loss1(js,x,M2),ell2=loss1(j2,x2,M2);
        r1=pos(r1-ell1);r2=pos(r2-ell2);
        bigC=mn(bigC,D*r1-K*sq(F));
        smallC=mn(smallC,D*r2-K*tailF);
        I tmp=fourC*(mn(p*rup(cube(x)),rup(r1))*pos(F)+mn(q*rup(cube(x)),rup(r1))*pos(p*Sx*x-F));
        I tmp2=fourC*(mn(p*rup(cube(x2)),rup(r2))*pos(F2)+mn(q*rup(cube(x2)),rup(r2))*pos(p*support_op(x2)*x2-F2));
        bigC=mn(bigC,shiftF+rowC*r1+tmp);
        smallC=mn(smallC,-frac(5,3)*sq(F2)+rowC*r2+tmp2+D*L2*cube(d));
        failT=a*s+J;failJ=J;failRatio=part+bigC+smallC;
        return failRatio.h<=z.goal.l;
    }
    bool run(Box o){
        ++count;
        depth=max(depth,o.deep);
        Geometry g;
        I js,ks,J;
        if(!g.start(o.r,o.u,small) || assess(g,o,js,ks,J)){
            ++leaves;
            return true;
        }
        if(o.deep>=92 || count>2000000){ fail=o;return false; }
        ++o.deep;
        o.j=small?J:js;o.k=ks;
        std::array<Z,4> score={2*o.r.width(),o.u.width()/(small?12:4),o.j.width(),o.k.width()};
        if(!small)score[1]=mulhi(score[1],min(2*B,3*g.b.h));
        int j=int(std::max_element(score.begin(),score.end())-score.begin());
        auto at=[](Box&b,int i)->I&{switch(i){case 0:return b.r;case 1:return b.u;case 2:return b.j;default:return b.k;}};
        Box other=o;
        auto& t=at(o,j);auto& u=at(other,j);
        Z middle=(t.l+t.h)/2;
        if(middle==t.l || middle==t.h){fail=o;return false;}
        t.h=middle;u.l=middle;
        return run(o)&&run(other);
    }
};
int main(){
    setup();
    std::ifstream centers("loop_ten_centers.txt");
    long long total[2]={};int maxdepth[2]={};int failed=0,cases=0;
    I full=range(-1,1);
    for(int i=0;i<=64;i++)for(int p=0;p<=64-i;p++){
        int ct=0;
        if(!(centers>>ct))return 2;
        Shape z(i,p,ct);
        ++cases;
        for(int t:{0,1}){
            Bound b(z,t==0);
            bool ok=t==0?b.run({range(0,frac(36,100)),unit,full,full}):
                b.run({range(four10,half),unit,full,full})&&b.run({range(half,one),unit,full,full});
            total[t]+=b.count;maxdepth[t]=max(maxdepth[t],b.depth);
            if(!ok){
                ++failed;
                auto f=b.fail;
                printf("FAIL %d %d %d ct=%d size=%d boxes=%lld depth=%d r=%.8f u=%.8f j=%.6f k=%.6f J=%.6f ctarget=%.7f err=%.8f\n",i,p,64-i-p,ct,t,b.count,b.depth,
                    f.r.left(),f.u.left(),f.j.left(),f.k.left(),b.failJ.left(),b.failT.left(),b.failRatio.right()-z.goal.left());fflush(stdout);
            }
        }
    }
    printf("Cases %d, failed %d, small %lld depth %d, large %lld depth %d\n",cases,failed,total[0],maxdepth[0],total[1],maxdepth[1]);
    assert(cases==2145 && failed==0);
    assert(total[0]==75719 && maxdepth[0]==16);
    assert(total[1]==6919930 && maxdepth[1]==40);
    return 0;
}
