// Independent interval verification for P084.
// Compile with g++ -O3 -std=c++17 -ftrapv verify_full.cpp -o verify_full
// All enclosures use signed fixed-point integers with outward rounding.
// There are no floating-point operations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
using std::min;
using std::max;
using I = __int128_t;
using U = std::uint64_t;
constexpr I N = I(1) << 32;

I floor_div(I x, I d) {
    if (d <= 0) throw std::logic_error("nonpositive divisor");
    return x >= 0 ? x/d : -((-x+d-1)/d);
}
I ceil_div(I x, I d) { return -floor_div(-x,d); }

struct Interval {
    I lo, hi;
    Interval(int x) : lo(I(x)*N), hi(I(x)*N) {}
    Interval(I a, I b) : lo(a), hi(b) {
        if (a > b || a < -(I(1)<<59) || b > (I(1)<<59))
            throw std::overflow_error("interval out of range");
    }
    static Interval point(I x) { return {x,x}; }
    Interval upper() const { return point(hi); }
};
using R = Interval;
R operator+(R a,R b) { return {a.lo+b.lo,a.hi+b.hi}; }
R operator-(R a,R b) { return {a.lo-b.hi,a.hi-b.lo}; }
R operator*(R a,R b) {
    I l = min({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi});
    I h = max({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi});
    return {floor_div(l,N),ceil_div(h,N)};
}
R operator/(R a,R b) {
    if (b.lo <= 0) throw std::logic_error("interval division by nonpositive value");
    return {floor_div(a.lo*N, a.lo < 0 ? b.lo : b.hi),
            ceil_div(a.hi*N, a.hi < 0 ? b.hi : b.lo)};
}
R sq(R a) { return a*a; }
R positive(R a) { return {max(I(0),a.lo),max(I(0),a.hi)}; }
R log_upper(R x) {
    R z=x.upper(), y=z/(2+z);
    return (2*y*(1+sq(y)/3+sq(sq(y))/(5*(1-sq(y))))).upper();
}

bool verified(R x,R c,R q) {
    R eta=R(2)/25, th=R(3)/2;
    R m=sq(x)+2*sq(positive(x-R(3)/16));
    R u=1-2*c/3-eta*(1-x)+2*eta*c*m+q;
    if (u.hi<0) return true;
    u=positive(u);
    R target1=c*(1-eta*sq(1-x))+th*u;
    R target2=th*(1-eta*(1-x)+q)+eta*c*(3*m-sq(1-x));
    R t=R::point(max(target1.lo,target2.lo));
    if (t.lo>7*N/2) return true;
    R xi=R::point(min(x.hi,q.hi));
    R s=(c+2*u).upper();
    I f=min(N,(12*s/(7*(s+3))).hi);
    if (u.lo>0) {
        R z=u.upper();
        f=min(f,(3*z/(3+2*z)+2*(c*(1-x)+sq(c)*x/2)/(9*u)).hi);
    }
    R p=R::point(u.lo);
    I g=(p/(1+p)).lo;
    if (g>f) return true;
    R re(g,f);
    if ((1+xi+th*re).hi<t.lo) return true;
    R z=(c*x).upper();
    R h=log_upper(z)+u+log_upper(u);
    if ((h+z/(1+z)+(th-1-u)*re).hi<t.lo) return true;
    for (int i : {8,6,4,2,7,5,3,1}) {
        R a=R(i)/8;
        R D=(1+c*a)*t-z-h-(th*(1+c*a)-1-u)*re;
        if (D.lo<=0) continue;
        R d=R::point(D.lo), v=c.upper();
        R tr=(a*(1+xi)-x).upper();
        if ((sq(d)-v*d*tr-sq(v)*a*(1-a)*xi).lo>0) return true;
    }
    return false;
}

using Box=std::array<R,3>;
U tested=0, terminal=0;
I minimum=4*N;

void check(Box box) {
    ++tested;
    if (verified(box[0],box[1],box[2])) {
        ++terminal;
        for (R a : box) minimum=min(minimum,a.hi-a.lo);
        return;
    }
    int i=0;
    for (int j=1;j<3;++j)
        if (box[j].hi-box[j].lo>box[i].hi-box[i].lo) i=j;
    R x=box[i];
    I m=(x.hi+x.lo)/2;
    if (m<=x.lo) throw std::runtime_error("unresolved box");
    box[i]=R(x.lo,m);
    check(box);
    box[i]=R(m,x.hi);
    check(box);
}

int main() {
    check({R(0,N),R(0,4*N),R(0,2*N)});
    std::cout<<"PASS. "<<tested<<" boxes tested, "<<terminal<<" terminal boxes.\n"
             <<"Minimum side length "<<U(minimum)<<"/"<<U(N)<<".\n";
}
