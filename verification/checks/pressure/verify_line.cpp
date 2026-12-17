// Integer certificate for P103.
// Adapted from verify_radial.cpp for the one-dimensional gamma weights.
// Build with g++ -std=c++17 -O2 verify_line.cpp -lgmpxx -lgmp -o verify_line
// Requires unsigned long of at least 64 bits and unsigned __int128.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <climits>
#include <iostream>
#include <stdexcept>
#include <vector>
using Z = mpz_class;
using U = unsigned long;
using Wide = unsigned __int128;
static_assert(ULONG_MAX >= 18446744073709551615UL);
constexpr int n = 24, terms = 1650;
constexpr U scale = U(1)<<52;
constexpr U scale_I = U(1)<<52;
void require(bool good) {
    if(!good) throw std::runtime_error("certificate failed");
}
Z choose(U a, U b) {
    Z c;
    mpz_bin_uiui(c.get_mpz_t(), a, b);
    return c;
}
Z power(U a, U b) {
    Z c;
    mpz_ui_pow_ui(c.get_mpz_t(), a, b);
    return c;
}

struct Row {
    Z weight, mean, fourth;
    std::array<U,terms> lo,hi;
};
Row make_row(int left, int right, int j) {
    std::array<Z,n+1> e{}, c{};
    e[0]=1;
    for(int i=0;i<n;i++) {
        U endpoint = i<j ? right : left;
        for(int l=i+1;l>0;l--) e[l]+=endpoint*e[l-1];
    }
    // c[l] proportional to e[l]/(binom(n,l) * (1/2)_l) in exponential coordinates.
    // The row probabilities must then use c[l] * (1/2)_l / l! .
    Z common=1;
    std::array<Z,n+1> den{};
    for(int l=0;l<=n;l++) {
        den[l]=choose(n,l);
        for(int i=0;i<l;i++) den[l]*=2*i+1;
        mpz_lcm(common.get_mpz_t(),common.get_mpz_t(),den[l].get_mpz_t());
    }
    Row r;
    for(int l=0;l<=n;l++) {
        c[l]=(common/den[l])*(e[l]<<l);
        Z p = c[l]*choose(2*l,l)*power(4,n-l);
        r.weight+=105*p;
        r.mean+=210*l*p;
        r.fourth+=384*choose(l,4)*p;
        if(l) require(c[l]<=48*c[l-1]);
    }
    require(r.weight>0);
    for(int l=0;l<=n;l++) c[l]*=105*power(4,n);
    // t[l] = binom(k,l) * 15^(k-l).
    std::array<Z,n+1> t{};
    t[0]=1;
    Z denominator=r.weight;
    for(int k=0;k<terms;k++) {
        Z a=0,b=0;
        for(int l=0;l<=n;l++) {
            a+=t[l]*c[l];
            if(l<n) b+=t[l]*c[l+1];
        }
        Z low=(a*scale)/denominator;
        Z high=(b*scale+denominator-1)/denominator;
        require(low>=0 && high>=0 && low<=10*scale && high<=10*scale);
        r.lo[k]=low.get_ui();
        r.hi[k]=high.get_ui();
        for(int l=n;l>0;l--) t[l]=15*t[l]+t[l-1];
        t[0]*=15;
        denominator*=16;
    }
    return r;
}

std::array<U,terms> W;
void weights() {
    // W[k] = (2k+1) * binom(2k,k)/(4^k * 64) .
    for(int k=0;k<terms;k++) {
        Z num = (2*k+1) * choose(2*k,k) * scale;
        Z den = 64 * power(4,k);
        Z bound = (num+den-1)/den;
        require(bound > 0 && bound <= 2*scale);
        W[k] = bound.get_ui();
    }
}

// Upper bound on scale_I times the integral at weight m/d on the right.
// The two row bounds are respectively rounded down and up once more.
// Intermediates are < 2^128 by the bounds in the proof.
U integral(const Row &l, const Row &r, U m, U d) {
    require(d>0 && m<=d && d<=(U(1)<<32));
    Wide total=0;
    for(int k=0;k<terms;k++) {
        U a=(Wide(d-m)*l.lo[k]+Wide(m)*r.lo[k])/d;
        U b=(Wide(d-m)*l.hi[k]+Wide(m)*r.hi[k]+d-1)/d;
        Wide q=Wide(48)*b;
        if(a) q=std::min(q,(Wide(b)*b+a-1)/a);
        total+=Wide(W[k])*q;
    }
    // Tail < 10^-12 < 4504 / 2^52.
    Wide result=(total+scale-1)/scale+4504;
    require(result<=(Wide(1)<<63));
    return U(result);
}

struct Point {
    Z d,u,h,i;
};
Point point(const Row &l, const Row &r,U m,U d) {
    Z dl=(d-m)*r.weight, dr=m*l.weight;
    Z z=d*l.weight*r.weight;
    return {scale_I*z,scale_I*(dl*l.mean+dr*r.mean),
            scale_I*(dl*l.fourth+dr*r.fourth),z*integral(l,r,m,d)};
}

using Poly=std::vector<Z>;
Poly operator+(const Poly &p,const Poly &q) {
    require(p.size()==q.size());
    Poly r=p;
    for(size_t j=0;j<p.size();j++) r[j]+=q[j];
    return r;
}
Poly operator*(long a,const Poly &p) {
    Poly r=p;
    for(auto &x:r) x*=a;
    return r;
}
Poly operator*(const Poly &p,const Poly &q) {
    Poly r(p.size()+q.size()-1);
    for(size_t j=0;j<p.size();j++)
        for(size_t k=0;k<q.size();k++) r[j+k]+=p[j]*q[k];
    return r;
}
bool positive(const Point &l,const Point &r) {
    Poly d{l.d,r.d},u{l.u,r.u},h{l.h,r.h},i{l.i,r.i};
    Poly z=(u+d)*(u+d), t=u*u;
    Poly gap=24*t*u*z+(3*d+2*u)*(h*d*d*d+(-1)*t*t+(-8)*u*z*i);
    for(const auto &x:gap) if(x<=0) return false;
    return true;
}

U depth_max=0,pairs=0,leaves=0,skips=0;
void check_interval(const Row &l,const Row &r,const Point &a,const Point &b,
                    U m,U depth) {
    require(a.u*b.d<=b.u*a.d);
    if(b.u*8<b.d || a.u>3*a.d) {skips++; return;}
    if(positive(a,b)) {
        depth_max=std::max(depth_max,depth);
        leaves++;
        return;
    }
    if(depth>=32) {
        std::cerr<<"Unresolved near mixture "<<m<<"/"<<(U(1)<<depth)<<"\n";
        require(false);
    }
    Point mid=point(l,r,2*m+1,U(1)<<(depth+1));
    check_interval(l,r,a,mid,2*m,depth+1);
    check_interval(l,r,mid,b,2*m+1,depth+1);
}

int main() {
    // The displayed tail bound at the largest basis index.
    require(power(10,12)*49*power(2,26)*power(30,terms-n)<power(31,terms-n));
    weights();
    int grid[]={0,1,3,7,14,24};
    std::vector<Row> rows;
    for(int i=0;i<5;i++)
        for(int j=0;j<n+(i==4);j++) rows.push_back(make_row(grid[i],grid[i+1],j));
    std::sort(rows.begin(),rows.end(),[](const Row &l,const Row &r) {
        return l.mean*r.weight<r.mean*l.weight;
    });
    std::vector<Point> pts;
    U pure=0;
    for(const Row &r:rows) {
        Point a=point(r,r,0,1);
        pts.push_back(a);
        if(a.u>0 && a.u<=3*a.d) {
            a.h=0; // stronger bound for mixtures with a tail component
            require(positive(a,a));
            pure++;
        }
    }
    for(size_t i=0;i<rows.size();i++) for(size_t j=i+1;j<rows.size();j++) {
        if(pts[i].u>3*pts[i].d || pts[j].u*8<pts[j].d) continue;
        pairs++;
        check_interval(rows[i],rows[j],pts[i],pts[j],0,0);
    }
    std::cout<<"verified "<<rows.size()<<" rows, "<<pure<<" positive small rows, "
             <<pairs<<" pairs, "<<leaves<<" positive intervals, "
             <<skips<<" discarded intervals, max depth "<<depth_max<<"\n";
}

