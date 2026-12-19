#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <bit>
#include <cstdint>
#include <limits>

// MPFR public scalar ABI, with no development headers on this host.
extern "C" {
struct Mp { long prec; int sign; long exponent; unsigned long* limbs; };
void mpfr_init2(Mp*, long);
void mpfr_clear(Mp*);
int mpfr_set_d(Mp*, double, int);
double mpfr_get_d(const Mp*, int);
int mpfr_exp(Mp*, const Mp*, int);
int mpfr_log(Mp*, const Mp*, int);
int mpfr_sqrt(Mp*, const Mp*, int);
int mpfr_sin(Mp*, const Mp*, int);
int mpfr_cos(Mp*, const Mp*, int);
int mpfr_const_pi(Mp*, int);
int mpfr_const_euler(Mp*, int);
int mpfr_atan(Mp*, const Mp*, int);
}
double dn(double x) {
    if (x == 0) return -std::numeric_limits<double>::denorm_min();
    if (x == -INFINITY) return x;
    auto bits=std::bit_cast<std::uint64_t>(x);
    return std::bit_cast<double>(x>0 ? bits-1 : bits+1);
}
double up(double x) {
    if (x == 0) return std::numeric_limits<double>::denorm_min();
    if (x == INFINITY) return x;
    auto bits=std::bit_cast<std::uint64_t>(x);
    return std::bit_cast<double>(x>0 ? bits+1 : bits-1);
}
struct I {
    double l,h;
    I(double x=0) : l(x),h(x) {}
    I(double a,double b) : l(a),h(b) { assert(a<=b); }
    double mid() const {return (l+h)*0.5;}
    double mag() const {return std::max(std::abs(l),std::abs(h));}
};
I operator+(I a,I b) {return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b) {return {dn(a.l-b.h),up(a.h-b.l)};}
I operator-(I a) {return {-a.h,-a.l};}
I operator*(I a,I b) {
    const double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {dn(std::min({p,q,r,s})),up(std::max({p,q,r,s}))};
}
I operator/(I a,I b) {
    assert(b.l>0||b.h<0);
    return a*I(dn(1/b.h),up(1/b.l));
}
I pad(I a,double e) {return a+I(-e,e);}
I square(I a) {
    return {a.l<=0&&a.h>=0 ? 0 : dn(std::min(a.l*a.l,a.h*a.h)),
            up(std::max(a.l*a.l,a.h*a.h))};
}
using MpFunction=int(*)(Mp*,const Mp*,int);
double trans(double a,MpFunction fn,int dir) {
    struct Context {
        Mp m;
        Context() {mpfr_init2(&m,90);}
        ~Context() {mpfr_clear(&m);}
    };
    thread_local Context ctx;
    mpfr_set_d(&ctx.m,a,0);
    fn(&ctx.m,&ctx.m,dir);
    return mpfr_get_d(&ctx.m,dir);
}
I monotone(I a,MpFunction fn) {return {trans(a.l,fn,3),trans(a.h,fn,2)};}
I expi(I a) {return monotone(a,mpfr_exp);}
I logi(I a) {assert(a.l>0);return monotone(a,mpfr_log);}
I sqrti(I a) {assert(a.l>=0);return monotone(a,mpfr_sqrt);}
I trip(I a,MpFunction fn) {
    double m=a.mid(), e=(a-I(m)).mag();
    return pad(monotone(I(m),fn),e);
}
I constant(int(*f)(Mp*,int)) {
    Mp m;
    mpfr_init2(&m,90);
    f(&m,3); double lo=mpfr_get_d(&m,3);
    f(&m,2); double hi=mpfr_get_d(&m,2);
    mpfr_clear(&m);
    return {lo,hi};
}
struct D {
    I x,p;
    D(I value=0,I tangent=0):x(value),p(tangent){}
    D(double value):x(value),p(0){}
};
D operator+(D a,D b){return {a.x+b.x,a.p+b.p};}
D operator-(D a,D b){return {a.x-b.x,a.p-b.p};}
D operator-(D a){return {-a.x,-a.p};}
D operator*(D a,D b){return {a.x*b.x,a.x*b.p+a.p*b.x};}
D operator/(D a,D b){I x=a.x/b.x;return {x,(a.p-x*b.p)/b.x};}
D ex(D a){I x=expi(a.x);return {x,x*a.p};}
D ln(D a){return {logi(a.x),a.p/a.x};}
D sq(D a){I x=sqrti(a.x);return {x,a.p/(2*x)};}
