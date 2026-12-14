// Exact outward interval check of the nonbare 31 branch only.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Int = std::int64_t;
using Wide = __int128;
constexpr Int S = 1000000000000LL;

Int floor_div(Wide n, Wide d) {
    assert(d > 0);
    const Wide q = n / d;
    return q - (n % d < 0);
}
Int ceil_div(Wide n, Wide d) { return -floor_div(-n, d); }

struct I {
    Int lo, hi;
    I(Int a, Int b) : lo(a), hi(b) { assert(a <= b); }
    explicit I(Int n) : I(n, n) {}
};
const I one(S), unit(0, S), m(15*S/1000);
I rat(Int a, Int b) { return {floor_div(Wide(a)*S,b), ceil_div(Wide(a)*S,b)}; }
I operator+(I a, I b) { return {a.lo+b.lo,a.hi+b.hi}; }
I operator-(I a) { return {-a.hi,-a.lo}; }
I operator-(I a, I b) { return a + -b; }
I operator*(I a, I b) {
    const auto [lo,hi] = std::minmax({Wide(a.lo)*b.lo,Wide(a.lo)*b.hi,Wide(a.hi)*b.lo,Wide(a.hi)*b.hi});
    return {floor_div(lo,S),ceil_div(hi,S)};
}
I operator/(I a, I b) {
    assert(b.lo > 0);
    return a*I(floor_div(Wide(S)*S,b.hi),ceil_div(Wide(S)*S,b.lo));
}
I square(I a) {
    if (a.hi < 0) a = -a;
    const Int lo = std::max(a.lo,Int(0)), hi = std::max(-a.lo,a.hi);
    return {floor_div(Wide(lo)*lo,S),ceil_div(Wide(hi)*hi,S)};
}
I clip(I a) { return {std::max(a.lo,Int(0)),std::min(a.hi,S)}; }
I phi(I e, I x) {
    assert(0 < e.lo && e.hi < S && -S < x.lo && x.hi < S);
    return {floor_div(Wide(e.lo+x.lo)*S*S,Wide(S)*S+Wide(e.lo)*x.lo),
            ceil_div(Wide(e.hi+x.hi)*S*S,Wide(S)*S+Wide(e.hi)*x.hi)};
}
I blend(I a, I b, I x) {
    assert(0 <= x.lo && x.hi <= S);
    const auto value = [](Int a, Int b, Int x) { return Wide(S-x)*a+Wide(x)*b; };
    return {floor_div(std::min(value(a.lo,b.lo,x.lo),value(a.lo,b.lo,x.hi)),S),
            ceil_div(std::max(value(a.hi,b.hi,x.lo),value(a.hi,b.hi,x.hi)),S)};
}
Wide radial_n(Int r) { return Wide(4)*r*S*S; }
Wide radial_d(Int r) { return Wide(S+r)*(S+r); }
I radial_square(I r) {
    return {floor_div(radial_n(r.lo),radial_d(r.lo)),ceil_div(radial_n(r.hi),radial_d(r.hi))};
}

struct State { I r,x,t,h; };
struct Pinch { I r,x,j,g; };
Pinch pinch(I e, State s, int sign) {
    I aligned = sign == 1 ? s.h : -s.h;
    I a = square(one-e), b = square(one+e*aligned);
    I r = clip(s.r * blend(a,b,s.x)/square(one+e*s.t));
    I relative = b/a;
    const auto endpoint = [](Int x, Int b, bool upper) {
        Wide num = Wide(x)*b;
        Wide den = Wide(S-x)*S+num;
        return upper ? ceil_div(num*S,den) : floor_div(num*S,den);
    };
    I x(endpoint(s.x.lo,relative.lo,false),endpoint(s.x.hi,relative.hi,true));
    return {r,x,phi(e,s.t),phi(e,aligned)};
}
State after(Pinch p, int sign) {
    I mix(floor_div(Wide(p.r.lo)*S,S+p.r.lo),ceil_div(Wide(p.r.hi)*S,S+p.r.hi));
    I h = p.j*p.g;
    return {radial_square(p.r),p.x,blend(square(p.j),square(p.g)*p.x,mix),sign == 1 ? h : -h};
}
Int ceil_sqrt(Wide n) {
    Int lo=0, hi=S/2;
    while (lo<hi) {
        Int mid=(lo+hi)/2;
        if (Wide(mid)*mid<n) lo=mid+1;
        else hi=mid;
    }
    return lo;
}
bool below(I e, State state) {
    state = after(pinch(e,state,1),1);
    state = after(pinch(e,state,-1),-1);
    const auto [r,x,j,g] = pinch(e,state,-1);
    const Int closest = std::clamp(S/2,x.lo,x.hi);
    const I C(S+2*ceil_sqrt(Wide(closest)*(S-closest)));
    const I A((one+square(j)).lo), D((one+square(g)*x).lo);
    const I cap = square(rat(2799,1000));
    if (Wide(D.lo)*r.lo <= Wide(A.lo)*S && Wide(D.lo)*r.hi >= Wide(A.lo)*S)
        return 4*C.hi < (cap*A*D).lo;
    const I r_endpoint(Wide(D.lo)*r.hi < Wide(A.lo)*S ? r.hi : r.lo);
    return 16*(C*r_endpoint).hi < (cap*square(A+D*r_endpoint)).lo;
}
using Box = std::array<I,5>;
bool test(const Box& box) {
    const auto [e,r,x,t,h] = box;
    const I inv_u = one/square(one-e), inv_v = one/square(one+e*h);
    const I axes = blend(inv_u,inv_v,x), eta = clip(x*inv_v/axes);
    const I c2 = square((one-e)/(one+e));
    const I inverse_row3 = one+(one/c2-one)*eta;
    const I y = clip(eta/(c2+(one-c2)*eta));
    const I L = clip(one/blend(inv_u,one/square(one+e*m),y));
    const I side(radial_square(I(L.hi)).hi);
    const I row3(radial_square(I(clip(side/inverse_row3).hi)).hi);
    const Int limit = (row3/(square(one+e*t)*axes)).hi;
    if (r.lo>limit) return true;
    return below(e,after({I(r.lo,std::min(r.hi,limit)),x,phi(e,t),phi(e,h)},1));
}
int main(int argc, char** argv) {
    const I c_lo = rat(8192000,10000000), c_hi = rat(argc == 2 ? std::stoll(argv[1]) : 8192037,10000000);
    const I c(c_lo.lo,c_hi.hi), e=(one-c)/(one+c);
    const I p = square(phi(e,m));
    assert(0 < p.hi && p.hi < m.lo && m.hi < e.lo);
    const Int limit = square(I(p.hi)).hi;
    const I t((square(square(e))/I(8*S)).lo,limit), h(-limit,limit);
    const int weights[] = {128,1,5,1,1};
    std::vector<std::pair<Box,int>> stack{{{e,unit,unit,t,h},0}};
    int boxes=0, deepest=0;
    while (!stack.empty()) {
        auto [box,depth] = stack.back();
        stack.pop_back();
        ++boxes;
        deepest=std::max(deepest,depth);
        if (test(box)) continue;
        assert(boxes < 12000000 && depth < 100);
        int axis=0;
        for (int i=1;i<5;++i)
            if ((box[i].hi-box[i].lo)*weights[i]>(box[axis].hi-box[axis].lo)*weights[axis])
                axis=i;
        const I interval=box[axis];
        const Int mid=(interval.lo+interval.hi)/2;
        assert(interval.lo < mid && mid < interval.hi);
        box[axis]=I(mid,interval.hi);
        stack.emplace_back(box,depth+1);
        box[axis]=I(interval.lo,mid);
        stack.emplace_back(box,depth+1);
    }
    std::cout << "nonbare 31 up to numerator " << c_hi.hi / (S/10000000) << " " << boxes << " boxes, depth " << deepest << '\n';
}
