// Interval and score evaluation adapted from the r544 native suffix-122 audit.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <tuple>
#include <optional>
#include <string_view>

#if defined(GRID_BITS) && GRID_BITS>=59
using Z = __int128_t;
std::ostream& operator<<(std::ostream& out, Z value) {
    assert(value>=std::numeric_limits<std::int64_t>::min() &&
           value<=std::numeric_limits<std::int64_t>::max());
    return out << static_cast<std::int64_t>(value);
}
#else
using Z = std::int64_t;
#endif
using W = __int128_t;
#ifndef GRID_BITS
constexpr int grid_bits = 57;
#else
constexpr int grid_bits = GRID_BITS;
#endif
constexpr Z scale = Z(1) << grid_bits;
constexpr int dimension = 5;

Z narrow(W n) {
    assert(n >= std::numeric_limits<Z>::min() && n <= std::numeric_limits<Z>::max());
    return static_cast<Z>(n);
}

Z down(W n, W d) {
    assert(d > 0);
    const W quotient = n / d;
    return narrow(quotient - (n % d < 0));
}
Z up(W n, W d) {
    assert(d > 0);
    const W quotient = n / d;
    return narrow(quotient + (n % d > 0));
}

struct Range {
    Z l = 0;
    Z u = 0;
    Range() = default;
    explicit Range(Z point) : l(point), u(point) {}
    Range(Z low, Z high) : l(low), u(high) { assert(l <= u); }
};
Range number(Z n, Z d = 1) {
    return {down(W(n)*scale,d),up(W(n)*scale,d)};
}
const Range zero, one(scale), unit(0,scale), M=number(3,200), cap2=number(7834401,1000000);
const Range scaled_cap2=number(7834401,16000000);
Range operator+(Range a, Range b) {
    return {narrow(W(a.l)+b.l),narrow(W(a.u)+b.u)};
}
Range operator-(Range a, Range b) {
    return {narrow(W(a.l)-b.u),narrow(W(a.u)-b.l)};
}
Range operator*(Range a, Range b) {
    const auto [low,high] = std::minmax({W(a.l)*b.l,W(a.l)*b.u,W(a.u)*b.l,W(a.u)*b.u});
    return {down(low,scale),up(high,scale)};
}
Range operator/(Range a, Range b) {
    assert(b.l > 0);
    return {down(W(a.l)*scale,a.l < 0 ? b.l : b.u),
            up(W(a.u)*scale,a.u < 0 ? b.u : b.l)};
}
Range sq(Range a) {
    const W lower = W(a.l)*a.l, upper = W(a.u)*a.u;
    return {a.l<=0 && a.u>=0 ? 0 : down(std::min(lower,upper),scale),
            up(std::max(lower,upper),scale)};
}
Range physical(Range a) {
    return {std::max(a.l,Z(0)),std::min(a.u,scale)};
}
Range affine(Range a, Range b, Range x) {
    assert(0 <= x.l && x.u <= scale);
    const auto numerator=[](Z p, Z q, Z w) { return W(scale-w)*p+W(w)*q; };
    return {down(std::min(numerator(a.l,b.l,x.l),numerator(a.l,b.l,x.u)),scale),
            up(std::max(numerator(a.u,b.u,x.l),numerator(a.u,b.u,x.u)),scale)};
}

Range mobius(Range e, Range h) {
    assert(0 < e.l && e.u < scale && -scale < h.l && h.u < scale);
    const auto point=[](Z i,Z j) { return (Range(i)+Range(j))/(one+Range(i)*Range(j)); };
    return {point(e.l,h.l).l,point(e.u,h.u).u};
}

Range odds(Range x, Range f) {
    assert(0 <= x.l && x.u <= scale && f.l > 0 && f.u <= 4*scale);
    const auto point=[](Z w,Z k) { return Range(w)*Range(k)/affine(one,Range(k),Range(w)); };
    return physical({point(x.l,f.l).l,point(x.u,f.u).u});
}

Range radial(Range a) {
    assert(0 <= a.l && a.u <= 3*scale);
    const auto point=[](Z s) {
        // F(s)=1-((1-s)/(1+s))^2 is stable near s=1.
        return physical(one-sq((one-Range(s))/(one+Range(s))));
    };
    const Range lo=point(a.l), hi=point(a.u);
    return {std::min(lo.l,hi.l), a.l<=scale && a.u>=scale ? scale : std::max(lo.u,hi.u)};
}
Z isqrt(W n) {
    assert(0 <= n && n <= W(scale/2)*(scale/2));
    if (n == 0) return 0;
    W t=scale/2;
    for (;;) {
        const W next=(t+n/t)/2;
        if (next >= t) {
            assert(t*t <= n && (t+1)*(t+1) > n);
            return narrow(t);
        }
        t=next;
    }
}
Range root_share(Range x) {
    assert(0 <= x.l && x.u <= scale);
    const auto n=[](Z u) { return W(u)*(scale-u); };
    const Z low=isqrt(std::min(n(x.l),n(x.u)));
    const W top=n(std::clamp(scale/2,x.l,x.u));
    const Z high=isqrt(top);
    return {low,high+(W(high)*high < top)};
}

struct Jet {
    Range v;
    std::array<Range,dimension> d{};
    explicit Jet(Range value, int axis=-1) : v(value) {
        if (axis >= 0) d[axis]=one;
    }
};
Jet operator+(const Jet& a, const Jet& b) {
    Jet out(a.v+b.v);
    for (int j=0;j<dimension;++j) out.d[j]=a.d[j]+b.d[j];
    return out;
}
Jet operator-(const Jet& a, const Jet& b) {
    Jet out(a.v-b.v);
    for (int j=0;j<dimension;++j) out.d[j]=a.d[j]-b.d[j];
    return out;
}
Jet operator*(const Jet& a, const Jet& b) {
    Jet out(a.v*b.v);
    for (int j=0;j<dimension;++j) out.d[j]=a.d[j]*b.v+a.v*b.d[j];
    return out;
}
Jet operator/(const Jet& a, const Jet& b) {
    Jet out(a.v/b.v);
    for (int j=0;j<dimension;++j) out.d[j]=(a.d[j]-out.v*b.d[j])/b.v;
    return out;
}
Jet sq(const Jet& a) {
    Jet out(sq(a.v));
    const Range twice=a.v+a.v;
    for (int j=0;j<dimension;++j) out.d[j]=twice*a.d[j];
    return out;
}
Jet affine(const Jet& a, const Jet& b, const Jet& x) {
    Jet out(affine(a.v,b.v,x.v));
    for (int j=0;j<dimension;++j)
        out.d[j]=affine(a.d[j],b.d[j],x.v)+(b.v-a.v)*x.d[j];
    return out;
}
Jet mobius(const Jet& e, const Jet& h) {
    Jet out(mobius(e.v,h.v));
    const Range den=sq(one+e.v*h.v);
    for (int j=0;j<dimension;++j)
        out.d[j]=((one-sq(h.v))*e.d[j]+(one-sq(e.v))*h.d[j])/den;
    return out;
}
Jet odds(const Jet& x, const Jet& f) {
    Jet out(odds(x.v,f.v));
    const Range den=sq(affine(one,f.v,x.v));
    for (int j=0;j<dimension;++j)
        out.d[j]=(f.v*x.d[j]+x.v*(one-x.v)*f.d[j])/den;
    return out;
}
Jet radial(const Jet& a) {
    Jet out(radial(a.v));
    const Range base=one+a.v;
    const Range slope=number(4)*(one-a.v)/(sq(base)*base);
    for (int j=0;j<dimension;++j) out.d[j]=slope*a.d[j];
    return out;
}
Jet root_share(const Jet& x) {
    Jet out(root_share(x.v));
    const Range slope=(one-x.v-x.v)/(out.v+out.v);
    for (int j=0;j<dimension;++j) out.d[j]=slope*x.d[j];
    return out;
}
Range radius_for_score(Range r) { return physical(r); }
Jet radius_for_score(const Jet& r) { return r; }
Range mixing(Range r) {
    assert(r.l >= 0);
    return {down(W(r.l)*scale,scale+r.l),up(W(r.u)*scale,scale+r.u)};
}
Jet mixing(const Jet& r) {
    Jet out(mixing(r.v));
    const Range den=sq(one+r.v);
    for (int j=0;j<dimension;++j) out.d[j]=r.d[j]/den;
    return out;
}

template<class V> struct Chart { V radius, share, t, h; };

template<class V> Chart<V> pinch(const V& e, const Chart<V>& s, int sign) {
    const V h=sign==1 ? s.h : V(zero)-s.h;
    const V a=sq(V(one)-e), b=sq(V(one)+e*h);
    return {radius_for_score(s.radius*affine(a,b,s.share)/sq(V(one)+e*s.t)),
            odds(s.share,b/a),mobius(e,s.t),mobius(e,h)};
}
template<class V> Chart<V> square_state(const Chart<V>& p, int sign) {
    const V product=p.t*p.h;
    return {radial(p.radius),p.share,affine(sq(p.t),sq(p.h)*p.share,mixing(p.radius)),
            sign==1 ? product : V(zero)-product};
}
template<class V> Chart<V> terminal(const V& e, Chart<V> s) {
    for (int sign : {1,-1}) s=square_state(pinch(e,s,sign),sign);
    return pinch(e,s,-1);
}

bool direct(Range e, Chart<Range> state) {
    const auto [r,x,j,g]=terminal(e,state);
    const Range A((one+sq(j)).l), D((one+sq(g)*x).l);
    const Range C((one+number(2)*root_share(x)).u);
    if (W(A.l)*scale < W(D.l)*r.l || W(A.l)*scale > W(D.l)*r.u) {
        const Range tip(W(A.l)*scale < W(D.l)*r.l ? r.l : r.u);
        return ((grid_bits>=59 ? scaled_cap2 : cap2)*sq(A+D*tip)-number(grid_bits>=59 ? 1 : 16)*tip*C).l > 0;
    }
    return ((grid_bits>=59 ? scaled_cap2 : cap2)*A*D-number(grid_bits>=59 ? 1 : 4, grid_bits>=59 ? 4 : 1)*C).l > 0;
}

using Box = std::array<Range,dimension>;

Jet margin(const Box& box) {
    const Jet e(box[0],0), r(box[1],1), x(box[2],2), t(box[3],3), h(box[4],4);
    const auto [rf,xf,jf,gf]=terminal(e,square_state(Chart<Jet>{r,x,mobius(e,t),mobius(e,h)},1));
    const Jet A=Jet(one)+sq(jf), D=Jet(one)+sq(gf)*xf;
    const Jet C=Jet(one)+Jet(number(2))*root_share(xf);
    // Difference of the squared cap denominator and the squared arm numerator.
    return Jet(grid_bits>=59 ? scaled_cap2 : cap2)*sq(A+D*rf)-Jet(number(grid_bits>=59 ? 1 : 16))*rf*C;
}

Z centered(const Box& box) {
    if (box[1].l < number(4,5).l || box[1].u > number(23,25).u ||
        box[2].l < number(3,10).l || box[2].u > number(2,5).u) return 0;
    const auto derivative=margin(box).d;
    Box center=box;
    for (int i=0;i<dimension;++i) {
        const auto [a,b]=box[i];
        center[i]=Range(derivative[i].l>=0 ? a : derivative[i].u<=0 ? b : a+(b-a)/2);
    }
    Range bound=margin(center).v;
    for (int i=0;i<dimension;++i)
        bound=bound+derivative[i]*(box[i]-center[i]);
    return bound.l;
}

#include "joint.inc"

struct Counts {
    std::int64_t boxes=0, joint=0, excluded_trace=0, excluded_radius=0, direct=0, centered=0;
    Z min_center=std::numeric_limits<Z>::max();
    int depth=0;
};

// Row 3 starts at tag 0 (positive) or tag 8 (negative).
// The preceding side row starts at tag 3 or at a tag with opposite h.
enum class Entry { through_21, tag0_from3, tag0_from2, tag8_from3, tag8_from13, tag0_from3_via8, tag8_from3_via8 };

// Return a lower grid endpoint for F^{-1}(wanted) on [0,1].
Z inverse_radial_lower(Z wanted) {
    Z lo=0, hi=scale;
    while (hi-lo>1) {
        const Z mid=lo+(hi-lo)/2;
        if (radial(Range(mid)).u<=wanted) lo=mid;
        else hi=mid;
    }
    return lo;
}

bool check(Box box, Entry entry, Counts& counts) {
    const bool nonbare=entry!=Entry::through_21;
    const auto [e,r,x,t,h]=box;
    const Range inv_a=one/sq(one-e), inv_b=one/sq(one+e*h);
    const Range inverse=affine(inv_a,inv_b,x);
    const Range eta=odds(x,inv_b/inv_a);
    const Range g2=sq(mobius(e,zero-M));
    Range prior_radius=one;
    Range floor=(sq(e)+g2*eta)/number(2);
    if (nonbare) {
        const Range c2=sq((one-e)/(one+e));
        const Range inverse_c2=one/c2;
        const Range before3=odds(eta,inverse_c2);
        const bool from3=entry==Entry::tag0_from3 || entry==Entry::tag8_from3 ||
                        entry==Entry::tag0_from3_via8 || entry==Entry::tag8_from3_via8;
        const bool positive=entry==Entry::tag0_from3 || entry==Entry::tag0_from2 || entry==Entry::tag0_from3_via8;
        Range prev_t=from3 ? Range(0,sq(M).u) : Range((sq(e)/number(2)).l,sq(mobius(e,M)).u);
        Range aligned=from3 ? Range(-sq(M).u,sq(M).u) : Range(-M.u,(zero-e*mobius(e,zero-M)).u);
        const Range share_in=odds(before3,sq(one-e)/sq(one+e*aligned));
        const auto cap_at_side=[&](Range share, Range input_radius, Range input_t, Range input_h) {
            const Range inverse_pin=sq(one+e*input_t)*affine(inv_a,one/sq(one+e*input_h),share);
            return Range(std::min(scale,(input_radius/inverse_pin).u));
        };
        const Range p=sq(mobius(e,M)), m3=sq(M);
        // Invert the outer square and the row-3/side radius factors to get
        // lower bounds on the two most recent pinch radii.
        const Range row1_input=r*inverse*sq(one+e*t);
        const Range row3_factor=affine(one,inverse_c2,eta);
        if (row1_input.l>scale) {
            ++counts.excluded_radius;
            return true;
        }
        const Range row3_min(inverse_radial_lower(row1_input.l));
        const Z side_need=(row3_min*row3_factor).l;
        if (side_need>scale) {
            ++counts.excluded_radius;
            return true;
        }
        const Range side_min(inverse_radial_lower(side_need));
        const Z side_input_min=(side_min*sq(one+e*prev_t)*
            affine(inv_a,one/sq(one+e*aligned),before3)).l;
        if (side_input_min>scale) {
            ++counts.excluded_radius;
            return true;
        }
        // Any earlier side input has aligned relative coordinate at most
        // M^2. Its low endpoint is at least -p after a side, or -M^2 after 3.
        const Range earlier_j=mobius(e,Range(0,p.u));
        const Range earlier_g=mobius(e,Range(-p.u,m3.u));
        const auto side_trace=[&](Range share, Range radius) {
            return affine(sq(earlier_j),sq(earlier_g)*share,mixing(radius));
        };
        Range side_input;
        if (from3) {
            const bool older_positive=entry==Entry::tag0_from3 || entry==Entry::tag8_from3;
            const Range older_share=odds(share_in,inverse_c2);
            const Range older_side=cap_at_side(older_share,one,zero,sq(M));
            const Range earlier3(std::min(scale,(radial(older_side)/affine(one,inverse_c2,share_in)).u));
            side_input=Range(radial(earlier3).u);
            const Z earlier3_min=inverse_radial_lower(side_input_min);
            const Z older_side_need=(Range(earlier3_min)*affine(one,inverse_c2,share_in)).l;
            if (older_side_need>scale || earlier3_min>earlier3.u) {
                ++counts.excluded_radius;
                return true;
            }
            const Z older_side_min=inverse_radial_lower(older_side_need);
            if (older_side_min>older_side.u) {
                ++counts.excluded_radius;
                return true;
            }
            const Range T0=side_trace(older_share,Range(older_side_min,older_side.u));
            const Range H0=earlier_j*earlier_g;
            const Range earlier3_range(earlier3_min,earlier3.u);
            prev_t=affine(sq(T0),sq(H0)*share_in,mixing(earlier3_range));
            const Range h_mag=T0*H0;
            aligned=positive==older_positive ? h_mag : zero-h_mag;
        } else {
            const Range penultimate_side=cap_at_side(share_in,one,zero,sq(M));
            side_input=Range(radial(penultimate_side).u);
            const Z penultimate_min=inverse_radial_lower(side_input_min);
            if (penultimate_min>penultimate_side.u) {
                ++counts.excluded_radius;
                return true;
            }
            prev_t=side_trace(share_in,Range(penultimate_min,penultimate_side.u));
            aligned=zero-earlier_j*earlier_g;
        }
        const Range refined_share=odds(before3,sq(one-e)/sq(one+e*aligned));
        if (from3) {
            const Range earlier_share=odds(refined_share,inverse_c2);
            const Range refined_side=cap_at_side(earlier_share,one,zero,sq(M));
            const Range refined_third(std::min(scale,
                (radial(refined_side)/affine(one,inverse_c2,refined_share)).u));
            side_input=Range(std::min(side_input.u,radial(refined_third).u));
        } else {
            const Range refined_side=cap_at_side(refined_share,one,zero,sq(M));
            side_input=Range(std::min(side_input.u,radial(refined_side).u));
        }
        const Range j=mobius(e,prev_t), g=mobius(e,aligned);
        const Range undoes_side=sq(one+e*Range(prev_t.l))*
            affine(inv_a,one/sq(one+e*Range(aligned.u)),before3);
        const Range side(std::min(scale,(side_input/undoes_side).u));
        const Range row3(std::min(scale,(radial(side)/affine(one,inverse_c2,eta)).u));
        prior_radius=Range(radial(row3).u);
        if (side_min.l>side.u || row3_min.l>row3.u) {
            ++counts.excluded_radius;
            return true;
        }
        const Range side_range(side_min.l,side.u);
        const Range T=affine(sq(j),sq(g)*before3,mixing(side_range));
        const Range H=j*g;
        floor=affine(sq(T),sq(H)*eta,mixing(Range(row3_min.l,row3.u)));
        const Range mag=T*H;
        const Z min_h=mag.l, max_h=mag.u;
        const Z h_low=positive ? min_h : -max_h, h_high=positive ? max_h : -min_h;
        if (h.u<h_low || h.l>h_high) {
            ++counts.excluded_trace;
            return true;
        }
        box[4]=Range(std::max(h.l,h_low),std::min(h.u,h_high));
    }
    if (floor.l > t.u) {
        ++counts.excluded_trace;
        return true;
    }
    box[3]=Range(std::max(t.l,floor.l),t.u);
    const Z max_r=(prior_radius/(sq(one+e*box[3])*inverse)).u;
    if (max_r < r.l) {
        ++counts.excluded_radius;
        return true;
    }
    box[1]=Range(r.l,std::min(r.u,max_r));
    const Chart<Range> last={box[1],x,mobius(e,box[3]),mobius(e,box[4])};
    if (direct(e,square_state(last,1))) {
        ++counts.direct;
        return true;
    }
    if (nonbare) {
        const Z bound=centered(box);
        if (bound > 0) {
            ++counts.centered;
            counts.min_center=std::min(counts.min_center,bound);
            return true;
        }
    }
    const int origin = entry==Entry::tag8_from3 ? 0 : entry==Entry::tag8_from3_via8 ? 8 : -1;
    if (origin>=0 && joint_check(box,origin)) {
        ++counts.joint;
        return true;
    }
    return false;
}

void cover(Box root, Entry entry, Z scaled_e_weight) {
    const std::array<const char*,7> labels{"21","tag0_from3_via0","tag0_from2","tag8_from3_via0","tag8_from13",
                                              "tag0_from3_via8","tag8_from3_via8"};
    const std::array<Z,dimension> weights{scaled_e_weight,20,1000,20,8};
    std::vector<std::pair<Box,int>> pending{{root,0}};
    const char* label=labels[static_cast<int>(entry)];
    Counts data;
    while (!pending.empty()) {
        auto [box,depth]=pending.back();
        pending.pop_back();
        ++data.boxes;
        data.depth=std::max(data.depth,depth);
        if (check(box,entry,data)) continue;
        int axis=0;
        for (int i=1;i<dimension;++i) {
            if (W(box[i].u-box[i].l)*weights[i] > W(box[axis].u-box[axis].l)*weights[axis])
                axis=i;
        }
        const auto [a,b]=box[axis];
        const Z mid=a+(b-a)/2;
        if (!(a<mid && mid<b && depth<150 && data.boxes<25000000)) {
            std::cerr << label << " unresolved e,r,x,t,h grid box ";
            for (const Range v : box) std::cerr << '[' << v.l << ',' << v.u << "] ";
            std::cerr << data.boxes << ' ' << depth << '\n';
            std::exit(2);
        }
        box[axis]=Range(mid,b);
        pending.emplace_back(box,depth+1);
        box[axis]=Range(a,mid);
        pending.emplace_back(box,depth+1);
    }
    assert(data.boxes==2*(data.excluded_trace+data.excluded_radius+data.direct+data.centered+data.joint)-1);
    std::cout << label
              << " boxes=" << data.boxes << " depth=" << data.depth
              << " trace=" << data.excluded_trace << " radius=" << data.excluded_radius
              << " joint=" << data.joint << " direct=" << data.direct << " centered=" << data.centered;
    if (data.centered) std::cout << " min_center_units=" << data.min_center;
    std::cout << std::endl;
}

int main(int argc,char** argv) {
    assert(argc==3);
    const Z lo=std::stoll(argv[1]), hi=std::stoll(argv[2]);
    constexpr Z denominator=1000000000000000000LL;
    assert(819203874850000000LL<=lo && lo<=hi && hi<=819203874918221340LL);
    const Range e(number(denominator-hi,denominator+hi).l,
                  number(denominator-lo,denominator+lo).u);
    const Range p=sq(mobius(e,M));
    assert(p.u<M.l && M.u<e.l && (mobius(e,zero-M)).l>0);
    const Chart<Range> seed{one,number(9,25),zero,zero};
    const Range c2=sq((one-e)/(one+e));
    const auto after3=square_state(Chart<Range>{affine(one,c2,seed.share),odds(seed.share,c2),zero,zero},1);
    assert(direct(e,seed));
    assert(direct(e,square_state(pinch(e,after3,1),1)));
    std::cout << "scale=" << scale << " c=[" << lo << ',' << hi << "]/10^18"
              << " e_units=[" << e.l << ',' << e.u << "] empty=pass bare31=pass" << std::endl;
    const Range h21(-(mobius(e,M)*mobius(e,sq(M))).u,-(e*mobius(e,zero-M)).l);
    const Z row3max=sq(p).u;
    const Z ew=2000;
    const Range c_lower = (one-e)/(one+e);
    const Range gain(std::min(sq(c_lower).l,
                              (sq(one-e)/sq(one+e*M)).l));
    assert(radial(physical(number(94,100)*gain)).l >= number(94,100).u);
    cover({e,unit,unit,Range((sq(e)/number(2)).l,p.u),h21},Entry::through_21,ew);
    const auto third=[&](const Chart<Range>& s) {
        return square_state(Chart<Range>{s.radius*affine(one,c2,s.share),odds(s.share,c2),s.t,s.h},1);
    };
    for (int sign : {1,-1}) {
        const auto bare_tail=third(square_state(pinch(e,after3,sign),sign));
        assert(direct(e,square_state(pinch(e,bare_tail,1),1)));
    }
    std::cout << "bare3131=pass bare3231=pass" << std::endl;
    const Range trace((sq(sq(e))/number(8)).l,row3max);
    cover({e,unit,unit,trace,Range(0,row3max)},Entry::tag0_from3,ew);
    cover({e,unit,unit,trace,Range(0,row3max)},Entry::tag0_from2,ew);
    cover({e,unit,unit,trace,Range(-row3max,0)},Entry::tag8_from3,ew);
    cover({e,unit,unit,trace,Range(-row3max,0)},Entry::tag8_from13,ew);
    cover({e,unit,unit,trace,Range(0,row3max)},Entry::tag0_from3_via8,ew);
    cover({e,unit,unit,trace,Range(-row3max,0)},Entry::tag8_from3_via8,ew);
    std::cout << "joint_calls=" << joint_calls << " tail_nodes=" << tail_nodes
              << " tail_max=" << tail_max << " pair_cuts=" << pair_cuts << std::endl;
}
