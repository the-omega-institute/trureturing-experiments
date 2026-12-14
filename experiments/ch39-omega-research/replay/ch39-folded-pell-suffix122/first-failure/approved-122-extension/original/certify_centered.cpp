// Reuse the outward arithmetic and terminal score bound from the prior replay.
#include <cstdlib>
#include <string>

#include "interval_primitives.inc"

const I zero(0);
const I two(2*S);
#include "centered_score.inc"

enum class Ending { through_21, nonbare_31 };

struct Bounds {
    I axes, eta;
};

Bounds undo_row_one(I e, I x, I h) {
    const I inv_u = one/square(one-e);
    const I inv_v = one/square(one+e*h);
    const I axes = blend(inv_u,inv_v,x);
    return {axes,clip(x*inv_v/axes)};
}

bool return_below(Ending ending, const Box& box) {
    const auto [e,r,x,t,h] = box;
    const auto [axes,eta] = undo_row_one(e,x,h);
    const I g_min_sq = square(phi(e,-m));
    I before = one;
    I lower_t = (square(e)+g_min_sq*eta)/two;
    if (ending == Ending::nonbare_31) {
        const I c2 = square((one-e)/(one+e));
        const I y = clip(eta/(c2+(one-c2)*eta));
        const I L = clip(one/blend(one/square(one-e),one/square(one+e*m),y));
        const I side_cap(L.hi);
        const I side_radius(radial_square(side_cap).hi);
        const I Q = clip(side_radius/(one+(one/c2-one)*eta));
        const I row3_cap(Q.hi);
        before = I(radial_square(row3_cap).hi);

        // Both minus-trace lower bounds decrease with the pinched radius.
        const I T = (square(e)+side_cap*g_min_sq*y)/(one+side_cap);
        const I H2 = square(e)*g_min_sq;
        lower_t = (square(T)+row3_cap*H2*eta)/(one+row3_cap);
    }
    if (lower_t.lo > t.hi) return true;
    const I clipped_t(std::max(lower_t.lo,t.lo),t.hi);
    const Int radius_cap = (before/(square(one+e*clipped_t)*axes)).hi;
    if (r.lo > radius_cap) return true;
    const I clipped_r(r.lo,std::min(r.hi,radius_cap));
    return below(e,after({clipped_r,x,phi(e,clipped_t),phi(e,h)},1)) ||
        (ending == Ending::nonbare_31 && centered_below({e,clipped_r,x,clipped_t,h}));
}

void certify(Ending ending, Box root) {
    // The e band is narrow and the score varies much faster in share.
    const std::array<Int,5> weights{50000,20,1200,20,5};
    std::vector<std::pair<Box,int>> stack{{root,0}};
    Int boxes = 0;
    int deepest = 0;
    while (!stack.empty()) {
        auto [box,depth] = stack.back();
        stack.pop_back();
        ++boxes;
        deepest = std::max(deepest,depth);
        if (return_below(ending,box)) continue;
        if (boxes >= 150000000 || depth >= 100) {
            for (I interval : box) std::cerr << '[' << interval.lo << ',' << interval.hi << "] ";
            std::cerr << boxes << " boxes, depth " << depth << '\n';
            std::abort();
        }
        int axis = 0;
        for (int i=1; i<5; ++i) {
            if ((box[i].hi-box[i].lo)*weights[i]>(box[axis].hi-box[axis].lo)*weights[axis])
                axis = i;
        }
        const I interval = box[axis];
        const Int mid = interval.lo+(interval.hi-interval.lo)/2;
        assert(interval.lo < mid && mid < interval.hi);
        box[axis] = I(mid,interval.hi);
        stack.emplace_back(box,depth+1);
        box[axis] = I(interval.lo,mid);
        stack.emplace_back(box,depth+1);
    }
    std::cout << (ending == Ending::through_21 ? "21" : "nonbare 31")
              << ": " << boxes << " boxes, depth " << deepest << std::endl;
}

int main(int argc, char** argv) {
    const Int high = argc == 2 ? std::stoll(argv[1]) : 819203862;
    assert(819203700 <= high && high < 819203875);
    const I c(rat(819203700,1000000000).lo,rat(high,1000000000).hi);
    const I e = (one-c)/(one+c);
    const I p = square(phi(e,m));
    assert(0 < p.hi && p.hi < m.lo && m.hi < e.lo);
    std::cout << "c in [819203700," << high << "] / 1000000000" << std::endl;

    const State seed{one,rat(9,25),zero,zero};
    const I c2 = square((one-e)/(one+e));
    const I retain = blend(one,c2,seed.x);
    const State bare3 = after({retain,clip(seed.x*c2/retain),zero,zero},1);
    assert(below(e,seed));
    assert(below(e,after(pinch(e,bare3,1),1)));
    std::cout << "empty and bare 31: one box each" << std::endl;

    const Int bound_h = (phi(e,m)*phi(e,square(m))).hi;
    const Int min_h = (e*phi(e,-m)).lo;
    const I side_t((square(e)/two).lo,p.hi);
    certify(Ending::through_21,{e,unit,unit,side_t,I(-bound_h,-min_h)});
    const Int limit = square(I(p.hi)).hi;
    const I row3_t((square(square(e))/I(8*S)).lo,limit);
    certify(Ending::nonbare_31,{e,unit,unit,row3_t,I(-limit,limit)});
}
