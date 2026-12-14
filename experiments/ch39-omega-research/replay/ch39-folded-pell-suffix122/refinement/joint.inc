// Small native automaton feeding prefix tag 0. The literal table is checked by replay.
const std::array<std::array<std::pair<int,char>,2>,16> incoming = [] {
    std::array<std::array<std::pair<int,char>,2>,16> a{};
    a[0]={{{2,'1'},{3,'1'}}};
    a[2]={{{0,'2'},{7,'2'}}};
    a[3]={{{0,'3'},{8,'3'}}};
    a[7]={{{2,'3'},{13,'3'}}};
    a[8]={{{3,'2'},{13,'2'}}};
    a[13]={{{7,'1'},{8,'1'}}};
    return a;
}();

std::int64_t joint_calls=0, tail_nodes=0;
std::size_t tail_max=0;
std::int64_t pair_cuts=0;
#ifndef TAIL_HORIZON
constexpr std::size_t tail_horizon=14;
#else
constexpr std::size_t tail_horizon=TAIL_HORIZON;
#endif

bool intersect(Range& a, Range b) {
    const Z lower=std::max(a.l,b.l), upper=std::min(a.u,b.u);
    if (lower>upper) return false;
    a=Range(lower,upper);
    return true;
}

Chart<Range> tag_box(Range e, int tag) {
    const Range p=sq(mobius(e,M)), row3=sq(p);
    Chart<Range> out{Range(number(94,100).l,scale),unit,Range(0,p.u),Range(0,p.u)};
    if (tag==0) return out;  // Includes the seed, and row 3 cannot enter tag 0.
    if (tag==2 || tag==8) out.h=zero-out.h;
    if (tag==3 || tag==7) {
        out.t=Range(0,row3.u);
        out.h=Range(-row3.u,row3.u);
    }
    return out;
}

Range gain_odds(Range e, Range c2, Range h, char row) {
    if (row=='3') return c2;
    const Range a=sq(one-e), b=sq(one+e*(row=='1'?h:zero-h));
    return b/a;
}

// For the first n-1 beats form the post-square boxes. The last beat is
// the prefix row-1 pinch, whose share is also the final prefix share.
std::optional<Box> contractor(const Box& target, int origin, std::string_view tail, bool seed) {
    const Range e=target[0];
    const Range c2=sq((one-e)/(one+e));
    const int n=static_cast<int>(tail.size());
    std::array<Chart<Range>,25> a;
    assert(n>=4 && n<static_cast<int>(a.size()));
    a[0]=seed ? Chart<Range>{one,number(9,25),zero,zero} : tag_box(e,origin);
    for (int i=1;i<n;++i) {
        const Range p=sq(mobius(e,M)), row3=sq(p);
        a[i]={Range(number(94,100).l,scale),unit,
              tail[i-1]=='3' ? Range(0,row3.u) : Range(0,p.u),
              tail[i-1]=='3' ? Range(-row3.u,row3.u) :
                  tail[i-1]=='1' ? Range(0,p.u) : Range(-p.u,0)};
    }
    a[n]={target[1],target[2],mobius(e,target[3]),mobius(e,target[4])};
    if (!intersect(a[n-1].t,target[3]) || !intersect(a[n-1].h,target[4]))
        return {};
    for (int pass=0;pass<5;++pass) {
        for (int i=n-1;i>=0;--i) {
            const char row=tail[i];
            const Range f=gain_odds(e,c2,a[i].h,row);
            if (!intersect(a[i].share,odds(a[i+1].share,one/f))) return {};
        }
        Range previous_side_ratio=one;
        for (int i=0;i<n;++i) {
            const char row=tail[i];
            const int sign=row=='2'?-1:1;
            const Chart<Range> s=a[i];
            Chart<Range> p=row=='3' ? Chart<Range>{physical(s.radius*affine(one,c2,s.share)),
                odds(s.share,c2),s.t,s.h} : pinch(e,s,sign);
            if (!intersect(p.share,a[i+1].share)) return {};
            // Inverse plus gain expressed in the same outgoing share used by the square.
            const Range inv_gain=row=='3' ? affine(one,one/c2,p.share) :
                sq(one+e*s.t)*affine(one/sq(one-e),
                    one/sq(one+e*(sign==1?s.h:zero-s.h)),p.share);
            if (!intersect(p.radius,s.radius/inv_gain)) return {};
            if (i==n-1) {
                if (!intersect(a[n].radius,p.radius)) return {};
                a[n].share=p.share;
            } else {
                const Chart<Range> d=square_state(p,sign);
                if (!intersect(a[i+1].radius,d.radius) || !intersect(a[i+1].t,d.t) ||
                    !intersect(a[i+1].h,d.h)) return {};
                a[i+1].share=p.share;
                if (row=='3' && i>0 && tail[i-1]!='3') {
                    // T/H comes from the same preceding side pinch as h_out.
                    const Range factor=affine(previous_side_ratio,p.share/previous_side_ratio,
                                              mixing(p.radius));
                    const Range magnitude=tail[i-1]=='1' ? a[i+1].h : zero-a[i+1].h;
                    const Range correlated_trace=magnitude*factor;
                    ++pair_cuts;
                    if (!intersect(a[i+1].t,correlated_trace)) return {};
                    if (!intersect(a[i+1].h,(tail[i-1]=='1' ? a[i+1].t : zero-a[i+1].t)/factor))
                        return {};
                }
                if (row!='3') {
                    const Range ratio=p.t/p.h;
                    previous_side_ratio=affine(ratio,p.share/ratio,mixing(p.radius));
                }
            }
        }
    }
    return Box{e,a[n].radius,a[n].share,a[n-1].t,a[n-1].h};
}

bool tail_check(const Box& box, int origin, const std::string& tail, std::size_t horizon) {
    ++tail_nodes;
    tail_max=std::max(tail_max,tail.size());
    const auto next=contractor(box,origin,tail,false);
    if (!next || centered(*next)>0) return true;
    if (tail.size()>=horizon) return false;
    // The wide tag-0 inlet contains the seed. Its singleton is checked
    // separately when splitting off the positive-length predecessors.
    if (origin==0) {
        const auto bare=contractor(*next,0,tail,true);
        if (bare && centered(*bare)<=0) return false;
    }
    for (const auto& [parent,row] : incoming[origin]) {
        if (!tail_check(*next,parent,row+tail,horizon)) return false;
    }
    return true;
}

bool joint_check(const Box& box, int origin) {
    if (box[1].l<number(4,5).l || box[1].u>number(23,25).u ||
        box[2].l<number(3,10).l || box[2].u>number(2,5).u ||
        box[2].u-box[2].l>number(1,100000).u) return false;
    ++joint_calls;
    return tail_check(box,origin,"3231",tail_horizon);
}
