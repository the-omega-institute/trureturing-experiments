// R518 refinement of the R517 exact Pell block return enclosure.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

using Int = std::int64_t;
using Wide = __int128_t;
constexpr Int Q = 10'000'000'000'000'000;
enum Coordinate { C, R, W, T, H, Size };
constexpr std::array<int,4> equations{W,T,H,C};
constexpr Int c_min = 8'128'804'000'000'000;
constexpr Int c_max = 8'128'990'990'000'000;

struct Interval {
    Int lo = 0, hi = 0;
    Interval() = default;
    Interval(Int low, Int high) : lo(low), hi(high) {}
    bool empty() const { return lo > hi; }
    bool zero() const { return lo == 0 && hi == 0; }
    bool contains_zero() const { return lo <= 0 && hi >= 0; }
    Int width() const { return hi-lo; }
};

Interval point(Int x) { return {x,x}; }
Interval operator+(Interval a, Interval b) { return {a.lo+b.lo,a.hi+b.hi}; }
Interval operator-(Interval a) { return {-a.hi,-a.lo}; }
Interval operator-(Interval a, Interval b) { return a + (-b); }
Interval intersect(Interval a, Interval b) { return {std::max(a.lo,b.lo),std::min(a.hi,b.hi)}; }

template<bool upper> Int round(Wide n, Wide d) {
    assert(d > 0);
#ifdef REFERENCE_INTERVALS
    const Wide magnitude = n < 0 ? -n : n;
    const Wide floor = magnitude/d;
    const Wide ceil = floor+(magnitude%d != 0);
    const Wide result = n < 0 ? (upper ? -floor : -ceil) : (upper ? ceil : floor);
#else
    const Wide quotient = n/d;
    const Wide result = quotient + (n%d != 0 ? (upper ? (n>0) : -(n<0)) : 0);
#endif
    assert(result >= std::numeric_limits<Int>::min() && result <= std::numeric_limits<Int>::max());
    return static_cast<Int>(result);
}

Interval operator*(Interval a, Interval b) {
#ifdef REFERENCE_INTERVALS
    const std::array<Wide,4> products{
        Wide(a.lo)*b.lo, Wide(a.lo)*b.hi, Wide(a.hi)*b.lo, Wide(a.hi)*b.hi
    };
    const auto [lo,hi] = std::minmax_element(products.begin(),products.end());
    return {round<false>(*lo,Q),round<true>(*hi,Q)};
#else
    if (a.zero() || b.zero()) return {};
    Wide low, high;
    if (a.lo >= 0) {
        low = Wide(b.lo < 0 ? a.hi : a.lo)*b.lo;
        high = Wide(b.hi < 0 ? a.lo : a.hi)*b.hi;
    } else if (a.hi <= 0) {
        low = Wide(b.hi < 0 ? a.hi : a.lo)*b.hi;
        high = Wide(b.lo < 0 ? a.lo : a.hi)*b.lo;
    } else if (b.lo >= 0) {
        low = Wide(a.lo)*b.hi;
        high = Wide(a.hi)*b.hi;
    } else if (b.hi <= 0) {
        low = Wide(a.hi)*b.lo;
        high = Wide(a.lo)*b.lo;
    } else {
        low = std::min(Wide(a.lo)*b.hi,Wide(a.hi)*b.lo);
        high = std::max(Wide(a.lo)*b.lo,Wide(a.hi)*b.hi);
    }
    return {round<false>(low,Q),round<true>(high,Q)};
#endif
}

Interval operator/(Interval a, Interval b) {
    if (b.hi < 0) return (-a)/(-b);
    assert(b.lo > 0);
    return {round<false>(Wide(a.lo)*Q,a.lo < 0 ? b.lo : b.hi),
            round<true>(Wide(a.hi)*Q,a.hi > 0 ? b.lo : b.hi)};
}
Interval sq(Interval a) {
    const Wide left = Wide(a.lo)*a.lo, right = Wide(a.hi)*a.hi;
    return {a.contains_zero() ? 0 : round<false>(std::min(left,right),Q),
            round<true>(std::max(left,right),Q)};
}
Interval scale(Int k, Interval a) {
    assert(k >= 0);
    return {k*a.lo,k*a.hi};
}

using Box = std::array<Interval,Size>;
struct Jet {
    Interval value;
    Box derivative{};
};

Jet operator+(Jet a, const Jet& b) {
    a.value = a.value+b.value;
    for (int i = 0; i < Size; ++i) a.derivative[i] = a.derivative[i]+b.derivative[i];
    return a;
}
Jet operator-(Jet a) {
    a.value = -a.value;
    for (auto& derivative : a.derivative) derivative = -derivative;
    return a;
}
Jet operator-(Jet a, const Jet& b) { return a+(-b); }
Jet operator*(const Jet& a, const Jet& b) {
    Jet result{a.value*b.value};
    for (int i = 0; i < Size; ++i)
        result.derivative[i] = a.derivative[i]*b.value+a.value*b.derivative[i];
    return result;
}
Jet operator/(const Jet& a, const Jet& b) {
    Jet result{a.value/b.value};
    const Interval inverse = point(Q)/b.value;
    for (int i = 0; i < Size; ++i)
        result.derivative[i] = (a.derivative[i]-result.value*b.derivative[i])*inverse;
    return result;
}
Jet sq(const Jet& a) {
    Jet result{sq(a.value)};
    const Interval twice = scale(2,a.value);
    for (int i = 0; i < Size; ++i) result.derivative[i] = twice*a.derivative[i];
    return result;
}
Jet scale(Int k, Jet a) {
    a.value = scale(k,a.value);
    for (auto& derivative : a.derivative) derivative = scale(k,derivative);
    return a;
}

using Word = std::array<int,26>;
template<class Number> std::array<Number,Size> residuals(
        const Word& word, const std::array<Number,Size>& x) {
    const Number one{point(Q)};
    const auto c = x[C];
    const auto e = (one-c)/(one+c);
    const auto side_base = one-e;
    auto r = x[R], w = x[W], t = x[T], h = x[H];
    auto multiplier = one;
    for (const int row : word) {
        const auto rr = sq(r);
        const auto p = rr/(one+rr);
        auto a = one, d = c, j = t, g = h, ratio = c;
        if (row != 0) {
            const auto signed_h = row > 0 ? h : -h;
            const auto denominator = one+e*t;
            const auto numerator = one+e*signed_h;
            a = side_base/denominator;
            d = numerator/denominator;
            j = (e+t)/denominator;
            g = (e+signed_h)/numerator;
            ratio = numerator/side_base;
        }
        const auto v_gain = p*sq(d);
        const auto z = w*(sq(a)+p*(sq(d)-sq(a)));
        const auto denominator = one+z;
        t = (sq(j)+sq(g)*w*v_gain)/denominator;
        h = j*g;
        // The identity keeps the forward radius naturally bounded near one.
        w = one-sq((one-z)/denominator);
        multiplier = multiplier*ratio;
        r = x[R]*multiplier;
    }
    return {multiplier-one,{},w-x[W],t-x[T],h-x[H]};
}

struct Decision {
    const char* reason = nullptr;
    Int margin = 0;
};

Decision score(const Box& box) {
    const auto r = box[R];
    const Int nearest = std::clamp(Q,r.lo,r.hi);
    const auto ratio = point(nearest);
    const Int angle = (sq(point(Q)+ratio)/(point(Q)+sq(ratio))).hi;
    const auto upper = scale(25,point(box[W].hi)*point(angle))
                     - scale(49,sq(point(Q+box[T].lo)));
    if (upper.hi < 0) return {"score",-upper.hi};
    return {};
}

void check_closed_boundaries() {
    const Box equality{point(c_min),point(Q),point(49*Q/50),point(0),point(0)};
    assert(!score(equality).reason);
    auto below = equality;
    below[W] = point(equality[W].lo-1);
    assert(score(below).margin == 50);
    const auto midpoint = intersect({0,Q},{Q,2*Q});
    assert(midpoint.lo == Q && midpoint.hi == Q);
    assert((point(Q)-point(Q)).contains_zero());
}

struct Centered {
    Box center, value;
    std::array<Jet,Size> jacobian;
};

Centered linearize(const Word& word, const Box& box) {
    Centered model;
    std::array<Jet,Size> variables;
    for (int i = 0; i < Size; ++i) {
        model.center[i] = point(box[i].lo+box[i].width()/2);
        variables[i].value = box[i];
        variables[i].derivative[i] = point(Q);
    }
    model.value = residuals(word,model.center);
    model.jacobian = residuals(word,variables);
    return model;
}

Decision contract(const Centered& model, Box& box) {
    Box delta;
    for (int i = 0; i < Size; ++i) delta[i] = box[i]-model.center[i];
    for (int pass = 0; pass < 5; ++pass) {
        bool changed = false;
        for (const int equation : equations) {
            const auto& jac = model.jacobian[equation];
            Interval value = model.value[equation];
            for (int i = 0; i < Size; ++i) value = value+jac.derivative[i]*delta[i];
            value = intersect(value,jac.value);
            if (!value.contains_zero())
                return {"return",std::max(value.lo,-value.hi)};

            // Solve each scalar equation for its own coordinate, plus R when
            // the derivative with respect to R is separated from zero.
            for (const int axis : {equation,int(R)}) {
                const Interval diagonal = jac.derivative[axis];
                if (diagonal.contains_zero()) continue;
                Interval rest = model.value[equation];
                for (int i = 0; i < Size; ++i)
                    if (i != axis) rest = rest+jac.derivative[i]*delta[i];
                const Interval allowed = intersect(delta[axis],(-rest)/diagonal);
                if (allowed.empty()) return {"contraction",allowed.lo-allowed.hi};
                changed |= delta[axis].width() != allowed.width();
                delta[axis] = allowed;
            }
        }
        if (!changed) break;
    }
    for (int i = 0; i < Size; ++i) box[i] = delta[i]+model.center[i];
    return score(box);
}

Word parse_word(const std::string& word) {
    assert(word.size() == 26 && word.substr(23) == "132");
    Word rows;
    char previous = '2';
    int sides = 0;
    for (int i = 0; i < 26; ++i) {
        const char row = word[i];
        if (row == '3') {
            rows[i] = 0;
        } else {
            assert(row == '1' || row == '2');
            ++sides;
            rows[i] = row == previous ? 1 : -1;
            previous = row;
        }
    }
    assert(sides == 17);
    return rows;
}

constexpr Int lift = Q/1'000'000'000'000;
constexpr int depth_limit = 4;

void write_box(std::ostream& out, const Box& box) {
    for (const auto x : box) out << '\t' << x.lo << '\t' << x.hi;
}

// At fixed R, certify a zero of the four remaining equations by a
// strict self-map with a nonsingular diagonal preconditioner.
bool witness(const Word& word, const Box& leaf, Box& domain,
             Int& image_margin, Int& score_margin) {
    auto fixed = leaf;
    const auto ratio = leaf[R];
    fixed[R] = point(ratio.lo + ratio.width()/2);
    auto narrow = fixed;
    for (int pass = 0; pass < 3; ++pass)
        if (contract(linearize(word,narrow),narrow).reason) return false;

    const auto ratio_squared = sq(fixed[R]);
    const auto p = ratio_squared/(point(Q)+ratio_squared);
    const auto angle = sq(point(Q)+fixed[R])/(point(Q)+ratio_squared);
    for (const Int factor : {1, 4, 16, 64}) {
        domain = narrow;
        for (const int axis : equations) {
            const Int padding = factor*(narrow[axis].width()+128);
            domain[axis] = intersect(fixed[axis],
                                    narrow[axis]+Interval{-padding,padding});
        }
        const auto lower = scale(25,domain[W]*angle)
                         - scale(49,sq(point(Q)+domain[T]));
        const auto cone = sq(domain[T])-sq(domain[H])*domain[W]*p;
        if (lower.lo <= 0 || cone.lo <= 0) continue;
        const auto model = linearize(word,domain);
        image_margin = std::numeric_limits<Int>::max();
        for (const int equation : equations) {
            const auto& row = model.jacobian[equation].derivative;
            const auto diagonal = row[equation];
            if (diagonal.contains_zero()) {
                image_margin = 0;
                break;
            }
            const Int pivot = diagonal.lo + diagonal.width()/2;
            const auto preconditioner = point(
                pivot > 0 ? round<false>(Wide(Q)*Q,pivot)
                          : -round<false>(Wide(Q)*Q,-Wide(pivot)));
            assert(!preconditioner.zero());
            Interval image = model.center[equation]
                           - preconditioner*model.value[equation];
            for (const int axis : equations) {
                const auto identity = point(axis == equation ? Q : 0);
                image = image + (identity-preconditioner*row[axis])
                              * (domain[axis]-model.center[axis]);
            }
            image_margin = std::min({image_margin,
                image.lo-domain[equation].lo, domain[equation].hi-image.hi});
        }
        if (image_margin > 0) {
            score_margin = lower.lo;
            return true;
        }
    }
    return false;
}

void find_witnesses() {
    int ordinal, inherited, node, last_witness = -1;
    std::string word;
    Box leaf, domain;
    while (std::cin >> ordinal >> inherited >> node >> word) {
        for (auto& axis : leaf) {
            std::cin >> axis.lo >> axis.hi;
            assert(std::cin && !axis.empty());
        }
        if (ordinal == last_witness) continue;
        Int image_margin, score_margin;
        if (witness(parse_word(word),leaf,domain,image_margin,score_margin)) {
            last_witness = ordinal;
            std::cout << ordinal << '\t' << inherited << '\t' << node
                      << '\t' << image_margin << '\t' << score_margin;
            write_box(std::cout,domain);
            std::cout << '\n';
        }
    }
    assert(std::cin.eof());
}

struct Search {
    std::ostream& tree;
    std::ostream& survivors;
    std::int64_t strict = 0, open = 0, splits = 0, linearizations = 0;

    void visit(int ordinal, int inherited, const Word& word, Box box, int node, int depth) {
        tree << ordinal << '\t' << inherited << '\t' << node;
        auto failure = score(box);
        for (int pass = 0; !failure.reason && pass < 3; ++pass) {
            const auto before = box[R].width();
            ++linearizations;
            failure = contract(linearize(word,box),box);
            if (box[R].width() == before && pass >= 1) break;
        }
        if (failure.reason) {
            assert(failure.margin > 0);
            ++strict;
            tree << '\t' << failure.reason << '\t' << failure.margin << '\n';
            return;
        }
        const auto ratio = box[R];
        if (depth == depth_limit || ratio.width() < 2) {
            ++open;
            tree << "\topen";
            write_box(tree,box);
            tree << '\n';
            survivors << ordinal << '\t' << inherited << '\t' << node;
            write_box(survivors,box);
            survivors << '\n';
            return;
        }
        const auto midpoint = ratio.lo + ratio.width()/2;
        ++splits;
        tree << "\tsplit\t" << midpoint;
        write_box(tree,box);
        tree << '\n';
        box[R].hi = midpoint;
        visit(ordinal,inherited,word,box,2*node,depth+1);
        box[R] = {midpoint,ratio.hi};
        visit(ordinal,inherited,word,box,2*node+1,depth+1);
    }
};

int main(int argc, char** argv) {
    assert(argc == 2);
    check_closed_boundaries();
    const std::string output = argv[1];
    if (output == "--witness") {
        find_witnesses();
        return 0;
    }
    std::ofstream tree(output+"/tree.tsv"), survivors(output+"/boxes.tsv");
    Search search{tree,survivors};
    assert(tree && survivors);
    std::string line, label;
    Word word;
    int ordinal, inherited, previous_ordinal = -1, previous_id = 0;
    int phases = 0, boxes = 0;
    while (std::getline(std::cin,line)) {
        std::istringstream row(line);
        row >> ordinal >> inherited >> label;
        Box box;
        for (auto& axis : box) {
            row >> axis.lo >> axis.hi;
            assert(row && !axis.empty());
            axis = scale(lift,axis);
        }
        assert(row.eof() && ordinal >= previous_ordinal);
        if (ordinal != previous_ordinal) {
            ++phases;
            word = parse_word(label);
            previous_ordinal = ordinal;
            previous_id = 0;
        }
        assert(inherited == ++previous_id);
        assert(box[C].lo >= c_min && box[C].hi <= c_max);
        assert(box[R].lo > 0 && box[W].lo > 0 && box[W].hi <= Q);
        assert(box[T].lo >= 0 && box[T].hi < Q && box[H].lo >= 0 && box[H].hi < Q);
        ++boxes;
        search.visit(ordinal,inherited,word,box,1,0);
    }
    assert(phases == 40 && boxes == 11872 && boxes+search.splits == search.strict+search.open);
    tree.close();
    survivors.close();
    assert(tree && survivors);
    std::cout << "{\"scale\":" << Q << ",\"retention\":[" << c_min << ',' << c_max
              << "],\"depth_limit\":" << depth_limit
              << ",\"input_phases\":" << phases << ",\"input_boxes\":" << boxes
              << ",\"splits\":" << search.splits << ",\"open_leaves\":" << search.open
              << ",\"strict_leaves\":" << search.strict
              << ",\"linearizations\":" << search.linearizations << "}\n";
    return 0;
}
