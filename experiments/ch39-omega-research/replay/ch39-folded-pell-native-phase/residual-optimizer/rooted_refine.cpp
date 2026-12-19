// Outward chart operations adapted from the R578 independent audit.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <array>
#include <string>

using I64 = std::int64_t;
using I128 = __int128_t;
constexpr I64 scale = I64{1} << 58;

struct Interval {
    I64 lo, hi;

    Interval(int integer = 0) : Interval(I128(integer) * scale, I128(integer) * scale) {}
    Interval(I128 lower, I128 upper) {
        assert(lower <= upper && lower >= std::numeric_limits<I64>::min() &&
               upper <= std::numeric_limits<I64>::max());
        lo = static_cast<I64>(lower);
        hi = static_cast<I64>(upper);
    }
};

I128 floor_div(I128 n, I64 d) {
    assert(d > 0);
    return n / d - (n % d < 0);
}

I128 ceil_div(I128 n, I64 d) {
    return -floor_div(-n, d);
}

Interval operator+(Interval a, Interval b) {
    return {I128(a.lo) + b.lo, I128(a.hi) + b.hi};
}

Interval operator-(Interval a, Interval b) {
    return {I128(a.lo) - b.hi, I128(a.hi) - b.lo};
}

Interval operator*(Interval a, Interval b) {
    const auto [lo, hi] = std::minmax({I128(a.lo)*b.lo, I128(a.lo)*b.hi,
                                       I128(a.hi)*b.lo, I128(a.hi)*b.hi});
    return {floor_div(lo, scale), ceil_div(hi, scale)};
}

Interval operator/(Interval a, Interval b) {
    assert(b.lo > 0);
    return {floor_div(I128(a.lo)*scale, a.lo < 0 ? b.lo : b.hi),
            ceil_div(I128(a.hi)*scale, a.hi < 0 ? b.hi : b.lo)};
}

Interval square(Interval a) {
    const auto [lo, hi] = std::minmax({I128(a.lo)*a.lo, I128(a.hi)*a.hi});
    return {a.lo <= 0 && a.hi >= 0 ? 0 : floor_div(lo, scale), ceil_div(hi, scale)};
}

// The extrema in the two mixture inputs occur at matching endpoints.
// For each such pair the expression is affine in its weight.
Interval mix(Interval a, Interval b, Interval p) {
    assert(p.lo >= 0 && p.hi <= scale);
    const auto lower = [&](I64 w) { return I128(scale-w)*a.lo + I128(w)*b.lo; };
    const auto upper = [&](I64 w) { return I128(scale-w)*a.hi + I128(w)*b.hi; };
    return {floor_div(std::min(lower(p.lo), lower(p.hi)), scale),
            ceil_div(std::max(upper(p.lo), upper(p.hi)), scale)};
}

struct Chart {
    Interval ratio, residual_squared, t, h;
};

Interval restrict_to(Interval x, Interval invariant) {
    return {std::max(x.lo, invariant.lo), std::min(x.hi, invariant.hi)};
}

Chart step(Chart x, char row, Interval c, Interval e) {
    const Interval ratio_squared = square(x.ratio);
    const Interval weight = 1 - 1 / (1 + ratio_squared);
    Interval gain = c;
    Interval a = 1, d = c, j = x.t, g = x.h;
    if (row != '3') {
        assert(row == '1' || row == '2');
        const Interval signed_h = row == '1' ? x.h : 0 - x.h;
        const Interval normalizer = 1 + e*x.t;
        const Interval factor = 1 + e*signed_h;
        const Interval attenuation = 1 - e;
        a = attenuation / normalizer;
        d = factor / normalizer;
        j = (e + x.t) / normalizer;
        g = (e + signed_h) / factor;
        gain = factor / attenuation;
    }
    const Interval d_squared = square(d);
    const Interval mass = 1 - x.residual_squared;
    const Interval y = mass * weight * d_squared;
    const Interval z = mass * mix(square(a), d_squared, weight);
    const Interval den = 1 + z;
    const Interval next_h = j*g;
    const auto box_bound = ceil_div(I128(137)*scale, 10000);
    return {x.ratio*gain, restrict_to(square(2 / den - 1), {0, scale/16}),
            restrict_to((square(j) + square(g)*y) / den, {0, box_bound}),
            restrict_to(row == '2' ? 0 - next_h : next_h, {-box_bound, box_bound})};
}

Interval squared_score(Chart x) {
    const Interval bell = (8 - 4*square(x.ratio-1)/(1+square(x.ratio))) *
                          (1-x.residual_squared)/square(1+x.t);
    // The extra branch has square at most 4.
    return {bell.lo, std::max(bell.hi, 4*scale)};
}

Interval hull(Interval a, Interval b) {
    return {std::min(a.lo, b.lo), std::max(a.hi, b.hi)};
}

Chart hull(Chart a, Chart b) {
    return {hull(a.ratio, b.ratio), hull(a.residual_squared, b.residual_squared),
            hull(a.t, b.t), hull(a.h, b.h)};
}

struct Side {
    I64 ratio_edge, score_upper = 0;
    unsigned routes = 0, blocks = 0;
};

struct Refinement {
    const Interval c, e;
    const I64 left, right, threshold;
    const std::string ending;
    std::array<std::array<Chart, 16>, 16> layers{};
    Side below{0};
    Side above{std::numeric_limits<I64>::max()};

    Refinement(Interval retention, Interval eta_fraction, I64 l, I64 r, I64 h, std::string tail)
        : c(retention), e(eta_fraction), left(l), right(r), threshold(h), ending(tail) {
        layers[0][0] = {{3*scale/4, 3*scale/4}, 0, 0, 0};
        for (unsigned n = 0; n < 15; ++n) {
            for (unsigned k = 0; k <= n+1; ++k) {
                if (k <= n) {
                    layers[n+1][k] = hull(step(layers[n][k], '1', c, e),
                                          step(layers[n][k], '2', c, e));
                }
                if (k > 0) {
                    const Chart central = step(layers[n][k-1], '3', c, e);
                    layers[n+1][k] = k <= n ? hull(layers[n+1][k], central) : central;
                }
            }
        }
    }

    void visit(unsigned length, unsigned k, const std::string& fixed) {
        Chart state = layers[length][k];
        for (char row : fixed) {
            state = step(state, row, c, e);
        }
        for (char row : ending) {
            state = step(state, row, c, e);
        }
        const auto H = squared_score(state);
        if (H.hi < threshold && (state.ratio.hi < left || state.ratio.lo > right)) {
            const bool is_below = state.ratio.hi < left;
            Side& side = is_below ? below : above;
            side.ratio_edge = is_below ? std::max(side.ratio_edge, state.ratio.hi)
                                       : std::min(side.ratio_edge, state.ratio.lo);
            side.score_upper = std::max(side.score_upper, H.hi);
            unsigned binomial = 1;
            for (unsigned j = 1; j <= k; ++j) {
                binomial = binomial * (length + 1 - j) / j;
            }
            side.routes += binomial * (1U << (length-k));
            ++side.blocks;
            return;
        }

        assert(length > 0);
        if (k < length) {
            visit(length-1, k, '1' + fixed);
            visit(length-1, k, '2' + fixed);
        }
        if (k > 0) {
            visit(length-1, k-1, '3' + fixed);
        }
    }
};

int main() {
    I64 c_lo, c_hi, e_lo, e_hi, left, right, threshold;
    unsigned length, k;
    std::string ending;
    if (!(std::cin >> c_lo >> c_hi >> e_lo >> e_hi >> left >> right >> threshold
                   >> length >> k >> ending) || k > length || length > 15) {
        return 1;
    }
    Refinement cut({c_lo, c_hi}, {e_lo, e_hi}, left, right, threshold, ending);
    cut.visit(length, k, "");
    for (const auto& side : {cut.below, cut.above}) {
        std::cout << side.ratio_edge << ' ' << side.score_upper << ' '
                  << side.routes << ' ' << side.blocks << '\n';
    }
}
