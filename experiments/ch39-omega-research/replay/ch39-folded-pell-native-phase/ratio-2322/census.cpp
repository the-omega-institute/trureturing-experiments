#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <string>

#ifdef NDEBUG
#error The audit requires assertions.
#endif

using Int = std::int64_t;
using Wide = __int128_t;
constexpr Int grid = Int{1} << 56;

Int checked(Wide n) {
    assert(n >= -Wide{std::numeric_limits<Int>::max()});
    assert(n <= std::numeric_limits<Int>::max());
    return static_cast<Int>(n);
}

Int down(Wide numerator, Int denominator) {
    assert(denominator > 0);
    return checked(numerator / denominator - (numerator % denominator < 0));
}

Int up(Wide numerator, Int denominator) {
    return -down(-numerator, denominator);
}

struct Box {
    Int lo, hi;
};

constexpr Box one{grid, grid};
constexpr Box zero{0, 0};

Box operator+(Box a, Box b) {
    return {checked(Wide{a.lo} + b.lo), checked(Wide{a.hi} + b.hi)};
}

Box operator-(Box a) {
    return {-a.hi, -a.lo};
}

Box operator-(Box a, Box b) {
    return a + -b;
}

Box operator*(Box a, Box b) {
    auto [lo, hi] = std::minmax({
        Wide{a.lo} * b.lo, Wide{a.lo} * b.hi, Wide{a.hi} * b.lo, Wide{a.hi} * b.hi
    });
    return {down(lo, grid), up(hi, grid)};
}

Box reciprocal(Box b) {
    assert(b.lo > 0 && b.lo <= b.hi);
    return {down(Wide{grid} * grid, b.hi), up(Wide{grid} * grid, b.lo)};
}

Box square(Box a) {
    Wide x = Wide{a.lo} * a.lo;
    Wide y = Wide{a.hi} * a.hi;
    Wide minimum = a.lo <= 0 && a.hi >= 0 ? 0 : std::min(x, y);
    return {down(minimum, grid), up(std::max(x, y), grid)};
}

Box probability_at(Int r) {
    assert(r > 0);
    const Box point{r, r};
    if (r > grid)
        return reciprocal(one + square(reciprocal(point)));
    const Box q = square(point);
    return q * reciprocal(one + q);
}

struct State {
    Box r, s, t, h;
};

struct Chart {
    Box c, e;
    Box keep_side = one - e;
    Box side_scale = reciprocal(keep_side);
    Box c_squared = square(c);

    State step(State state, char row) const {
        const auto [r, s, t, h] = state;
        const Box p{probability_at(r.lo).lo, probability_at(r.hi).hi};
        const Box mass = one - s;
        Box a_squared = one, d_squared = c_squared, j = t, g = h, gain = c;
        if (row != '3') {
            const Box oriented_h = row == '1' ? h : -h;
            const Box factor = one + e * oriented_h;
            const Box normalize = reciprocal(one + e * t);
            a_squared = square(keep_side * normalize);
            d_squared = square(factor * normalize);
            j = (e + t) * normalize;
            g = (e + oriented_h) * reciprocal(factor);
            gain = factor * side_scale;
        }
        const Box y = mass * p * d_squared;
        const Box z = mass * (one - p) * a_squared + y;
        const Box normalizer = reciprocal(one + z);
        const Box product = j * g;
        return {r * gain, square((one - z) * normalizer),
                (square(j) + square(g) * y) * normalizer, row == '2' ? -product : product};
    }
};

constexpr int centers = 17;
constexpr int sides = 33;
using Edges = std::array<std::array<int, 3>, 16>;

struct Boundary {
    std::int64_t count = 0;
    Int minimum_gap = std::numeric_limits<Int>::max();
    std::string example;

    void observe(Int gap, const std::string& prefix) {
        ++count;
        if (gap < minimum_gap || (gap == minimum_gap && prefix < example)) {
            minimum_gap = gap;
            example = prefix;
        }
    }
};

struct Census {
    const Chart& chart;
    const Edges& edges;
    const Box window;
    const Box inlet;
    const std::string suffix;
    const std::string exchange;
    const int z;
    const int u;
    std::set<std::string> contexts;
    std::array<std::int64_t, 16> cut_tags{};
    std::array<Boundary, 3> signed_counts{};
    std::array<std::int64_t, 3> inlet_counts{};
    std::int64_t old_count = 0;

    void classify(const std::string& prefix) {
        assert(prefix.size() == 50);
        assert(std::count(prefix.begin(), prefix.end(), '3') == centers);
        int adjacent = 0, equal = 0;
        int tag = 0;
        for (std::size_t index = 0; index < prefix.size(); ++index) {
            const char row = prefix[index];
            assert(row >= '1' && row <= '3');
            tag = edges[tag][row - '1'];
            if (index > 0 && row != '3' && prefix[index - 1] != '3') {
                ++adjacent;
                equal += row == prefix[index - 1];
            }
        }
        assert(adjacent == z && equal == u);
        if (prefix.compare(48, 2, "33") == 0) {
            ++old_count;
            return;
        }

        ++cut_tags[tag];
        contexts.insert(prefix.substr(47));
        int terminal = tag, reflected_terminal = tag;
        State state{{3 * grid / 4, 3 * grid / 4}, zero, zero, zero};
        for (char row : prefix)
            state = chart.step(state, row);
        if (state.r.hi < inlet.lo)
            ++inlet_counts[0];
        else if (state.r.lo > inlet.hi)
            ++inlet_counts[1];
        else {
            // Inside even after moving both outward inlet bounds inward by one unit.
            assert(state.r.lo > inlet.lo && state.r.hi < inlet.hi);
            ++inlet_counts[2];
        }
        for (std::size_t i = 0; i < suffix.size(); ++i) {
            terminal = edges[terminal][suffix[i] - '1'];
            reflected_terminal = edges[reflected_terminal][exchange[i] - '1'];
            state = chart.step(state, suffix[i]);
        }
        assert(terminal == 4 && reflected_terminal == 14);
        if (state.r.hi < window.lo)
            signed_counts[0].observe(window.lo - state.r.hi, prefix);
        else if (state.r.lo > window.hi)
            signed_counts[1].observe(state.r.lo - window.hi, prefix);
        else
            signed_counts[2].observe(0, prefix);
    }

    void enumerate() {
        // Internal gaps are indexed by the side letter that follows them.
        const int positive_count = sides - 1 - z;
        const int unequal_zero_count = z - u;
        assert(0 <= positive_count && positive_count <= 2);
        assert(0 <= unequal_zero_count && unequal_zero_count <= 1);
        std::array<int, sides> gaps{};
        const auto place_positive = [&](auto&& self, int remaining, int next, int used) -> void {
            if (remaining > 0) {
                for (int index = next; index <= sides - remaining; ++index) {
                    for (int count = 1; count <= centers - used - remaining + 1; ++count) {
                        gaps[index] = count;
                        self(self, remaining - 1, index + 1, used + count);
                    }
                    gaps[index] = 0;
                }
                return;
            }
            const int first_unequal = unequal_zero_count ? 1 : 0;
            const int last_unequal = unequal_zero_count ? sides - 1 : 0;
            for (int unequal = first_unequal; unequal <= last_unequal; ++unequal) {
                if (gaps[unequal] != 0)
                    continue;
                for (int signs = 0; signs < (2 << positive_count); ++signs) {
                    std::string middle(1, (signs & 1) ? '2' : '1');
                    char side = middle.back();
                    int sign_index = 1;
                    for (int index = 1; index < sides; ++index) {
                        if (gaps[index] > 0)
                            side = ((signs >> sign_index++) & 1) ? '2' : '1';
                        else if (index == unequal)
                            side = side == '1' ? '2' : '1';
                        middle.append(gaps[index], '3');
                        middle.push_back(side);
                    }
                    for (int leading = 0; leading <= centers - used; ++leading) {
                        const int trailing = centers - used - leading;
                        classify(std::string(leading, '3') + middle + std::string(trailing, '3'));
                    }
                }
            }
        };
        place_positive(place_positive, positive_count, 1, 0);
    }
};

int main() {
    Box c{}, e{}, window{}, inlet{};
    std::string suffix, exchange;
    assert(std::cin >> c.lo >> c.hi >> e.lo >> e.hi
                    >> window.lo >> window.hi >> inlet.lo >> inlet.hi >> suffix >> exchange);
    const Chart chart{c, e};
    assert(suffix.size() == 74 && std::count(suffix.begin(), suffix.end(), '3') == 25);
    assert(suffix.find_first_not_of("123") == std::string::npos && exchange.size() == 74);
    for (std::size_t i = 0; i < suffix.size(); ++i)
        assert(exchange[i] == (suffix[i] == '3' ? '3' : '1' + '2' - suffix[i]));
    Edges edges{};
    for (auto& row : edges)
        for (int& end : row)
            assert((std::cin >> end) && 0 <= end && end < 16);

    for (const auto [z, u] : std::array<std::array<int, 2>, 3>{{{30, 30}, {31, 31}, {32, 31}}}) {
        Census census{chart, edges, window, inlet, suffix, exchange, z, u, {}};
        census.enumerate();
        std::cout << z << ' ' << u << ' ' << census.old_count << '\n';
        for (const auto& count : census.signed_counts)
            std::cout << count.count << ' ' << (count.count ? count.minimum_gap : 0)
                      << ' ' << (count.count ? count.example : "-") << '\n';
        for (const auto count : census.cut_tags)
            std::cout << count << ' ';
        std::cout << '\n';
        for (const auto& context : census.contexts)
            std::cout << context << ' ';
        std::cout << '\n';
        for (const auto count : census.inlet_counts)
            std::cout << count << ' ';
        std::cout << '\n';
    }
}
