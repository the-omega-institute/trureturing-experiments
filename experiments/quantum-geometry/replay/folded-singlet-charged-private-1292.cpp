// Fixed six-bin cores for the R108 private and R109 deterministic certificates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

#ifdef NDEBUG
#error "Run the certificate with assertions enabled."
#endif

namespace {
using Wide = std::uint64_t;
using Signed = std::int64_t;
using Law = std::array<Wide, 6>;
using Children = std::array<Signed, 6>;

constexpr Wide unit = 1'000'000'000'000ULL, denominator = 1000;
constexpr int budget = 1 << 30, cap = 1292, passes = 13;
constexpr int private_root = Wide(budget) * 1242714149 / 125000000000ULL;
constexpr Wide tail_denominator = 50 * 50 * 50 * 50, tail_minimum = 9 * 9 * 9 * 9;
constexpr int deterministic_root = private_root * (tail_denominator - tail_minimum)
                                   / tail_denominator;
static_assert(unit <= (std::numeric_limits<Wide>::max() - denominator + 1) / denominator);

// Selected Y+, selected Y-, selected X, joint-herald erasure,
// other-spin return, nonjoint-herald erasure. Weights are over 1000.
constexpr std::array<Law, 6> null_laws{{
    {0, 0, 0, 640, 0, 360}, {0, 0, 0, 320, 320, 360},
    {0, 160, 160, 320, 0, 360}, {0, 160, 160, 0, 320, 360},
    {80, 80, 160, 320, 0, 360}, {80, 80, 160, 0, 320, 360}
}};
constexpr std::array<Law, 6> signal_laws{{
    {70, 30, 100, 120, 320, 360}, {100, 0, 100, 120, 320, 360},
    {120, 40, 160, 120, 200, 360}, {160, 0, 160, 120, 200, 360},
    {120, 40, 160, 0, 320, 360}, {160, 0, 160, 0, 320, 360}
}};

struct Cell {
    int index, shift, remainder;
};

template <int depth>
Cell lower_half(int x) {
    constexpr int core = 1 << depth;
    if (x < 2 * core) {
        return {x, 0, 0};
    }
    const int power = std::numeric_limits<unsigned>::digits - 1
                      - __builtin_clz(static_cast<unsigned>(x));
    const int shift = power - depth;
    const int quotient = x >> shift;
    return {shift * core + quotient, shift, x - (quotient << shift)};
}

template <int depth>
class Grid {
    static constexpr int core = 1 << depth, max_width = 1 << (28 - depth);
    static_assert(unit <= (std::numeric_limits<Wide>::max() - max_width + 1) / max_width);

public:
    static constexpr int states = 1 + (30 - depth) * 2 * core;
    std::vector<int> nodes;

    Grid() {
        // The verifier's node list is built directly from the dyadic spacings.
        for (int x = 0; x < 2 * core; ++x) {
            nodes.push_back(x);
        }
        for (int e = depth + 1; e < 29; ++e) {
            for (int x = 1 << e; x < (1 << (e + 1)); x += 1 << (e - depth)) {
                nodes.push_back(x);
            }
        }
        const int mid = static_cast<int>(nodes.size());
        nodes.push_back(budget / 2);
        for (int i = mid - 1; i >= 0; --i) {
            nodes.push_back(budget - nodes[i]);
        }
        assert(nodes.size() == states);
        for (int i = 1; i < states; ++i) {
            const int width = nodes[i] - nodes[i - 1];
            assert(0 < width && width <= max_width && (width & (width - 1)) == 0);
        }
    }

    // The selector finds the cell directly from the leading bit.
    Wide upper(const std::vector<Wide>& values, int x) const {
        Cell cell = lower_half<depth>(std::min(x, budget - x));
        if (x > budget / 2) {
            cell.index = states - 1 - cell.index;
            if (cell.remainder != 0) {
                --cell.index;
                cell.remainder = (1 << cell.shift) - cell.remainder;
            }
        }
        if (cell.remainder == 0) {
            return values[cell.index];
        }
        const Wide width = 1ULL << cell.shift;
        return ((width - cell.remainder) * values[cell.index]
                + cell.remainder * values[cell.index + 1] + width - 1) >> cell.shift;
    }

    // The verifier locates the cell independently and rounds the weighted sum up.
    Wide checked_upper(const std::vector<Wide>& values, int x) const {
        const auto high = std::lower_bound(nodes.begin(), nodes.end(), x);
        assert(high != nodes.end());
        const auto index = high - nodes.begin();
        if (*high == x) {
            return values[index];
        }
        assert(index > 0);
        const int lo = nodes[index - 1], hi = *high;
        return ((hi - x) * values[index - 1] + (x - lo) * values[index] + hi - lo - 1)
               / (hi - lo);
    }
};

struct Offsets {
    Signed d = 0, h = 0, r = 0, k = 0;
};

Children children(int j, Offsets a) {
    const Signed base = j + 9 * a.k;
    return {base + a.d + a.h - a.r, base - a.d + a.h - a.r,
            base - a.h - a.r, base - a.r, base + a.r, j - 16 * a.k};
}

bool in_budget(Signed child) {
    return 0 <= child && child <= budget;
}

Offsets scaled(Offsets a, int from, int to) {
    if (from == 0) {
        return {};
    }
    return {a.d * to / from, a.h * to / from, a.r * to / from, a.k * to / from};
}

struct Action {
    Offsets offsets;
    Wide loss;
};

template <int depth>
Action choose(const Grid<depth>& grid, const std::vector<Wide>& values, int index,
              Offsets previous, Offsets neighbor) {
    const int j = grid.nodes[index], margin = std::min(j, budget - j);
    Action best{{}, denominator * values[index]};
    if (margin == 0) {
        return best;
    }

    auto try_action = [&](Offsets a) {
        const auto c = children(j, a);
        if (a.d < 0 || a.r < 0 || !std::all_of(c.begin(), c.end(), in_budget)) {
            return;
        }
        const Wide plus = grid.upper(values, c[0]), minus = grid.upper(values, c[1]);
        const Wide x = grid.upper(values, c[2]), erasure = grid.upper(values, c[3]);
        const Wide other = grid.upper(values, c[4]), nonjoint = grid.upper(values, c[5]);
        const Wide low_q = std::max(70 * plus + 30 * minus, 100 * plus)
                           + 100 * x + 120 * erasure + 320 * other;
        const Wide high_q = std::max(120 * plus + 40 * minus, 160 * plus)
                            + 160 * x + std::max(120 * erasure + 200 * other, 320 * other);
        const Wide loss = std::max(low_q, high_q) + 360 * nonjoint;
        // Keep the first action at ties. This order is part of the policy.
        if (loss < best.loss) {
            best = {a, loss};
        }
    };

    try_action(previous);
    const int neighbor_j = grid.nodes[index - 1];
    try_action(scaled(neighbor, std::min(neighbor_j, budget - neighbor_j), margin));
    try_action({margin, 0, 0, 0});
    for (int step = std::max(1, margin / 4), level = 0; step > 0 && level < passes;
         step /= 2, ++level) {
        for (int sweep = 0; sweep < 2; ++sweep) {
            const auto start = best.offsets;
            const Wide old_loss = best.loss;
            for (int d : {-1, 0, 1}) {
                for (int h : {-1, 0, 1}) {
                    for (int r : {-1, 0, 1}) {
                        if (d || h || r) {
                            try_action({start.d + d * step, start.h + h * step,
                                        start.r + r * step, start.k});
                        }
                    }
                }
            }
            const int k_step = std::max(1, step / 12);
            for (int k : {-k_step, k_step}) {
                try_action({start.d, start.h, start.r, start.k + k});
                for (int delta : {-step, step}) {
                    try_action({start.d + delta, start.h, start.r, start.k + k});
                    try_action({start.d, start.h + delta, start.r, start.k + k});
                    try_action({start.d, start.h, start.r + delta, start.k + k});
                }
            }
            if (best.loss == old_loss) {
                break;
            }
        }
    }
    return best;
}

template <int depth>
Wide verify_action(const Grid<depth>& grid, const std::vector<Wide>& values, int j, Action selected) {
    assert(selected.offsets.d >= 0 && selected.offsets.r >= 0);
    const auto c = children(j, selected.offsets);
    assert(std::all_of(c.begin(), c.end(), in_budget));
    for (const Law& law : null_laws) {
        Wide sum = 0;
        for (std::size_t i = 0; i < law.size(); ++i) {
            sum += law[i] * c[i];
        }
        assert(sum <= denominator * j);
    }

    std::array<Wide, 6> interpolated{};
    for (std::size_t i = 0; i < c.size(); ++i) {
        interpolated[i] = grid.checked_upper(values, c[i]);
    }
    Wide worst = 0;
    for (const Law& law : signal_laws) {
        Wide sum = 0;
        for (std::size_t i = 0; i < law.size(); ++i) {
            sum += law[i] * interpolated[i];
        }
        worst = std::max(worst, sum);
    }
    assert(worst == selected.loss);
    return (worst + denominator - 1) / denominator;
}

template <int depth>
int replay(int root, bool emit_actions) {
    for (const auto& laws : {null_laws, signal_laws}) {
        for (const Law& law : laws) {
            Wide sum = 0;
            for (Wide weight : law) {
                sum += weight;
            }
            assert(sum == denominator);
        }
    }
    const Grid<depth> grid;
    constexpr int states = Grid<depth>::states;
    std::vector<Wide> values(states), next(states);
    std::vector<Offsets> actions(states);
    for (int i = 0; i < states; ++i) {
        values[i] = (static_cast<__uint128_t>(budget - grid.nodes[i]) * unit + budget - 1)
                    / budget;
    }
    int checked = 0;
    for (int t = 1; t <= cap; ++t) {
        for (int i = 0; i < states; ++i) {
            // The entry at i is from the preceding layer. Its left neighbor
            // has already been replaced by its action at this layer.
            const auto selected = choose(grid, values, i, actions[i],
                                         i > 0 ? actions[i - 1] : Offsets{});
            actions[i] = selected.offsets;
            next[i] = verify_action(grid, values, grid.nodes[i], selected);
            assert(next[i] <= values[i]);
            if (emit_actions) {
                std::cout << t << ' ' << grid.nodes[i];
                for (Signed child : children(grid.nodes[i], selected.offsets)) {
                    std::cout << ' ' << child;
                }
                std::cout << '\n';
            }
            ++checked;
        }
        values.swap(next);
    }
    if (!emit_actions) {
        std::cout << cap << ' ' << budget << ' ' << states << ' ' << root << ' '
                  << grid.checked_upper(values, root) << ' ' << checked << '\n';
    }
    std::cout.flush();
    return std::cout ? 0 : 1;
}
}  // namespace

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    if (argc == 1) {
        return replay<8>(private_root, false);
    }
    if (argc == 2) {
        const std::string_view option = argv[1];
        if (option == "--actions") {
            return replay<8>(private_root, true);
        }
        if (option == "--deterministic-1296") {
            return replay<9>(deterministic_root, false);
        }
    }
    return 2;
}
