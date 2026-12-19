// Deterministic nine-outcome robust policy with basis-resolved continuations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <limits>
#include <string_view>
#include <vector>
#include <cstdlib>

#ifdef NDEBUG
#error "Run the certificate with assertions enabled."
#endif

namespace {
using Wide = std::uint64_t;
using Signed = std::int64_t;
using Law = std::array<Wide, 6>;
using Children = std::array<Signed, 6>;

constexpr Wide unit = 1'000'000'000'000ULL, denominator = 1000;
constexpr int budget = 1 << 30;
constexpr int private_root = Wide(budget) * 1242714149 / 125000000000ULL;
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

    Cell locate(int x) const {
        Cell cell = lower_half<depth>(std::min(x, budget - x));
        if (x > budget / 2) {
            cell.index = states - 1 - cell.index;
            if (cell.remainder != 0) {
                --cell.index;
                cell.remainder = (1 << cell.shift) - cell.remainder;
            }
        }
        return cell;
    }

    int nearest(int x) const {
        const auto c = locate(x);
        return c.index + ((2 * c.remainder) > (1 << c.shift));
    }

};

struct Offsets {
    Signed d = 0, h = 0, r = 0, k = 0;
};

using Branches = std::array<int,9>;
// Observe the fixed R137 controller without changing catalogue action selection.
constexpr std::array<Branches, 9> r137_dispatch{{
    {8129, 7769, 7969, 7959, 7959, 7962, 7962, 7962, 7963},
    {7763, 7378, 7636, 7624, 7624, 7637, 7637, 7637, 7637},
    {7967, 7642, 7831, 7823, 7822, 7826, 7826, 7827, 7827},
    {7958, 7632, 7822, 7814, 7815, 7819, 7819, 7818, 7817},
    {7958, 7632, 7823, 7815, 7815, 7818, 7818, 7818, 7818},
    {7963, 7638, 7827, 7819, 7819, 7823, 7823, 7821, 7821},
    {7963, 7638, 7827, 7819, 7819, 7823, 7822, 7821, 7822},
    {7963, 7638, 7827, 7819, 7819, 7821, 7821, 7822, 7822},
    {7962, 7636, 7826, 7818, 7818, 7821, 7821, 7822, 7821},
}};
using Exact = __uint128_t;
constexpr Exact fine_unit = Exact(unit) * unit;
static_assert(2000 * fine_unit < ~Exact(0));

struct RiskBounds {
    Exact size_lo, size_hi, miss_lo, miss_hi;
};

void print_exact(std::ostream& out, Exact x) {
    if (x >= 10) print_exact(out, x / 10);
    out << char('0' + x % 10);
}

void print_bounds(std::ostream& out, const RiskBounds& risk) {
    for (const Exact value : {risk.size_lo, risk.size_hi, risk.miss_lo, risk.miss_hi}) {
        out << ' ';
        print_exact(out, value);
    }
    out << '\n';
}

// Inputs share a scale. Output numerators have 2000 times that scale.
// The even-numbered signal rows are the physically attained low-p rows.
RiskBounds fold_risks(const std::vector<RiskBounds>& children, const Branches& edges) {
    constexpr std::array<int, 6> start{0,1,2,3,5,7};
    RiskBounds worst{};
    for (int k = 0; k < 6; ++k) {
        RiskBounds dot{};
        for (int j = 0; j < 6; ++j) {
            const int a = start[j], b = a + (j >= 3);
            const auto& left = children[edges[a]];
            const auto& right = children[edges[b]];
            dot.size_lo += null_laws[k][j] * (left.size_lo + right.size_lo);
            dot.size_hi += null_laws[k][j] * (left.size_hi + right.size_hi);
            dot.miss_hi += signal_laws[k][j] * (left.miss_hi + right.miss_hi);
            if (k % 2 == 0)
                dot.miss_lo += signal_laws[k][j] * (left.miss_lo + right.miss_lo);
        }
        worst.size_lo = std::max(worst.size_lo, dot.size_lo);
        worst.size_hi = std::max(worst.size_hi, dot.size_hi);
        worst.miss_lo = std::max(worst.miss_lo, dot.miss_lo);
        worst.miss_hi = std::max(worst.miss_hi, dot.miss_hi);
    }
    return worst;
}

void export_r137(std::ostream& out, const std::vector<RiskBounds>& fine) {
    std::vector<bool> used(fine.size());
    for (const auto& branch : r137_dispatch) {
        for (int state : branch) {
            assert(0 <= state && static_cast<std::size_t>(state) < fine.size());
            used[state] = true;
        }
    }
    for (std::size_t state = 0; state < fine.size(); ++state) {
        if (used[state]) {
            out << "leaf " << state;
            print_bounds(out, fine[state]);
        }
    }
    std::vector<RiskBounds> children;
    Branches root{};
    for (int i = 0; i < 9; ++i) {
        root[i] = i;
        out << "dispatch " << i;
        for (int state : r137_dispatch[i]) out << ' ' << state;
        out << '\n';
        children.push_back(fold_risks(fine, r137_dispatch[i]));
        out << "child " << i;
        print_bounds(out, children.back());
    }
    out << "root";
    print_bounds(out, fold_risks(children, root));
}

struct Action {
    Offsets offsets;
    Branches indices;
    Wide loss;
};

template<int depth>
std::array<int,2> pair_floor(const Grid<depth>& grid, Signed sum) {
    sum = std::min<Signed>(2LL * budget, sum);
    assert(sum >= 0);
    const auto c = grid.locate(sum / 2);
    const int lo = grid.nodes[c.index];
    const bool split = c.index + 1 < Grid<depth>::states
                       && Signed(lo) + grid.nodes[c.index + 1] <= sum;
    return {c.index, c.index + split};
}

template <int depth>
Action choose(const Grid<depth>& grid, const std::vector<Wide>& values, int index,
              Offsets previous, Offsets neighbor, int passes, int alignment) {
    const int j = grid.nodes[index], margin = std::min(j, budget - j);
    Action best{{}, {index,index,index,index,index,index,index,index,index}, 2000 * values[index]};
    if (margin == 0) {
        return best;
    }
    const int base_width = std::min(grid.nodes[index + 1] - j, j - grid.nodes[index - 1]);
    auto try_action = [&](Offsets a) {
        const Signed base = j + 9 * a.k;
        const Signed p = base + a.d + a.h - a.r, m = base - a.d + a.h - a.r;
        const Signed x = base - a.h - a.r;
        const Signed n_twice = 2LL * j - 32 * a.k;
        if (a.d < 0 || p < 0 || p > budget || m < 0 || m > budget || x < 0 ||
            x > budget || n_twice < 0 || n_twice > 2LL * budget) {
            return;
        }
        const int pi = grid.nearest(p), mi = grid.nearest(m), xi = grid.nearest(x);
        const Wide debit = 160ULL * (Wide(grid.nodes[pi]) + grid.nodes[mi]) + 320ULL * grid.nodes[xi];
        auto evaluate = [&](Signed target) {
            if (target < 0 || target > 2LL * budget) {
                return;
            }
            const auto n = pair_floor(grid,target);
            const Signed remaining = Signed(2000) * j - 360LL * (Signed(grid.nodes[n[0]]) + grid.nodes[n[1]]);
            if (remaining < Signed(debit)) {
                return;
            }
            const Signed other_limit = (remaining - Signed(debit)) / 320;
            const auto o = pair_floor(grid, other_limit);
            const Signed other_budget = Signed(grid.nodes[o[0]]) + grid.nodes[o[1]];
            const auto e = pair_floor(grid, std::min({remaining / 640, other_limit,
                                                     remaining / 320 - other_budget}));
            const Wide plus = 2 * values[pi], minus = 2 * values[mi], selected_x = 2 * values[xi];
            const Wide erasure = values[e[0]] + values[e[1]];
            const Wide other = values[o[0]] + values[o[1]], nonjoint = values[n[0]] + values[n[1]];
            const Wide low = std::max(70 * plus + 30 * minus, 100 * plus)
                             + 100 * selected_x + 120 * erasure + 320 * other;
            const Wide high = std::max(120 * plus + 40 * minus, 160 * plus) + 160 * selected_x
                              + std::max(120 * erasure + 200 * other, 320 * other);
            const Wide loss = std::max(low,high) + 360 * nonjoint;
            if (loss < best.loss) {
                best = {a, {pi,mi,xi,e[0],e[1],o[0],o[1],n[0],n[1]}, loss};
            }
        };
        if (alignment) {
            const Signed align = static_cast<Signed>(alignment) * base_width;
            const Signed phase = 2LL * j % align;
            const Signed remainder = (n_twice - phase + align) % align;
            const Signed down = n_twice - remainder;
            evaluate(down);
            if (remainder) {
                evaluate(down + align);
            }
        }
        evaluate(n_twice);
    };

    try_action(previous);
    const int neighbor_j = grid.nodes[index - 1];
    const int neighbor_margin = std::min(neighbor_j, budget - neighbor_j);
    if (neighbor_margin) {
        try_action({neighbor.d * margin / neighbor_margin, neighbor.h * margin / neighbor_margin,
                    neighbor.r * margin / neighbor_margin, neighbor.k * margin / neighbor_margin});
    }
    try_action({margin, 0, 0, 0});
    try_action({margin / 7, 0, 0, 0});
    try_action({5LL * margin, 0, 5LL * margin, 0});
    try_action({margin * 2LL, -margin, -margin, 0});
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

template<int depth>
void verify(const Grid<depth>& grid, const std::vector<Wide>& values, int index, const Action& a) {
    constexpr std::array<int,6> start{0,1,2,3,5,7};
    for (int child : a.indices) {
        assert(0 <= child && child < Grid<depth>::states);
    }
    Wide max_loss = 0;
    for (const auto& law : null_laws) {
        Wide sum = 0;
        for (int i=0; i<6; ++i) {
            const int b = start[i], c = b + (i>=3);
            sum += law[i] * (Wide(grid.nodes[a.indices[b]]) + grid.nodes[a.indices[c]]);
        }
        assert(sum <= 2000ULL * grid.nodes[index]);
    }
    for (const auto& law : signal_laws) {
        Wide sum = 0;
        for (int i=0; i<6; ++i) {
            const int b = start[i], c = b + (i>=3);
            sum += law[i] * (values[a.indices[b]] + values[a.indices[c]]);
        }
        max_loss = std::max(max_loss, sum);
    }
    assert(max_loss == a.loss);
}

constexpr Wide terminal_denominator = 8000000000ULL;
struct Terminal { Wide size, miss; Branches witness; };
std::vector<Terminal> load_terminal(const char* frontier_path) {
    std::ifstream input(frontier_path);
    assert(input);
    std::vector<Terminal> rows;
    Terminal row;
    while (input >> row.size >> row.miss) {
        assert(row.size <= terminal_denominator && row.miss <= terminal_denominator);
        for (int& child : row.witness) { assert(input >> child); assert(0 <= child && child < 707); }
        assert(rows.empty() || (rows.back().size < row.size && rows.back().miss > row.miss));
        rows.push_back(row);
    }
    assert(input.eof() && rows.size() == 66564);
    assert(rows.front().size == 0 && rows.front().miss == terminal_denominator);
    assert(rows.back().size == terminal_denominator && rows.back().miss == 0);
    return rows;
}

template <int depth>
int replay(int tail, int cap, int passes, int alignment, const char* frontier_path, const char* snapshot_path, const char* r137_path) {
    const Grid<depth> grid;
    constexpr int states = Grid<depth>::states;
    std::vector<Wide> values(states), next(states);
    std::vector<Wide> sizes(states), next_sizes(states);
    constexpr Wide size_floor = (static_cast<__uint128_t>(unit)*1242714149) / 125000000000ULL;
    std::vector<Offsets> actions(states);
    std::vector<RiskBounds> fine, fine_next;
    if (r137_path) {
        fine.resize(states);
        fine_next.resize(states);
    }
    const auto terminal = load_terminal(frontier_path);
    for (int i = 0; i < states; ++i) {
        const Wide bound = terminal_denominator * grid.nodes[i] / budget;
        const auto it = std::upper_bound(terminal.begin(), terminal.end(), bound,
            [](Wide limit, const Terminal& row) { return limit < row.size; });
        const auto& row = *std::prev(it);
        assert(unit % terminal_denominator == 0);
        sizes[i] = row.size * (unit / terminal_denominator);
        values[i] = row.miss * (unit / terminal_denominator);
        if (r137_path) {
            static_assert(fine_unit % terminal_denominator == 0);
            const Exact size = row.size * (fine_unit / terminal_denominator);
            const Exact miss = row.miss * (fine_unit / terminal_denominator);
            fine[i] = {size, size, miss, miss};
        }
    }
    const int root = grid.locate(private_root).index;
    std::ofstream snapshot(snapshot_path);
    assert(snapshot);
    for (int t = tail + 1; t <= cap; ++t) {
        Action left{};
        for (int i = 0; i < states; ++i) {
            const int margin = std::min(grid.nodes[i], budget - grid.nodes[i]);
            const bool skip_search = t > 4 && i > 0 && (i % 4 != 0) && margin < (1 << 19);
            Action selected;
            if (skip_search) {
                selected = {{}, {i,i,i,i,i,i,i,i,i}, 2000 * values[i]};
            } else {
                selected = choose(grid, values, i, actions[i],
                                  i > 0 ? actions[i - 1] : Offsets{}, passes, alignment);
            }
            if (i && left.loss < selected.loss) {
                selected = left;
            }
            verify(grid,values,i,selected);
            assert(selected.indices[0] >= selected.indices[1]);
            if (t == cap) {
                snapshot << i << ' ' << grid.nodes[i] << ' ' << sizes[i] << ' ' << values[i];
                for (int j : selected.indices) {
                    snapshot << ' ' << j;
                }
                snapshot << '\n';
            }
            left = selected;
            actions[i] = selected.offsets;
            next[i] = (selected.loss + 1999) / 2000;
            assert(next[i] <= values[i]);
            constexpr std::array<int,6> start{0,1,2,3,5,7};
            Wide worst_size = 0;
            for (const auto& law : null_laws) {
                Wide sum = 0;
                for (int b=0; b<6; ++b) {
                    sum += law[b] * (sizes[selected.indices[start[b]]]
                                   + sizes[selected.indices[start[b] + (b >= 3)]]);
                }
                worst_size = std::max(worst_size, sum);
            }
            next_sizes[i] = (worst_size + 1999) / 2000;
            if (r137_path && t <= 1291) {
                const auto dots = fold_risks(fine, selected.indices);
                auto& bounds = fine_next[i];
                bounds = {dots.size_lo / 2000, (dots.size_hi + 1999) / 2000,
                          dots.miss_lo / 2000, (dots.miss_hi + 1999) / 2000};
                assert(bounds.size_lo <= bounds.size_hi && bounds.miss_lo <= bounds.miss_hi);
                assert(bounds.size_hi <= next_sizes[i] * Exact(unit));
                assert(bounds.miss_hi <= next[i] * Exact(unit));
            }
        }
        assert(std::is_sorted(next.rbegin(), next.rend()));
        values.swap(next);
        sizes.swap(next_sizes);
        if (r137_path && t <= 1291) {
            fine.swap(fine_next);
            if (t == 1291) {
                std::ofstream out(r137_path);
                assert(out);
                export_r137(out, fine);
                out.close();
                assert(out);
            }
        }
        if (t % 50 == 0 || t < 10 || t >= 1288 || t == cap) {
            std::cout << depth << ' ' << tail << ' ' << passes << ' ' << alignment << ' '
                      << t << ' ' << grid.nodes[root] << ' ' << values[root] << ' ' << sizes[root];
            int best = 0;
            for (int i=1;i<states;++i) {
                if (sizes[i] <= size_floor && values[i] < values[best]) {
                    best = i;
                }
            }
            std::cout << ' ' << grid.nodes[best] << ' ' << values[best] << ' ' << sizes[best] << '\n' << std::flush;
        }
    }
    snapshot.close();
    assert(snapshot);
    return 0;
}
}

int main(int argc, char** argv) {
    if (argc != 8 && argc != 9) return 2;
    const int depth = std::atoi(argv[1]), tail = std::atoi(argv[2]), cap = std::atoi(argv[3]);
    const int passes = std::atoi(argv[4]), alignment = std::atoi(argv[5]);
    assert(tail == 3 && cap >= tail && passes >= 0 && alignment >= 0);
    const char* r137_path = argc == 9 ? argv[8] : nullptr;
    if (r137_path && (depth != 9 || cap != 1293 || passes != 10 || alignment != 16
                     ))
        return 2;
    switch (depth) {
    case 7: return replay<7>(tail, cap, passes, alignment, argv[6], argv[7], r137_path);
    case 8: return replay<8>(tail, cap, passes, alignment, argv[6], argv[7], r137_path);
    case 9: return replay<9>(tail, cap, passes, alignment, argv[6], argv[7], r137_path);
    case 10: return replay<10>(tail, cap, passes, alignment, argv[6], argv[7], r137_path);
    }
    return 2;
}
