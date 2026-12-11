// Deterministic nine-outcome robust policy with basis-resolved continuations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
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

std::vector<int> tail_sums(int length) {
    std::vector<int> weights{1};
    for (int t=0;t<length;++t) {
        std::vector<int> next;
        for (int w : weights) {
            for (int m : {9,9,16,16}) {
                next.push_back(w*m);
            }
        }
        weights.swap(next);
    }
    int total = 0;
    for (int w : weights) {
        total += w;
    }
    std::vector<bool> reachable(total+1);
    reachable[0] = true;
    int active = 0;
    for (int w : weights) {
        for (int k=active; k>=0; --k) {
            if (reachable[k]) {
                reachable[k+w] = true;
            }
        }
        active += w;
    }
    std::vector<int> sums;
    for (int k=0; k<=total; ++k) {
        if (reachable[k]) {
            sums.push_back(k);
        }
    }
    return sums;
}

struct Step {
    int size, miss;
    int first, second;
};

std::vector<Step> frontier(std::vector<Step> points) {
    std::stable_sort(points.begin(), points.end(), [](const Step& a, const Step& b) {
        return a.size < b.size || (a.size == b.size && a.miss < b.miss);
    });
    std::vector<Step> result;
    for (const Step& point : points) {
        if (result.empty() || point.miss < result.back().miss) {
            result.push_back(point);
        }
    }
    return result;
}

constexpr int two_denominator = 4'000'000;
constexpr int size_step = 800;
struct TwoRecords {
    int miss = two_denominator + 1;
    std::array<int, 6> codes{};
};

std::vector<TwoRecords> two_record_table(const std::vector<Step>& single) {
    std::vector<Step> mixed;
    for (const Step& a : single) {
        for (const Step& b : single) {
            mixed.push_back({a.size + b.size, a.miss + b.miss, a.first, b.first});
        }
    }
    const auto pairs = frontier(std::move(mixed));
    std::vector<TwoRecords> table(two_denominator / size_step + 1);
    for (const Step& p : single) {
        for (const Step& m : single) {
            if (p.size < m.size) {
                continue;
            }
            for (const Step& x : single) {
                const int debit = 160 * (p.size + m.size) + 320 * x.size;
                const int low = std::max(140 * p.miss + 60 * m.miss, 200 * p.miss) + 200 * x.miss;
                const int high = std::max(240 * p.miss + 80 * m.miss, 320 * p.miss) + 320 * x.miss;
                for (const Step& o : pairs) {
                    for (const Step& e : pairs) {
                        const int size = std::max({640 * e.size, 320 * (e.size + o.size),
                                                   debit + 320 * std::max(e.size, o.size)});
                        const int miss = std::max(low + 120 * e.miss + 320 * o.miss,
                                                  high + std::max(120 * e.miss + 200 * o.miss,
                                                                  320 * o.miss));
                        for (const Step& n : pairs) {
                            const int total_size = size + 360 * n.size;
                            const int total_miss = miss + 360 * n.miss;
                            auto& point = table[total_size / size_step];
                            if (total_miss < point.miss) {
                                point = {total_miss, {p.first, m.first, x.first,
                                    e.first * 512 + e.second, o.first * 512 + o.second,
                                    n.first * 512 + n.second}};
                            }
                        }
                    }
                }
            }
        }
    }
    for (unsigned i=1; i<table.size(); ++i) {
        if (table[i-1].miss <= table[i].miss) {
            table[i] = table[i-1];
        }
    }
    return table;
}

template<class SingleRecord>
std::pair<int,int> checked_two_records(const TwoRecords& point, const SingleRecord& single) {
    std::array<int,6> size{}, miss{};
    for (int b=0; b<6; ++b) {
        const int left = b < 3 ? point.codes[b] : point.codes[b] / 512;
        const int right = b < 3 ? point.codes[b] : point.codes[b] % 512;
        size[b] = single[left].first + single[right].first;
        miss[b] = int((single[left].second.loss + single[right].second.loss) / unit);
    }
    auto worst = [](const auto& laws, const std::array<int,6>& sums) {
        int maximum = 0;
        for (const auto& law : laws) {
            int total = 0;
            for (int b=0; b<6; ++b) {
                total += int(law[b]) * sums[b];
            }
            maximum = std::max(maximum,total);
        }
        return maximum;
    };
    const int error = worst(signal_laws, miss);
    assert(point.miss == error);
    return {worst(null_laws, size), error};
}

template <int depth>
int replay(int tail, int cap, int passes, int alignment) {
    const Grid<depth> grid;
    constexpr int states = Grid<depth>::states;
    std::vector<Wide> values(states), next(states);
    std::vector<Wide> sizes(states), next_sizes(states);
    constexpr Wide size_floor = (static_cast<__uint128_t>(unit)*1242714149) / 125000000000ULL;
    std::vector<Offsets> actions(states);
    std::array<std::vector<int>, 5> common;
    for (int r = 1; r<=4; ++r) {
        common[r] = tail_sums(r);
    }
    std::vector<std::pair<Wide, Action>> single_record;
    for (int mask = 0; mask < 512; ++mask) {
        Action a{};
        for (int b = 0; b < 9; ++b) {
            a.indices[b] = (mask & (1 << b)) ? states-1 : 0;
        }
        constexpr std::array<int,6> start{0,1,2,3,5,7};
        Wide size = 0;
        for (const auto& law : null_laws) {
            Wide sum = 0;
            for (int b = 0; b < 6; ++b) {
                sum += law[b] * ((a.indices[start[b]] != 0)
                             + (a.indices[start[b] + (b >= 3)] != 0));
            }
            size = std::max(size, sum);
        }
        for (const auto& law : signal_laws) {
            Wide sum = 0;
            for (int b = 0; b < 6; ++b) {
                sum += law[b] * ((a.indices[start[b]] == 0)
                             + (a.indices[start[b] + (b >= 3)] == 0));
            }
            a.loss = std::max(a.loss, sum * unit);
        }
        single_record.push_back({size, a});
    }
    std::vector<Step> points;
    for (int mask=0; mask<512; ++mask) {
        const int size = single_record[mask].first;
        const int miss = single_record[mask].second.loss / unit;
        assert(size % 40 == 0);
        points.push_back({size, miss, mask, mask});
    }
    const auto two = two_record_table(frontier(std::move(points)));
    const auto sums = tail_sums(tail);
    for (int i = 0; i < states; ++i) {
        const auto bound = static_cast<Wide>(sums.back()) * grid.nodes[i] / budget;
        const auto chosen = *std::prev(std::upper_bound(sums.begin(), sums.end(), bound));
        sizes[i] = (static_cast<Wide>(chosen) * unit + sums.back() - 1) / sums.back();
        values[i] = (static_cast<Wide>(sums.back() - chosen) * unit + sums.back() - 1) / sums.back();
    }
    const int root = grid.locate(private_root).index;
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
            if (t == 1) {
                for (const auto& item : single_record) {
                    if (item.first * budget <= 2000ULL * grid.nodes[i] &&
                        item.second.loss < selected.loss) {
                        selected = item.second;
                    }
                }
            }
            if (i && left.loss < selected.loss) {
                selected = left;
            }
            verify(grid,values,i,selected);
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
            if (t == 2) {
                const int budget_index = static_cast<Wide>(grid.nodes[i]) * two_denominator
                                         / budget / size_step;
                const auto [size, miss] = checked_two_records(two[budget_index], single_record);
                assert(size % size_step == 0 && size <= budget_index * size_step);
                assert(unit % two_denominator == 0);
                constexpr Wide factor = unit / two_denominator;
                if (miss * factor < next[i] ||
                    (miss * factor == next[i] && size * factor < next_sizes[i])) {
                    next[i] = miss * factor;
                    next_sizes[i] = size * factor;
                }
            }
            if (t <= 4) {
                const auto& sums = common[t];
                const Wide bound = static_cast<Wide>(sums.back()) * grid.nodes[i] / budget;
                const int chosen = *std::prev(std::upper_bound(sums.begin(), sums.end(), bound));
                const Wide miss = (static_cast<Wide>(sums.back() - chosen) * unit
                                   + sums.back() - 1) / sums.back();
                const Wide size = static_cast<Wide>(chosen) * unit / sums.back();
                if (miss < next[i] || (miss == next[i] && size < next_sizes[i])) {
                    next[i] = miss;
                    assert(unit % sums.back() == 0);
                    next_sizes[i] = size;
                }
            }
        }
        values.swap(next);
        sizes.swap(next_sizes);
        if (t % 50 == 0 || t < 10 || t >= 1288) {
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
    return 0;
}
}

int main(int argc, char** argv) {
    assert(argc == 6);
    const int depth = std::atoi(argv[1]), tail = std::atoi(argv[2]), cap = std::atoi(argv[3]);
    const int passes = std::atoi(argv[4]), alignment = std::atoi(argv[5]);
    assert(tail >= 0 && tail <= 4);
    switch (depth) {
    case 7: return replay<7>(tail, cap, passes, alignment);
    case 8: return replay<8>(tail, cap, passes, alignment);
    case 9: return replay<9>(tail, cap, passes, alignment);
    case 10: return replay<10>(tail, cap, passes, alignment);
    }
    return 2;
}
