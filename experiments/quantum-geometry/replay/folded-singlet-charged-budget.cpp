// Six-bin budget policies for the larger charged allowance.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

using Wide = std::uint64_t;
constexpr Wide unit = 1000000000000ULL, denominator = 1000;
constexpr int grid = 16500, root = 164;
static_assert(unit * denominator + denominator - 1 < std::numeric_limits<Wide>::max());
static_assert(unit * grid + grid - 1 < std::numeric_limits<Wide>::max());

using Law = std::array<Wide, 6>;
using Children = std::array<int, 6>;
// Selected Y+, selected Y-, selected X, joint-herald erasure,
// other-spin return, nonjoint-herald erasure. The denominator is 1000.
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

Wide choose_continuation(const std::vector<Wide>& value, int j) {
    Children chosen{j, j, j, j, j, j};
    Wide best = denominator * value[j];
    // Keep the first action attaining the least evaluated continuation.
    // Any admissible action gives a bound, so the search needs no optimality.
    auto evaluate = [&](int m, int k, int l, int f) {
        const int d = k * m, h = l * m, r = f * m;
        const Children children{j+d+h-r, j-d+h-r, j-h-r, j-r, j+r, j};
        for (int child : children) {
            assert(0 <= child && child <= grid);
        }
        const Wide plus = value[children[0]], minus = value[children[1]];
        const Wide x = value[children[2]], erased = value[children[3]];
        const Wide other = value[children[4]], nonjoint = value[children[5]];
        const Wide low_q = 100*x + 120*erased + 320*other + 360*nonjoint;
        const Wide high_q = 160*x + std::max(120*erased + 200*other, 320*other) + 360*nonjoint;
        const Wide worst = std::max({70*plus + 30*minus + low_q, 100*plus + low_q,
                                     120*plus + 40*minus + high_q, 160*plus + high_q});
        if (worst < best) {
            chosen = children;
            best = worst;
        }
        return worst;
    };

    if (0 < j && j < grid) {
        for (int l = -2; l <= 2; ++l) {
            for (int f = 0; f <= 2; ++f) {
                const int k = l == 0 && f == 0 ? 1 : 16;
                int hi = std::min(j, grid - j);
                for (int step : {k+l-f, -k+l-f, -l-f, -f, f}) {
                    if (step > 0) hi = std::min(hi, (grid - j) / step);
                    if (step < 0) hi = std::min(hi, j / -step);
                }
                int lo = 0;
                evaluate(hi, k, l, f);
                while (hi - lo > 5) {
                    const int p = lo + (hi - lo) / 3, q = hi - (hi - lo) / 3;
                    const Wide left = evaluate(p, k, l, f);
                    const Wide right = evaluate(q, k, l, f);
                    if (left < right) {
                        hi = q - 1;
                    } else if (left > right) {
                        lo = p + 1;
                    } else {
                        lo = p;
                        hi = q;
                    }
                }
                for (int m = lo; m <= hi; ++m) evaluate(m, k, l, f);
            }
        }
    }

    // Check the chosen action against every null vertex, then recompute its
    // worst signal continuation directly over all six signal vertices.
    for (const Law& law : null_laws) {
        Wide sum = 0;
        for (std::size_t i = 0; i < law.size(); ++i) sum += law[i] * chosen[i];
        assert(sum <= denominator * j);
    }
    Wide checked = 0;
    for (const Law& law : signal_laws) {
        Wide sum = 0;
        for (std::size_t i = 0; i < law.size(); ++i) sum += law[i] * value[chosen[i]];
        checked = std::max(checked, sum);
    }
    assert(checked == best);
    return (checked + denominator - 1) / denominator;
}

int main(int argc, char** argv) {
    const bool private_coin = argc == 2 && std::string_view(argv[1]) == "--private-terminal";
    if (argc != 1 && !private_coin) return 2;
    const int core = private_coin ? 1303 : 1304;
    const int tail = private_coin ? 0 : 5;
    const Wide terminal_outcomes = private_coin ? grid : 1ULL << tail;
    for (const auto& laws : {null_laws, signal_laws}) {
        for (const Law& law : laws) {
            Wide sum = 0;
            for (Wide weight : law) sum += weight;
            assert(sum == denominator);
        }
    }
    std::vector<Wide> value(grid + 1), next(grid + 1);
    for (int j = 0; j <= grid; ++j) {
        const Wide positive = terminal_outcomes * j / grid;
        value[j] = ((terminal_outcomes - positive) * unit + terminal_outcomes - 1)
                   / terminal_outcomes;
    }
    for (int t = 1; t <= core; ++t) {
        for (int j = 0; j <= grid; ++j) {
            next[j] = choose_continuation(value, j);
            assert(next[j] <= unit);
        }
        value.swap(next);
    }
    std::cout << grid << ' ' << core << ' ' << tail << ' ' << terminal_outcomes << ' ' << root << ' ' << value[root] << '\n';
}
