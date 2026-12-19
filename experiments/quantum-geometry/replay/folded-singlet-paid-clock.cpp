// Independent integer replay of the positive decision probability.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

using Int = std::uint64_t;
using Law = std::array<Int, 3>;  // plus, minus, zero
constexpr Int unit = 1000000000000ULL;
constexpr Int den = 1000;
static_assert(unit * den + den - 1 < std::numeric_limits<Int>::max());

struct IntervalEnds {
    Int null_upper = 0;
    Int signal_lower = 0;
};

Int weighted(const Law& law, const std::array<Int, 3>& values) {
    return law[0]*values[0] + law[1]*values[1] + law[2]*values[2];
}

IntervalEnds solve(int cap, const std::vector<int>& thresholds,
                   const std::vector<int>& clock,
                   const std::vector<Law>& null_laws,
                   const std::vector<Law>& signal_laws) {
    const int last = static_cast<int>(thresholds.size()) - 1;
    // Triangular indexing, one slot per (informative count, plus count).
    const auto index = [](int k, int a) { return k*(k+1)/2+a; };
    const auto count = index(last+1, 0);
    // With zero attempts left, a live history will make a negative call.
    std::vector<IntervalEnds> following(count), layer(count);
    for (int paid = cap; paid >= 1; --paid) {
        // Read the child layer after attempt 'paid', produce the layer
        // immediately before that attempt. Include all count pairs, even
        // hypothetical live states whose actual histories already stopped.
        for (int k = 0; k <= std::min(last, paid-1); ++k) {
            const int next = k+1;
            const bool has_boundary = next <= last;
            const int limit = has_boundary
                ? thresholds[next] - (clock[next] != 0 && paid >= clock[next])
                : next+1;
            for (int a = 0; a <= k; ++a) {
                const auto arrival = [&](int positives) -> IntervalEnds {
                    if (!has_boundary) return {};
                    if (positives >= limit) return {unit, unit};
                    return following[index(next, positives)];
                };
                const auto plus = arrival(a+1);
                const auto minus = arrival(a);
                const auto zero = following[index(k, a)];
                const std::array<Int, 3> upper{{plus.null_upper, minus.null_upper, zero.null_upper}};
                const std::array<Int, 3> lower{{plus.signal_lower, minus.signal_lower, zero.signal_lower}};
                Int high = 0, low = den*unit;
                for (auto law : null_laws) high = std::max(high, weighted(law, upper));
                for (auto law : signal_laws) low = std::min(low, weighted(law, lower));
                layer[index(k, a)] = {(high+den-1)/den, low/den};
            }
        }
        following.swap(layer);
    }
    return following[0];
}

int main() {
    int cap, entries;
    assert(std::cin >> cap >> entries);
    assert(cap >= 1 && cap <= 1404 && entries >= 1 && entries <= cap+1);
    std::vector<int> thresholds(entries), clock(entries);
    for (int k = 0; k < entries; ++k) {
        assert(std::cin >> thresholds[k] >> clock[k]);
        assert(thresholds[k] >= 1 && thresholds[k] <= k+1);
        assert(clock[k] == 0 || (k >= 1 && clock[k] >= k && clock[k] <= cap
                                && thresholds[k] >= 2));
    }
    std::vector<Law> null_laws, signal_laws;
    for (auto* laws : {&null_laws, &signal_laws}) {
        int vertices;
        assert(std::cin >> vertices);
        assert(vertices >= 1 && vertices <= 4);
        for (int i = 0; i < vertices; ++i) {
            Law law;
            assert(std::cin >> law[0] >> law[1] >> law[2]);
            assert(law[0] <= den && law[1] <= den && law[2] <= den);
            assert(law[0]+law[1]+law[2] == den);
            laws->push_back(law);
        }
    }
    std::string extra;
    assert(!(std::cin >> extra));
    const auto result = solve(cap, thresholds, clock, null_laws, signal_laws);
    std::cout << result.null_upper << ' ' << result.signal_lower << '\n';
}
