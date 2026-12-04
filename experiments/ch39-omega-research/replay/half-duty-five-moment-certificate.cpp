#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>

using Moment = std::array<std::int64_t, 6>;

Moment slot_moments(int index) {
    Moment result;
    result[0] = 1;
    for (std::size_t order = 1; order < result.size(); ++order) {
        result[order] = result[order - 1] * index;
    }
    return result;
}

void add(Moment& total, const Moment& term, int sign = 1) {
    for (std::size_t order = 0; order < total.size(); ++order) {
        total[order] += sign * term[order];
    }
}

bool has_gate(int count) {
    std::vector<Moment> weights;
    Moment target{};
    for (int i = 0; i < count; ++i) {
        weights.push_back(slot_moments(i));
        add(target, weights.back());
    }
    for (auto& value : target) {
        if (value % 2 != 0) {
            return false;
        }
        value /= 2;
    }

    const int half = count / 2;
    const std::uint32_t subsets = std::uint32_t{1} << half;
    // Enumerate each subset of the right half up to size 20.
    std::vector<Moment> right(subsets);
    for (std::uint32_t mask = 1; mask < subsets; ++mask) {
        right[mask] = right[mask & (mask - 1)];
        add(right[mask], weights[half + std::countr_zero(mask)]);
    }
    std::sort(right.begin(), right.end());

    // The Gray order updates the required complementary sum one slot at a time.
    Moment needed = target;
    std::uint32_t previous = 0;
    for (std::uint32_t index = 0; index < subsets; ++index) {
        const std::uint32_t gray = index ^ (index >> 1);
        const std::uint32_t changed = gray ^ previous;
        if (changed != 0) {
            add(needed, weights[std::countr_zero(changed)], gray & changed ? -1 : 1);
        }
        if (std::binary_search(right.begin(), right.end(), needed)) {
            return true;
        }
        previous = gray;
    }
    return false;
}

int main() {
    for (int count : {8, 16, 24, 32, 40}) {
        const bool exists = has_gate(count);
        std::cout << count << " slots: " << (exists ? "feasible" : "infeasible") << '\n';
        if (exists) {
            return 1;
        }
    }
    Moment discrepancy{};
    for (const int positive : {1, 3, 9, 11, 13, 19, 31, 33, 37, 39, 41, 43}) {
        add(discrepancy, slot_moments((47 + positive) / 2), 2);
        add(discrepancy, slot_moments((47 - positive) / 2), 2);
    }
    for (int index = 0; index < 48; ++index) add(discrepancy, slot_moments(index), -1);
    if (discrepancy != Moment{}) {
        return 1;
    }
    std::cout << "48 slots: exact witness\n";
}
