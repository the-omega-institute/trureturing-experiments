// Exact finite inputs for the twenty-step Fourier bound.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using U = std::uint64_t;
constexpr U modulus = 62523502209; // 63^6
constexpr unsigned cutoff = 256;
std::array<unsigned,64> cost;
std::vector<U> seeds;

unsigned next_cost(U& phase) {
    U scaled = 64 * phase;
    phase = scaled % modulus;
    return cost[scaled / modulus];
}

// Ceil(prefix*modulus/scale), with 0 <= prefix <= scale <= 64^5.
// Splitting off the quotient keeps all multiplications within uint64.
U lower_endpoint(U prefix, U scale) {
    return prefix * (modulus / scale) + (prefix * (modulus % scale) + scale - 1) / scale;
}

void collect_seeds(U prefix, U scale, unsigned sum) {
    if (scale < (U{1} << 30)) {
        for (unsigned digit = 0; digit < 64; ++digit) {
            if (sum + cost[digit] <= cutoff)
                collect_seeds(64*prefix + digit, 64*scale, sum + cost[digit]);
        }
        return;
    }
    // The interval specifies five known digits. Recover the exact remainder
    // with unsigned arithmetic; the true remainder is in [0,modulus).
    for (U k = lower_endpoint(prefix, scale); k < lower_endpoint(prefix + 1, scale); ++k) {
        if (k % (modulus / 63) == 0)
            continue;
        U phase = scale*k - prefix*modulus;
        unsigned total = sum;
        for (int i = 5; i < 10 && total <= cutoff; ++i)
            total += next_cost(phase);
        if (total <= cutoff)
            seeds.push_back(k);
    }
}

int main() {
    for (int d = 0; d < 64; ++d) {
        int distance = std::max({31-d, d-32, 0});
        cost[d] = distance * distance;
    }
    collect_seeds(0, 1, 0);
    // If H20 < 514 then H10 <= 256 in the first or the second half.
    std::vector<U> candidates = seeds;
    for (U frequency : seeds) {
        for (int j = 0; j < 10; ++j) {
            // modulus = 1 mod 64. Choose a multiple that makes the numerator divisible by 64.
            frequency = (frequency + ((64 - frequency % 64) % 64) * modulus) / 64;
        }
        candidates.push_back(frequency);
    }
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    unsigned minimum = 514;
    std::vector<U> minimizers;
    for (U k : candidates) {
        U phase = k;
        unsigned total = 0;
        for (int j = 0; j < 20; ++j)
            total += next_cost(phase);
        if (total < minimum) {
            minimum = total;
            minimizers.clear();
        }
        if (total == minimum)
            minimizers.push_back(k);
    }

    std::vector<U> sums{0};
    U weight = 1;
    for (int j = 0; j < 20; ++j) {
        std::size_t size = sums.size();
        for (std::size_t i = 0; i < size; ++i)
            sums.push_back((sums[i] + weight) % modulus);
        weight = 64 * weight % modulus;
    }
    std::sort(sums.begin(), sums.end());
    if (std::adjacent_find(sums.begin(), sums.end()) != sums.end())
        return 1;
    std::cout << "seeds " << seeds.size() << " candidates " << candidates.size()
              << " H20 minimum " << minimum << " distinct subset sums " << sums.size() << '\n';
    for (U k : minimizers)
        std::cout << "minimizing frequency " << k << '\n';
    return (seeds.size() == 329770 && candidates.size() == 659540 && minimum == 498 &&
            minimizers == std::vector<U>{23055500275,39468001934} && sums.size() == (1U << 20)) ? 0 : 1;
}
