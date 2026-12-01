// Compile with c++ -O3 -std=c++17. Columns are the cutoff, inverse norm,
// unrestricted width, and width in the strict band above cutoff/53.
// Exact local stopping norm on the first five variable split primes.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>

constexpr int dimension = 5, size = 1 << dimension;
using Values = std::array<int, size>;
using Family = std::uint32_t;
constexpr std::array<int, dimension> primes{13, 17, 29, 37, 41};

Values mobius(Values f) {
    for (int bit = 1; bit < size; bit *= 2)
        for (int s = 0; s < size; ++s)
            if (!(s & bit)) f[s] -= f[s | bit];
    return f;
}

void upsets(const std::vector<int>& masks, std::size_t i, Family forced,
            Family selected, std::vector<Values>& inverses) {
    if (i == masks.size()) {
        Values f{};
        for (int s : masks) f[s] = (selected >> s) & 1U;
        inverses.push_back(mobius(f));
        return;
    }
    int s = masks[i];
    Family bit = Family{1} << s;
    if (!(forced & bit)) upsets(masks, i + 1, forced, selected, inverses);
    for (int t : masks)
        if ((t & s) == s) forced |= Family{1} << t;
    upsets(masks, i + 1, forced, selected | bit, inverses);
}

int width(const std::vector<int>& masks, std::size_t begin, Family excluded) {
    if (begin == masks.size()) return 0;
    int s = masks[begin];
    int skip = width(masks, begin + 1, excluded);
    if ((excluded >> s) & 1U) return skip;
    for (int t : masks)
        if ((t & s) == s || (t & s) == t) excluded |= Family{1} << t;
    return std::max(skip, (1 << std::bitset<dimension>(s).count())
                           + width(masks, begin + 1, excluded));
}

int inverse_diameter(const std::vector<int>& family) {
    std::vector<Values> inverses;
    upsets(family, 0, 0, 0, inverses);
    int norm = 0;
    for (std::size_t i = 1; i < inverses.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            int distance = 0;
            for (int k = 0; k < size; ++k)
                distance += std::abs(inverses[i][k] - inverses[j][k]);
            norm = std::max(norm, distance);
        }
    }
    return norm;
}

void product_cutoffs() {
    std::array<int, size> product{};
    std::vector<int> boundaries;
    for (int s = 0; s < size; ++s) {
        product[s] = 1;
        for (int i = 0; i < dimension; ++i)
            if (s & (1 << i)) product[s] *= primes[i];
        boundaries.push_back(product[s]);
        boundaries.push_back(product[s] * 53);
    }
    std::sort(boundaries.begin(), boundaries.end());
    int norm = 0;
    std::array<int, 2> previous{};
    std::array<std::int64_t, 2> numerators{};
    const int common_denominator = 53 * product.back();
    for (int cutoff : boundaries) {
        std::vector<int> prefix, band;
        for (int s = 0; s < size; ++s) {
            if (product[s] > cutoff) continue;
            prefix.push_back(s);
            if (product[s] * 53 > cutoff) band.push_back(s);
        }
        if (std::find(product.begin(), product.end(), cutoff) != product.end()) {
            norm = inverse_diameter(prefix);
        }
        int band_weight = width(band, 0, 0);
        std::array<int, 2> values{norm, band_weight};
        for (int i = 0; i < 2; ++i) {
            numerators[i] += std::int64_t(values[i] - previous[i]) * (common_denominator / cutoff);
            previous[i] = values[i];
        }
        std::cout << cutoff << ' ' << norm << ' ' << width(prefix, 0, 0)
                  << ' ' << band_weight << '\n';
    }
    // Multiply the discrete step integral by the density of the remaining heights.
    std::int64_t denominator = 53;
    for (int p : primes) denominator *= p + 2;
    for (auto n : numerators) {
        auto factor = std::gcd(n, denominator);
        std::cout << "coefficient " << n / factor << '/' << denominator / factor << '\n';
    }
    auto factor = std::gcd(numerators[0], numerators[1]);
    std::cout << "endpoint ratio " << numerators[0] / factor << '/' << numerators[1] / factor << '\n';
}

void enumerate_ideals(int i, Family current, std::vector<Family>& ideals) {
    if (i == size) {
        ideals.push_back(current);
        return;
    }
    enumerate_ideals(i + 1, current, ideals);
    for (int bit = 1; bit < size; bit *= 2)
        if ((i & bit) && !(current & (Family{1} << (i ^ bit)))) return;
    enumerate_ideals(i + 1, current | (Family{1} << i), ideals);
}

int all_ideals() {
    std::vector<int> all;
    for (int s = 0; s < size; ++s) all.push_back(s);
    std::vector<Family> ideals;
    enumerate_ideals(0, 0, ideals);
    std::set<Family> seen;
    int tests = 0;
    for (Family ideal : ideals) {
        if (seen.count(ideal)) continue;
        std::array<int, dimension> permutation{0, 1, 2, 3, 4};
        do {
            Family image = 0;
            for (int s : all) {
                if (!((ideal >> s) & 1U)) continue;
                int rotated = 0;
                for (int i = 0; i < dimension; ++i)
                    if (s & 1 << i) rotated |= 1 << permutation[i];
                image |= Family{1} << rotated;
            }
            seen.insert(image);
        } while (std::next_permutation(permutation.begin(), permutation.end()));
        std::vector<int> masks;
        for (int s : all) if ((ideal >> s) & 1U) masks.push_back(s);
        int best = inverse_diameter(masks);
        int w = width(masks, 0, 0);
        if (best != w) {
            std::cerr << "width discrepancy " << ideal << ' ' << best << ' ' << w << '\n';
            return 1;
        }
        ++tests;
    }
    std::cout << "ideals " << ideals.size() << " orbits " << tests << " covered " << seen.size() << '\n';
    return (ideals.size() == 7581 && tests == 210 && seen.size() == ideals.size()) ? 0 : 1;
}

int main() {
    product_cutoffs();
    return all_ideals();
}
