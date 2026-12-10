#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
constexpr Word unit = Word(1) << 31;
constexpr Word mass_denominator = 20000;
constexpr Word cutoff_den = 1000;

struct Split {
    int lower_shift;
    Word lower_weight, upper_weight;
};

#include "splits.inc"

void replay(int n, Word cutoff_num) {
    constexpr int lower_state = -20 * (base_num - 1);
    constexpr int upper_state = -lower_state;
    constexpr int pad = 6 * (base_num - 1);
    constexpr int offset = pad - lower_state;
    const std::size_t buffer_size = upper_state - lower_state + 1 + 2*pad;
    std::vector<Word> earlier(buffer_size), later(buffer_size);
    Wide inverse = unit;
    for (int i = 0; i <= upper_state; ++i) {
        if (i > 0) inverse = inverse * (base_num - 1) / base_num;
        earlier[i + offset] = std::min<Wide>(unit, Wide(inverse) * cutoff_num / cutoff_den);
    }

    inverse = unit;
    for (int i = -1; i >= lower_state; --i) {
        inverse = std::min(Wide(2) * unit, inverse * base_num / (base_num - 1));
        earlier[i + offset] = std::min<Wide>(unit, inverse * cutoff_num / cutoff_den);
    }

    constexpr Word common_weight = Wide(unit) * 7200 / mass_denominator;
    for (int t = 1; t <= n; ++t) {
        for (int j = lower_state + offset; j <= upper_state + offset; ++j) {
            const Wide common = Wide(common_weight) * earlier[j];
            Wide best = 0;
            for (const auto& action : actions) {
                Wide sum = common;
                for (const auto& atom : action) {
                    const int target = j + atom.lower_shift;
                    sum += Wide(atom.lower_weight) * earlier[target]
                         + Wide(atom.upper_weight) * earlier[target + 1];
                }
                best = std::max(best, sum);
            }
            later[j] = best >> 31;
        }
        earlier.swap(later);
    }
    const Wide lower_deficit = earlier[offset];
    const Wide upper_num = (cutoff_den*100 + cutoff_num) * Wide(unit)
                         - cutoff_den*100 * lower_deficit;
    const Wide upper_den = cutoff_den*100 * Wide(unit);
    std::cout << "n=" << n << " deficit_lower=" << lower_deficit << '/' << unit
              << " power_upper=" << upper_num << '/' << upper_den
              << " cutoff=" << cutoff_num << '/' << cutoff_den
              << " below_99_percent=" << (upper_num*100 < upper_den*99) << '\n';
}

int main(int argc, char** argv) {
    assert(argc == 3);
    const int n = std::stoi(argv[1]);
    assert(0 <= n && n <= 1500);
    const int cutoff = std::stoi(argv[2]);
    assert(900 <= cutoff && cutoff <= 1150);
    replay(n, cutoff);
}
