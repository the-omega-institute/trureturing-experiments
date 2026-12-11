#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using U = __uint128_t;
using W = std::uint64_t;

U parse(const std::string& text) {
    assert(!text.empty());
    U value = 0;
    for (char c : text) {
        assert(c >= '0' && c <= '9');
        value = 10 * value + (c - '0');
        assert(value <= U(1000000000000000ULL) * 1000000000000000ULL);
    }
    return value;
}

std::string show(U value) {
    if (value == 0) return "0";
    std::string digits;
    while (value) {
        digits.push_back('0' + value % 10);
        value /= 10;
    }
    std::reverse(digits.begin(), digits.end());
    return digits;
}

int main() {
    // Rows list weights for DD, RR, NN, DN, RN, ND, NR.
    constexpr W den = 1000000000000ULL;
    std::array<std::array<W, 7>, 4> equal{};
    for (auto& row : equal) {
        for (auto& weight : row) {
            assert(std::cin >> weight);
            assert(weight <= den);
        }
    }
    W a, b, n;
    assert(std::cin >> a >> b >> n);
    assert(n + a + b <= den && b <= a);
    int bound, lo, hi, steps;
    assert(std::cin >> bound >> lo >> hi >> steps);
    assert(bound >= 0 && lo <= 0 && hi >= 0 && steps >= 0);
    const int width = hi - lo + 1;
    const int square = width * width;
    const int states = (2 * bound + 1) * square;
    std::vector<U> values(states), next(states), base(square), zero(square);
    std::vector<int> down(width), up(width);
    for (int i = 0; i < width; ++i) {
        down[i] = std::max(0, i - 3);
        up[i] = i + 7 < width ? i + 7 : -1;
    }
    for (auto& value : base) {
        std::string text;
        assert(std::cin >> text);
        value = parse(text);
    }
    // Input payoff is at most 10^26. Even 7 terms of this size times den
    // fit within uint128. All substochastic updates preserve this bound.
    for (U value : base) assert(value <= U(10000000000000ULL) * 10000000000000ULL);
    for (auto& row : equal) {
        W sum = 0;
        for (auto w : row) sum += w;
        assert(sum <= den);
    }
    for (int k = -bound; k <= bound; ++k)
        std::copy(base.begin(), base.end(), values.begin() + (k + bound)*square);
    auto get = [width](const U* row, int i, int j) -> U {
        return i < 0 || j < 0 ? 0 : row[i * width + j];
    };
    for (int depth = 0; depth < steps; ++depth) {
        for (int k = -bound; k <= bound; ++k) {
            const U* same = &values[(k + bound) * square];
            const U* left_rec = k < bound ? same + square : zero.data();
            const U* right_rec = k > -bound ? same - square : zero.data();
            U* target = &next[(k + bound) * square];
            const W left_weight = k < 0 ? a : b;
            const W right_weight = k > 0 ? a : b;
            for (int i = 0; i < width; ++i) {
                for (int j = 0; j < width; ++j) {
                    const U stay = same[i*width+j];
                    U best = n*stay
                        + left_weight*get(left_rec,up[i],down[j])
                        + right_weight*get(right_rec,down[i],up[j]);
                    const U features[] = {
                        get(same,down[i],down[j]), get(same,up[i],up[j]), stay,
                        get(same,down[i],j), get(same,up[i],j),
                        get(same,i,down[j]), get(same,i,up[j])
                    };
                    for (const auto& row : equal) {
                        U total = 0;
                        for (int q = 0; q < 7; ++q) total += row[q] * features[q];
                        best = std::min(best, total);
                    }
                    target[i*width+j] = best/den;
                }
            }
        }
        values.swap(next);
    }
    std::cout << show(values[bound*square + (-lo)*width - lo]) << '\n';
}
