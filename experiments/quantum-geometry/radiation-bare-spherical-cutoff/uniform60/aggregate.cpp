#include "interval.hpp"
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

constexpr int radius = 64;
constexpr int nodes = 60;
constexpr int stride = radius * (radius * radius + 1);

struct Ball { double center, error; };
struct Mode { int h, s, multiplicity; I re, im; };

int main(int argc, char** argv) {
    assert(argc == 2);
    std::ifstream input(argv[1], std::ios::binary);
    assert(input);
    std::array<int, radius * radius + 1> multiplicity{};
    for (int a = -radius; a <= radius; ++a)
        for (int b = -radius; b <= radius; ++b)
            if (a*a + b*b <= radius*radius)
                multiplicity[a*a + b*b] += 2;

    std::vector<Mode> modes;
    for (int h = 1; h <= radius; ++h)
        for (int s = 0; s <= radius*radius - h*h; ++s)
            if (multiplicity[s])
                modes.push_back({h, s, multiplicity[s], I(0), I(0)});

    const I pi = constant(mpfr_const_pi);
    std::vector<Ball> node(stride);
    for (int j = 0; j < nodes; ++j) {
        assert(input.read(reinterpret_cast<char*>(node.data()), stride * sizeof(Ball)));
        I phase = -2*pi*j/nodes;
        I wr = trip(phase, mpfr_cos)/nodes;
        I wi = trip(phase, mpfr_sin)/nodes;
        for (auto& mode : modes) {
            auto [center, error] = node[(mode.h - 1)*(radius*radius + 1) + mode.s];
            assert(std::isfinite(center) && std::isfinite(error) && error > 0);
            I value = pad(I(center), error);
            mode.re = mode.re + wr * value;
            mode.im = mode.im + wi * value;
        }
    }
    assert(input.peek() == std::char_traits<char>::eof());
    std::cout << std::hexfloat;
    for (const auto& mode : modes)
        std::cout << mode.h << ' ' << mode.s << ' ' << mode.multiplicity << ' '
                  << mode.re.l << ' ' << mode.re.h << ' '
                  << mode.im.l << ' ' << mode.im.h << '\n';
}
