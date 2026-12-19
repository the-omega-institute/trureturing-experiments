// Lower enclosures for full raw prefix plus a deterministic risk hull.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Assertions are required.
#endif

using Cell = std::uint64_t;
using Wide = __uint128_t;
constexpr Cell unit = (Cell{1} << 48) - 1;
struct Atom { int shift; Cell weight; };
using Action = std::array<Atom, 14>;

std::vector<Action> read_actions(int count, int radius, int& pad) {
    std::vector<Action> actions(count);
    for (auto& action : actions) {
        Wide total = 0;
        for (auto& atom : action) {
            assert(std::cin >> atom.shift >> atom.weight);
            assert(-radius <= atom.shift && atom.shift <= radius);
            pad = std::max(pad, std::abs(atom.shift));
            total += atom.weight;
        }
        assert(total <= unit);
    }
    return actions;
}

int main(int argc, char** argv) {
    assert(argc == 5);
    const int cap = std::atoi(argv[1]);
    const int projected_count = std::atoi(argv[2]);
    const int tail = std::atoi(argv[3]);
    assert(tail == 1 || tail == 2);
    assert(0 <= projected_count && projected_count <= cap);
    int radius, count;
    assert(std::cin >> radius >> count);
    assert(radius >= 2 && count > 0 && cap >= 0);
    int pad = 0;
    const auto full = read_actions(count, radius, pad);
    const auto projected = read_actions(count, radius, pad);
    const int center = radius + pad;
    const int last = pad + 2 * radius;
    std::vector<Cell> previous(2 * center + 1), next(previous.size());
    for (int h = 1; h <= 2; ++h) {
        for (int j = pad; j <= last; ++j) {
            Cell cell;
            assert(std::cin >> cell && cell <= unit);
            if (h == tail) previous[j] = cell;
        }
    }
    assert(std::cin >> std::ws && std::cin.eof());
    assert(tail == 2 && projected_count == 0);
    std::ifstream dual_file(argv[4]);
    std::vector<Cell> dual(previous.size());
    for (int state=pad; state<=last; ++state) {
        assert(dual_file >> dual[state] && dual[state] <= unit);
    }
    assert(dual_file >> std::ws && dual_file.eof());
    for (int time = 1; time <= cap; ++time) {
        const auto& actions = time <= projected_count ? projected : full;
        for (int state = pad; state <= last; ++state) {
            const auto value = [&](int index) {
                Wide sum = 0;
                for (auto atom : actions[index]) {
                    sum += Wide(atom.weight) * previous[state + atom.shift];
                }
                return std::pair(sum, index);
            };
            // Every compared action is admissible, so skipping untested
            // actions preserves the direction of the lower enclosure.
            int lo = 0, hi = count - 1;
            auto best = std::pair(Wide(0), 0);
            while (hi - lo > 8) {
                const int first = lo + (hi - lo) / 3;
                const int second = hi - (hi - lo) / 3;
                const auto x = value(first), y = value(second);
                best = std::max({best, x, y});
                if (x.first < y.first) lo = first + 1;
                else if (x.first > y.first) hi = second - 1;
                else { lo = first; hi = second; }
            }
            for (int i = lo; i <= hi; ++i) best = std::max(best, value(i));
            next[state] = static_cast<Cell>(best.first / unit);
            if (time == 1) next[state] = std::max(next[state],dual[state]);
        }
        previous.swap(next);
        if (time >= cap - 7) {
            for (int j = -16000; j <= 16000; ++j)
                std::cout << time+tail << ' ' << j << ' ' << previous[center+j] << '\n';
        }
        if (time >= cap - 4) {
            std::cout << time+tail << ' ' << previous[center + 2] << '\n' << std::flush;
        }
    }
}
