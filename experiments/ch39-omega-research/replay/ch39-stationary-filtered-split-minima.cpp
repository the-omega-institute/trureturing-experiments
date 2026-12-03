#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <initializer_list>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

using Flux = std::array<int, 6>;
using Matrix = std::array<std::array<int, 5>, 5>;
using OffDiagonal = std::array<int, 10>;
using Permutation = std::array<int, 5>;
using Frame = std::vector<Flux>;

constexpr int cutoff = 1290;
constexpr int minimum_line = 170;

Matrix circulation(const Flux& flux) {
    Matrix a{};
    int edge = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            a[i][j] = flux[edge++];
            a[j][i] = -a[i][j];
        }
        a[i][4] = -std::accumulate(a[i].begin(), a[i].end(), 0);
        a[4][i] = -a[i][4];
    }
    return a;
}

Flux permute(const Matrix& a, const Permutation& order) {
    Flux f{};
    int edge = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            f[edge++] = a[order[i]][order[j]];
    return f;
}

int pfaffian(const Flux& f) {
    return f[0]*f[5] - f[1]*f[4] + f[2]*f[3];
}

struct Line {
    Flux flux;
    OffDiagonal gram{};
    std::array<int, 5> diagonal{};
    int energy = 0;
    int index = 0;
    std::uint64_t hash = 0;
};

Line measure(const Flux& flux) {
    Matrix a = circulation(flux);
    int square_sum = 0;
    int zeros = 0;
    for (int i = 0; i < 5; ++i)
        for (int j = i + 1; j < 5; ++j) {
            square_sum += a[i][j] * a[i][j];
            zeros += a[i][j] % 169 == 0;
        }
    Line line{flux};
    int weight = 17 + zeros * zeros;
    line.energy = weight * square_sum;
    line.index = pfaffian(flux);
    int edge = 0;
    for (int i = 0; i < 5; ++i) {
        line.diagonal[i] = weight * std::inner_product(a[i].begin(), a[i].end(), a[i].begin(), 0);
        for (int j = i + 1; j < 5; ++j)
            line.gram[edge++] = weight * std::inner_product(a[i].begin(), a[i].end(), a[j].begin(), 0);
    }
    return line;
}

std::uint64_t mix(std::uint64_t x) {
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

std::uint64_t fingerprint(const Line& line, bool diagonal_only) {
    // Linear modulo 2^64. Every genuine stress zero maps to zero.
    // The join checks every exact constraint again on each matching bucket.
    std::uint64_t value = 0;
    std::uint64_t slot = 1;
    for (int v : line.flux)
        value += static_cast<std::uint64_t>(v) * mix(slot++);
    if (diagonal_only) {
        for (int i = 1; i < 5; ++i)
            value += static_cast<std::uint64_t>(line.diagonal[i] - line.diagonal[0]) * mix(slot++);
    } else {
        for (int i = 1; i < 10; ++i)
            value += static_cast<std::uint64_t>(line.gram[i] - line.gram[0]) * mix(slot++);
    }
    return value;
}

std::vector<Line> catalogue(bool diagonal_only) {
    constexpr int limit = cutoff - 2 * minimum_line;
    std::vector<Line> lines;
    Flux flux{};
    // Every independent coordinate appears in the ten-edge norm.
    std::function<void(int, int)> visit = [&](int at, int budget) {
        if (at == 6) {
            Line line = measure(flux);
            if (line.energy > 0 && line.energy <= limit) {
                assert(line.energy >= minimum_line);
                line.hash = fingerprint(line, diagonal_only);
                lines.push_back(line);
            }
            return;
        }
        for (int x = 0; x*x <= budget; ++x) {
            flux[at] = x;
            visit(at + 1, budget - x*x);
            if (x) {
                flux[at] = -x;
                visit(at + 1, budget - x*x);
            }
        }
    };
    visit(0, limit / 17);
    std::sort(lines.begin(), lines.end(), [](const Line& a, const Line& b) {
        if (a.energy != b.energy) return a.energy < b.energy;
        return a.flux < b.flux;
    });
    return lines;
}

struct Pair {
    std::uint64_t hash;
    int first;
    int second;
};

std::vector<Pair> pair_table(const std::vector<Line>& lines) {
    std::vector<Pair> pairs;
    for (int i = 0; 2 * lines[i].energy <= cutoff / 2; ++i)
        for (int j = i; lines[i].energy + lines[j].energy <= cutoff / 2; ++j)
            pairs.push_back({lines[i].hash + lines[j].hash, i, j});
    std::sort(pairs.begin(), pairs.end(), [](const Pair& a, const Pair& b) {
        return a.hash < b.hash;
    });
    return pairs;
}

int parity(const Permutation& p) {
    int sign = 1;
    for (int i = 0; i < 5; ++i)
        for (int j = i+1; j < 5; ++j)
            if (p[i] > p[j]) sign = -sign;
    return sign;
}

class Search {
    const std::vector<Line> lines;
    const std::vector<Pair> pairs;
    const bool diagonal_join;
    std::map<Flux, int> ids;
    std::array<std::set<Frame>, 2> results;

    void accept(std::initializer_list<int> ids_here) {
        Flux sum{};
        OffDiagonal gram{};
        std::array<int, 5> diagonal{};
        int energy = 0;
        int index = 0;
        for (int id : ids_here) {
            const Line& line = lines[id];
            energy += line.energy;
            index += line.index;
            for (int i = 0; i < 6; ++i) sum[i] += line.flux[i];
            for (int i = 0; i < 10; ++i) gram[i] += line.gram[i];
            for (int i = 0; i < 5; ++i) diagonal[i] += line.diagonal[i];
        }
        if (energy > cutoff || std::abs(index) != 3 || sum != Flux{}) return;
        for (int value : gram) if (10 * value != -energy) return;
        for (int value : diagonal) assert(10 * value == 4 * energy);

        Permutation order{0, 1, 2, 3, 4};
        do {
            Frame frame;
            int transformed_index = 0;
            for (int id : ids_here) {
                Flux f = permute(circulation(lines[id].flux), order);
                frame.push_back(f);
                transformed_index += pfaffian(f);
            }
            assert(transformed_index == index * parity(order));
            frame.resize(5);
            std::sort(frame.begin(), frame.end());
            results[transformed_index > 0].insert(frame);
        } while (std::next_permutation(order.begin(), order.end()));
    }

    template <typename Callback>
    void find_pair(std::uint64_t hash, int before, int budget, Callback take) {
        auto it = std::lower_bound(pairs.begin(), pairs.end(), hash,
            [](const Pair& pair, std::uint64_t key) { return pair.hash < key; });
        for (; it != pairs.end() && it->hash == hash; ++it)
            if (it->second <= before && lines[it->first].energy + lines[it->second].energy <= budget)
                take(it->first, it->second);
    }

public:
    explicit Search(bool diagonal_only)
        : lines(catalogue(diagonal_only)), pairs(pair_table(lines)), diagonal_join(diagonal_only) {
        for (int i = 0; i < static_cast<int>(lines.size()); ++i)
            ids.emplace(lines[i].flux, i);
        assert(ids.size() == lines.size());
    }

    void run() {
        for (int last = 0; last < static_cast<int>(lines.size()); ++last) {
            const Line& largest = lines[last];
            int budget = cutoff - largest.energy;
            Matrix a = circulation(largest.flux);
            Permutation order{0, 1, 2, 3, 4};
            bool canonical = true;
            while (std::next_permutation(order.begin(), order.end())) {
                Flux transformed = permute(a, order);
                if (diagonal_join ? transformed > largest.flux : transformed < largest.flux) {
                    canonical = false;
                    break;
                }
            }
            if (!canonical) continue;

            // The anchor has maximal cost. Equal-cost labels may lie on either
            // side of the anchor in the catalogue, so only compare their costs.
            for (int i = 0; lines[i].energy <= largest.energy
                         && lines[i].energy <= budget - minimum_line; ++i) {
                Flux remainder{};
                for (int k = 0; k < 6; ++k) remainder[k] = -largest.flux[k] - lines[i].flux[k];
                auto found = ids.find(remainder);
                if (found != ids.end()) {
                    int j = found->second;
                    if (i <= j && lines[j].energy <= largest.energy)
                        accept({i, j, last});
                }

                // Four active lines: (pair, i, last).
                if (lines[i].energy <= budget - 2 * minimum_line)
                    find_pair(0 - largest.hash - lines[i].hash, i, budget - lines[i].energy,
                              [&](int a, int b) { accept({a, b, i, last}); });

                // Five active lines: (pair, i, j, last).
                for (int j = i; lines[j].energy <= largest.energy
                              && lines[j].energy <= budget - lines[i].energy - 2 * minimum_line; ++j)
                    find_pair(0 - largest.hash - lines[i].hash - lines[j].hash, i,
                              budget - lines[i].energy - lines[j].energy,
                              [&](int a, int b) { accept({a, b, i, j, last}); });
            }
        }
    }

    void write() const {
        for (int active : {3, 4, 5}) {
            int bound = cutoff - (active - 1) * minimum_line;
            auto n = std::count_if(lines.begin(), lines.end(),
                                   [=](const Line& l) { return l.energy <= bound; });
            std::cout << "catalogue " << bound << ' ' << n << '\n';
        }
        std::cout << "pairs " << pairs.size() << '\n';
        for (int sign : {-1, 1})
            for (const auto& frame : results[sign > 0]) {
                std::cout << "frame " << 3*sign;
                for (const auto& flux : frame)
                    for (int x : flux) std::cout << ' ' << x;
                std::cout << '\n';
            }
    }
};

int main(int argc, char** argv) {
    if (argc != 1 && (argc != 2 || std::string(argv[1]) != "--diagonal-join")) {
        std::cerr << "Expected optional --diagonal-join\n";
        return 2;
    }
    Search search(argc == 2);
    search.run();
    search.write();
}
