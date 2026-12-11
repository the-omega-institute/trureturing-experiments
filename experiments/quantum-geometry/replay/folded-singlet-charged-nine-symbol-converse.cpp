// Exact nine-symbol suffix hulls and directed prefix enclosures.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <charconv>
#include <cstdlib>
#include <string_view>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

using Risk = std::pair<int,int>;
using Law = std::array<int,9>;
constexpr int denominator = 2000;
constexpr std::array<Law,6> nulls{{
    {0,0,0,640,640,0,0,360,360}, {0,0,0,320,320,320,320,360,360},
    {0,320,320,320,320,0,0,360,360}, {0,320,320,0,0,320,320,360,360},
    {160,160,320,320,320,0,0,360,360}, {160,160,320,0,0,320,320,360,360}
}};
constexpr std::array<Law,3> signals{{
    {140,60,200,120,120,320,320,360,360},
    {240,80,320,120,120,200,200,360,360},
    {240,80,320,0,0,320,320,360,360}
}};

std::vector<Risk> pareto(std::vector<Risk> risks) {
    std::sort(risks.begin(),risks.end());
    std::vector<Risk> result;
    for (Risk r : risks) {
        if (result.empty() || r.second < result.back().second) result.push_back(r);
    }
    return result;
}

std::vector<Risk> lower_hull(const std::vector<Risk>& risks) {
    std::vector<Risk> hull;
    for (const auto& r : pareto(risks)) {
        while (hull.size() >= 2) {
            const auto [a,b] = hull[hull.size()-2];
            const auto [c,d] = hull.back();
            if (1LL*(c-a)*(r.second-d) > 1LL*(d-b)*(r.first-c)) break;
            hull.pop_back();
        }
        hull.push_back(r);
    }
    return hull;
}

void print_hulls() {
    for (const auto& law : nulls) {
        std::cout << "N";
        for (int mass : law) std::cout << ' ' << mass;
        std::cout << '\n';
    }
    for (const auto& law : signals) {
        std::cout << "S";
        for (int mass : law) std::cout << ' ' << mass;
        std::cout << '\n';
    }
    std::vector<Risk> masks;
    for (int mask = 0; mask < (1<<9); ++mask) {
        const auto worst = [mask](const auto& laws, bool accept) {
            int value = 0;
            for (const auto& law : laws) {
                int risk = 0;
                for (int i=0; i<9; ++i) if (bool(mask & (1<<i)) == accept) risk += law[i];
                value = std::max(value,risk);
            }
            return value;
        };
        masks.emplace_back(worst(nulls,true),worst(signals,false));
    }
    // Nonnegative vertex masses allow componentwise pruning.
    const auto single = pareto(masks);
    std::cout << "single " << single.size() << '\n';
    for (auto [a,b] : lower_hull(single)) std::cout << "H1 " << a << ' ' << b << '\n';
    std::vector<Risk> sum;
    for (auto [a,b] : single) for (auto [c,d] : single) sum.emplace_back(a+c,b+d);
    // The X and Y children enter each split bin through their sum.
    const auto pairs = pareto(sum);
    std::cout << "pairs " << pairs.size() << '\n';
    constexpr int step = 800;
    constexpr int total = denominator*denominator;
    std::vector<int> bins(total/step+1, std::numeric_limits<int>::max());
    long long iterations = 0;
    for (auto p : single) for (auto m : single) for (auto x : single) {
        for (auto e : pairs) for (auto o : pairs) {
            const std::array<Risk,5> children{p,m,x,e,o};
            const std::array<int,5> symbol{0,1,2,3,5};
            const auto generic_max = [&](const auto& laws, bool miss) {
                int result = 0;
                for (const auto& law : laws) {
                    int value = 0;
                    for (std::size_t i=0; i<children.size(); ++i) {
                        value += law[symbol[i]] * (miss ? children[i].second : children[i].first);
                    }
                    result = std::max(result,value);
                }
                return result;
            };
            const int a=generic_max(nulls,false), b=generic_max(signals,true);
            assert(a%step == 0);
            auto& val = bins[a/step];
            val = std::min(val,b);
            ++iterations;
        }
    }
    std::vector<Risk> base;
    for (int i=0; i<static_cast<int>(bins.size()); ++i)
        if (bins[i] != std::numeric_limits<int>::max()) base.emplace_back(i*step,bins[i]);
    const auto nontail = pareto(base);
    std::cout << "joint " << iterations << ' ' << nontail.size() << '\n';
    // The nonjoint contribution is an independent Minkowski summand.
    std::vector<Risk> vertices;
    for (auto [a,b] : lower_hull(nontail))
        for (auto [c,d] : lower_hull(pairs)) vertices.emplace_back(a+360*c,b+360*d);
    for (auto [a,b] : lower_hull(vertices)) std::cout << "H2 " << a << ' ' << b << '\n';
}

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

int parse_nonnegative(std::string_view arg) {
    int value = -1;
    const auto result = std::from_chars(arg.data(), arg.data() + arg.size(), value);
    assert(result.ec == std::errc{} && result.ptr == arg.data() + arg.size() && value >= 0);
    return value;
}

int main(int argc, char** argv) {
    if (argc == 1) {
        print_hulls();
        return 0;
    }
    // Start with the terminal support, then visit prefix slots in reverse.
    // After the tail length, read (bank, length) runs in chronological order.
    assert(argc >= 4 && argc % 2 == 0);
    const int tail = parse_nonnegative(argv[1]);
    assert(tail == 1 || tail == 2);
    std::vector<std::pair<int, int>> runs;
    int prefix_count = 0;
    for (int arg = 2; arg < argc; arg += 2) {
        const int bank = parse_nonnegative(argv[arg]);
        const int length = parse_nonnegative(argv[arg + 1]);
        assert(bank < 4 && length > 0 && length <= 1293 - tail - prefix_count);
        runs.emplace_back(bank, length);
        prefix_count += length;
    }
    assert(prefix_count >= 5);

    int radius, count;
    assert(std::cin >> radius >> count);
    assert(radius == 16000 && count == 1901);
    int pad = 0;
    std::array<std::vector<Action>, 4> banks;
    for (auto& bank : banks) bank = read_actions(count, radius, pad);
    const int center = radius + pad;
    const int last = pad + 2 * radius;
    std::vector<Cell> previous(2 * center + 1), next(previous.size());
    for (int state = pad; state <= last; ++state) {
        assert(std::cin >> previous[state] && previous[state] <= unit);
    }
    assert(std::cin >> std::ws && std::cin.eof());

    int time = 0;
    for (auto it = runs.rbegin(); it != runs.rend(); ++it) {
        const auto [bank, length] = *it;
        const auto& actions = banks[bank];
        for (int layer = 0; layer < length; ++layer) {
            for (int state = pad; state <= last; ++state) {
                const auto value = [&](int index) {
                    Wide sum = 0;
                    for (const auto atom : actions[index]) {
                        sum += Wide(atom.weight) * previous[state + atom.shift];
                    }
                    return sum;
                };
                // Every compared action is admissible, regardless of search coverage.
                int lo = 0, hi = count - 1;
                Wide best = 0;
                while (hi - lo > 8) {
                    const int first = lo + (hi - lo) / 3;
                    const int second = hi - (hi - lo) / 3;
                    const auto x = value(first), y = value(second);
                    best = std::max({best, x, y});
                    if (x < y) lo = first + 1;
                    else if (x > y) hi = second - 1;
                    else { lo = first; hi = second; }
                }
                for (int i = lo; i <= hi; ++i) best = std::max(best, value(i));
                next[state] = static_cast<Cell>(best / unit);
            }
            previous.swap(next);
            if (++time >= prefix_count - 4) {
                std::cout << time + tail << ' ' << previous[center + 2] << '\n';
            }
        }
    }
}
