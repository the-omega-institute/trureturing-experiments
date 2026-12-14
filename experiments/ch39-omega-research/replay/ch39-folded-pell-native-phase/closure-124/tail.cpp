#include "inputs/chart.inc"

struct Boundary {
    std::int64_t count = 0;
    Int gap = std::numeric_limits<Int>::max();
    Box interval{};
    std::string prefix;

    void observe(Int candidate_gap, Box candidate_interval, const std::string& candidate) {
        ++count;
        if (candidate_gap < gap || (candidate_gap == gap && candidate < prefix)) {
            gap = candidate_gap;
            interval = candidate_interval;
            prefix = candidate;
        }
    }
};

struct Census {
    const Chart& chart;
    const Edges& edges;
    const Box window;
    const std::string& suffix;
    const int z;
    const int u;
    std::array<std::array<std::array<Boundary, 3>, 3>, 16> counts{};

    void classify(const std::string& prefix) {
        assert(prefix.size() == 50 && std::count(prefix.begin(), prefix.end(), '3') == centers);
        int adjacent = 0, equal = 0, tag = 0, trailing = 0;
        State state{{3 * grid / 4, 3 * grid / 4}, zero, zero, zero};
        for (std::size_t index = 0; index < prefix.size(); ++index) {
            const char row = prefix[index];
            assert('1' <= row && row <= '3');
            if (index > 0 && row != '3' && prefix[index - 1] != '3') {
                ++adjacent;
                equal += row == prefix[index - 1];
            }
            trailing = row == '3' ? std::min(2, trailing + 1) : 0;
            tag = edges[tag][row - '1'];
            state = chart.step(state, row);
        }
        assert(adjacent == z && equal == u);
        for (char row : suffix)
            state = chart.step(state, row);

        const Box ratio = state.r;
        assert(0 < ratio.lo && ratio.lo <= ratio.hi);
        auto& branch = counts[tag][trailing];
        if (ratio.hi < window.lo)
            branch[0].observe(window.lo - ratio.hi, ratio, prefix);
        else if (ratio.lo > window.hi)
            branch[1].observe(ratio.lo - window.hi, ratio, prefix);
        else {
            branch[2].observe(0, ratio, prefix);
            std::cout << "overlap " << z << ' ' << u << ' ' << tag << ' ' << trailing
                      << ' ' << ratio.lo << ' ' << ratio.hi << ' ' << prefix << '\n';
        }
    }

#include "inputs/enumerate.inc"

    void report() const {
        for (std::size_t tag = 0; tag < counts.size(); ++tag) {
            for (std::size_t trailing = 0; trailing < counts[tag].size(); ++trailing) {
                for (std::size_t direction = 0; direction < counts[tag][trailing].size(); ++direction) {
                    const Boundary& boundary = counts[tag][trailing][direction];
                    if (boundary.count) {
                        std::cout << "branch " << z << ' ' << u << ' ' << tag << ' ' << trailing << ' '
                                  << direction << ' ' << boundary.count << ' ' << boundary.gap << ' '
                                  << boundary.interval.lo << ' ' << boundary.interval.hi << ' '
                                  << boundary.prefix << '\n';
                    }
                }
            }
        }
        std::cout << "done " << z << ' ' << u << std::endl;
    }
};

int follow(const Edges& edges, int tag, const std::string& word) {
    for (char row : word)
        tag = edges[tag][row - '1'];
    return tag;
}

int main() {
    Box c{}, e{}, window{};
    std::string suffix, exchange;
    assert(std::cin >> c.lo >> c.hi >> e.lo >> e.hi >> window.lo >> window.hi >> suffix >> exchange);
    assert(suffix.size() == 74 && std::count(suffix.begin(), suffix.end(), '3') == 25);
    assert(suffix.compare(0, 4, "1322") == 0 && exchange.size() == suffix.size());
    assert(suffix.find_first_not_of("123") == std::string::npos);
    for (std::size_t i = 0; i < suffix.size(); ++i)
        assert(exchange[i] == (suffix[i] == '3' ? '3' : '1' + '2' - suffix[i]));

    Edges edges{};
    for (auto& row : edges)
        for (int& end : row)
            assert((std::cin >> end) && 0 <= end && end < 16);
    std::set<int> reachable{0};
    for (int length = 0; length < 50; ++length) {
        std::set<int> next;
        for (int tag : reachable)
            next.insert(edges[tag].begin(), edges[tag].end());
        reachable.swap(next);
    }
    for (int tag : reachable)
        assert(follow(edges, tag, suffix) == 4 && follow(edges, tag, exchange) == 14);

    const Chart chart{c, e};
    int phase_count;
    assert((std::cin >> phase_count) && phase_count == 3);
    for (int i = 0; i < phase_count; ++i) {
        int z, u;
        assert(std::cin >> z >> u);
        Census census{chart, edges, window, suffix, z, u};
        census.enumerate();
        census.report();
    }
    std::string extra;
    assert(!(std::cin >> extra) && std::cin.eof());
}
