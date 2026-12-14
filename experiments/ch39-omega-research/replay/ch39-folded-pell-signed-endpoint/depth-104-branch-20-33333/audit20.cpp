#include "scanner-kernel.hpp"

#include <numeric>

constexpr unsigned branch_id = 20;
constexpr unsigned free_rows = 24;
constexpr unsigned target_threes = 11;
constexpr unsigned suffix_rows = depth - free_rows;
constexpr unsigned group = 242;
constexpr std::string_view fixed_prefix = "33333";

using RowCounts = std::array<Count, free_rows + 1>;
using SuffixCounts = std::array<Count, suffix_rows>;
using Cover = std::array<std::array<std::array<Union, contexts>, target_threes + 1>,
                         free_rows + 1>;
using SuffixBoxes = std::array<std::array<State, suffix_rows + 1>, contexts>;

Count completions(unsigned rows, unsigned threes) {
    if (threes > target_threes)
        return 0;
    return mass(free_rows - rows, target_threes - threes);
}

template <std::size_t size>
Count total(const std::array<Count, size>& counts) {
    return std::accumulate(counts.begin(), counts.end(), Count{0});
}

template <std::size_t size>
void emit(const char* key, const std::array<Count, size>& counts) {
    std::cout << key;
    for (const Count count : counts)
        std::cout << ' ' << count;
    std::cout << '\n';
}

struct Node {
    State state{{3 * unit / 4, 3 * unit / 4}, zero, zero, zero};
    unsigned ctx = 0;
    unsigned threes = 0;
};

Node advance(const Scan& scan, Node node, unsigned row) {
    return {scan.chart.step(node.state, row), scan.moves[node.ctx][row].next,
            node.threes + (row == 2)};
}

struct Inherited {
    const Scan& scan;
    const std::string closed;
    std::array<std::vector<Count>, midpoint + 1> owned;
    std::array<Count, midpoint + 1> histogram{}, ratio_rejections{};
    Count midpoint_rejections = 0;
    bool saw_closed = false;

    Inherited(const Scan& scan, const std::string& closed) : scan(scan), closed(closed) {
        unsigned prefixes = 1;
        for (unsigned rows = outer_depth; rows <= midpoint; ++rows) {
            owned[rows].resize(prefixes);
            prefixes *= 3;
        }
    }

    Count visit(Node node, std::string& word, unsigned id) {
        const unsigned rows = word.size();
        const Count words = completions(rows, node.threes);
        if (!hits(node.state.ratio, scan.layers[rows][node.threes][node.ctx].ratios)) {
            ratio_rejections[rows] += words;
            return 0;
        }
        if (rows == midpoint) {
            if (word == closed) {
                assert(!saw_closed);
                saw_closed = true;
                midpoint_rejections = words;
                return 0;
            }
            ++histogram[node.threes];
            return owned[rows][id] = words;
        }
        Count surviving = 0;
        for (unsigned row = 0; row < 3; ++row) {
            word.push_back('1' + row);
            surviving += visit(advance(scan, node, row), word, 3 * id + row);
            word.pop_back();
        }
        return owned[rows][id] = surviving;
    }
};

// Back-propagate each child union into its parent one layer at a time.
Cover make_cover(const Scan& scan, const SuffixBoxes& boxes) {
    Cover result;
    for (unsigned context = 13; context < contexts; ++context)
        result[free_rows][target_threes][context].push_back(boxes[context][0].ratio);
    for (unsigned rows = free_rows - 1; rows >= outer_depth; --rows) {
        for (unsigned threes = 0; threes <= std::min(rows, target_threes); ++threes) {
            for (unsigned context = 13; context < contexts; ++context) {
                auto& cover = result[rows][threes][context];
                for (unsigned row = 0; row < 3; ++row) {
                    const unsigned child_count = threes + (row == 2);
                    if (!completions(rows + 1, child_count))
                        continue;
                    const auto [next, gain] = scan.moves[context][row];
                    for (const Box interval : result[rows + 1][child_count][next])
                        cover.push_back(interval / gain);
                }
                merge(cover);
            }
        }
    }
    return result;
}

struct TerminalAudit {
    const Scan& scan;
    const Inherited& inherited;
    const Cover& cover;
    const SuffixBoxes& suffix_boxes;
    const std::string& suffix;
    const bool clip_hull;
    RowCounts free_gross{}, free_owned{};
    SuffixCounts suffix_gross{}, suffix_owned{};
    std::array<Count, 16> failed_coordinates{};
    Count visited = 0, steps = 0, reached_terminal = 0, terminal_disjoint = 0;
    Count terminal_overlaps = 0, owned_at_terminal = 0;

    void traverse_suffix(Node node, bool owned) {
        const auto& boxes = suffix_boxes[node.ctx];
        for (unsigned i = 0; i < suffix.size(); ++i) {
            auto& state = node.state;
            const State bound = boxes[i];
            const unsigned mask = disjoint(state.ratio, bound.ratio)
                                | (disjoint(state.k, bound.k) << 1)
                                | (disjoint(state.t, bound.t) << 2)
                                | (disjoint(state.h, bound.h) << 3);
            if (mask) {
                ++suffix_gross[i];
                suffix_owned[i] += owned;
                ++failed_coordinates[mask];
                return;
            }
            state = {meet(state.ratio, bound.ratio), meet(state.k, bound.k),
                     meet(state.t, bound.t), meet(state.h, bound.h)};
            node = advance(scan, node, suffix[i] - '1');
            ++steps;
        }
        ++reached_terminal;
        owned_at_terminal += owned;
        if (disjoint(node.state.ratio, scan.chart.terminal))
            ++terminal_disjoint;
        else
            ++terminal_overlaps;
    }

    void visit(Node node, unsigned rows, unsigned id, bool owned) {
        const Count words = completions(rows, node.threes);
        assert(words);
        ++visited;
        const Count eligible = rows <= midpoint ? inherited.owned[rows][id] : owned * words;
        assert(eligible <= words);
        const auto& admissible = cover[rows][node.threes][node.ctx];
        if (!hits(node.state.ratio, admissible)) {
            free_gross[rows] += words;
            free_owned[rows] += eligible;
            return;
        }
        if (rows == free_rows) {
            assert(words == 1);
            traverse_suffix(node, eligible != 0);
            return;
        }
        if (clip_hull) {
            node.state.ratio = meet(node.state.ratio,
                                    {admissible.front().lo, admissible.back().hi});
        }
        for (unsigned row = 0; row < 3; ++row) {
            if (completions(rows + 1, node.threes + (row == 2))) {
                const unsigned next_id = rows < midpoint ? 3 * id + row : 0;
                visit(advance(scan, node, row), rows + 1, next_id, eligible != 0);
            }
        }
    }
};

int main(int argc, char** argv) {
    assert(argc == 3 || (argc == 4 && std::string_view(argv[3]) == "no-hull"));
    Scan scan;
    scan.read();
    scan.from = prior_first;
    scan.to = scan.branches.size();
    scan.cover();

    std::ifstream cells(argv[1]);
    std::string closed;
    for (unsigned i = 0; i <= group; ++i)
        assert(cells >> closed);
    assert(closed == "333331111111111111");
    std::string extra;
    assert(!(cells >> extra));

    Node node;
    for (const char row : fixed_prefix)
        node = advance(scan, node, row - '1');
    Inherited inherited(scan, closed);
    std::string word(fixed_prefix);
    const Count residual = inherited.visit(node, word, 0);
    const Count gross = completions(outer_depth, node.threes);
    assert(inherited.saw_closed);
    assert(gross == total(inherited.ratio_rejections) + inherited.midpoint_rejections + residual);
    emit("inherited_histogram", inherited.histogram);
    emit("inherited_ratio_by_depth", inherited.ratio_rejections);
    std::cout << "ownership " << gross << ' ' << total(inherited.ratio_rejections) << ' '
              << inherited.midpoint_rejections << ' ' << residual << '\n';

    const Branch& branch = scan.branches.at(branch_id);
    assert(branch.n == free_rows && branch.centers == target_threes);
    std::ifstream input(argv[2]);
    unsigned first, past, label, length;
    assert(input >> first >> past >> label >> length);
    assert(first == branch_id && past == branch_id + 1 && label == branch_id);
    assert(length == suffix_rows && branch.word.size() == suffix_rows);
    auto read = [&input] {
        Box box;
        assert(input >> box.lo >> box.hi);
        assert(box.lo <= box.hi);
        return box;
    };
    SuffixBoxes boxes{};
    for (unsigned context = 13; context < contexts; ++context)
        for (auto& state : boxes[context])
            state = {read(), read(), read(), read()};
    assert(!(input >> extra));

    const Cover cover = make_cover(scan, boxes);
    TerminalAudit audit{scan, inherited, cover, boxes, branch.word, argc == 3};
    audit.visit(node, outer_depth, 0, false);
    assert(gross == total(audit.free_gross) + total(audit.suffix_gross) + audit.reached_terminal);
    assert(residual == total(audit.free_owned) + total(audit.suffix_owned) + audit.owned_at_terminal);
    assert(audit.reached_terminal == audit.terminal_disjoint + audit.terminal_overlaps);
    assert(total(audit.suffix_gross) == total(audit.failed_coordinates));
    emit("new_cover_gross_by_depth", audit.free_gross);
    emit("new_cover_owned_by_depth", audit.free_owned);
    emit("suffix_gross_by_offset", audit.suffix_gross);
    emit("suffix_owned_by_offset", audit.suffix_owned);
    emit("suffix_failure_coordinate_masks", audit.failed_coordinates);
    std::cout << "work " << audit.visited << ' ' << audit.steps << '\n';
    std::cout << "terminal " << audit.reached_terminal << ' ' << audit.terminal_disjoint << ' '
              << audit.terminal_overlaps << ' ' << audit.owned_at_terminal << '\n';
}
