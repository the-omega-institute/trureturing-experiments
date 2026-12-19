// Branch-20-only traversal using the pinned outward interval primitives.
#include "scanner-kernel.hpp"

constexpr unsigned branch_id = 20;

void build_cover(Scan& scan, const Branch& branch) {
    for (unsigned ctx = 13; ctx < contexts; ++ctx) {
        auto& leaf = scan.layers[branch.n][branch.centers][ctx];
        leaf.ratios.push_back(branch.tight[ctx].front().ratio);
    }
    for (unsigned next_depth = branch.n; next_depth > outer_depth; --next_depth) {
        const unsigned current = next_depth - 1;
        for (unsigned centers = 0; centers <= std::min(current, branch.centers); ++centers) {
            for (unsigned ctx = 13; ctx < contexts; ++ctx) {
                auto& cover = scan.layers[current][centers][ctx].ratios;
                for (unsigned row = 0; row < 3; ++row) {
                    const Move move = scan.moves[ctx][row];
                    assert(move.next >= 13 && move.next < contexts);
                    const auto& child = scan.layers[next_depth][centers + (row == 2)][move.next];
                    for (Box ratio : child.ratios)
                        cover.push_back(ratio / move.gain);
                }
                merge(cover);
            }
        }
    }
}

struct Group {
    const Scan& scan;
    const Branch& branch;
    Counts counts{};
    Count suffix_steps = 0;
    Count visited = 0;
    Int minimum_terminal_gap = std::numeric_limits<Int>::max();

    void suffix(State state, unsigned context, const std::string& prefix) {
        const auto& bounds = branch.tight[context];
        assert(bounds.size() == branch.word.size() + 1);
        for (unsigned j = 0; j < branch.word.size(); ++j) {
            if (!clip(state, bounds[j])) {
                ++counts.new_fixed_suffix;
                return;
            }
            state = scan.chart.step(state, branch.word[j] - '1');
            ++suffix_steps;
        }
        const Int gap = separation(state.ratio, scan.chart.terminal);
        if (gap > 0) {
            ++counts.new_terminal;
            minimum_terminal_gap = std::min(minimum_terminal_gap, gap);
        } else {
            ++counts.unresolved;
            std::cout << "candidate " << prefix << branch.word << ' '
                      << state.ratio.lo << ' ' << state.ratio.hi << '\n';
        }
    }

    void walk(State state, unsigned context, unsigned centers, std::string& prefix) {
        const unsigned depth_now = prefix.size();
        assert(centers <= branch.centers);
        const Count completions = mass(branch.n - depth_now, branch.centers - centers);
        assert(completions > 0);
        ++visited;
        const auto& cell = scan.layers[depth_now][centers][context];
        if (!hits(state.ratio, cell.ratios)) {
            if (depth_now <= midpoint)
                counts.new_through_midpoint += completions;
            else
                counts.new_after_midpoint += completions;
            return;
        }
        if (depth_now == branch.n) {
            assert(completions == 1 && centers == branch.centers);
            assert(cell.ratios.size() == 1);
            suffix(state, context, prefix);
            return;
        }

        // The ratio at this node must belong to the successor union used above.
        // Keep its convex hull for the chart step, which takes a single interval.
        state.ratio = meet(state.ratio, {cell.ratios.front().lo, cell.ratios.back().hi});
        for (unsigned row = 0; row < 3; ++row) {
            const unsigned next_centers = centers + (row == 2);
            if (next_centers > branch.centers ||
                branch.centers - next_centers > branch.n - depth_now - 1)
                continue;
            prefix.push_back('1' + row);
            walk(scan.chart.step(state, row), scan.moves[context][row].next, next_centers, prefix);
            prefix.pop_back();
        }
    }

    void run() {
        std::string prefix = "33333";
        assert(prefix.size() == outer_depth);
        State state{{3 * unit / 4, 3 * unit / 4}, zero, zero, zero};
        unsigned context = 0, centers = 0;
        for (const char row : prefix) {
            state = scan.chart.step(state, row - '1');
            context = scan.moves[context][row - '1'].next;
            centers += row == '3';
        }
        walk(state, context, centers, prefix);
        const Count gross = mass(branch.n - outer_depth, branch.centers - centers);
        assert(counts.sum() == gross);
        std::cout << "group 242 " << prefix << ' ' << gross << ' '
                  << counts.new_through_midpoint << ' ' << counts.new_after_midpoint << ' '
                  << counts.new_fixed_suffix << ' '
                  << counts.new_terminal << ' ' << counts.unresolved << ' '
                  << visited << ' ' << suffix_steps << ' '
                  << (counts.new_terminal ? minimum_terminal_gap : 0) << '\n';
    }
};

int main(int argc, char** argv) {
    assert(argc == 2);
    Scan scan;
    scan.read();
    auto& branch = scan.branches[branch_id];
    assert(branch.n == 24 && branch.centers == 11);

    std::ifstream cuts(argv[1]);
    unsigned first, past, label, length;
    cuts >> first >> past >> label >> length;
    assert(cuts && first == branch_id && past == branch_id + 1 && label == branch_id);
    assert(length == branch.word.size());
    auto read_interval = [&cuts]() {
        Box out;
        cuts >> out.lo >> out.hi;
        assert(cuts && out.lo <= out.hi);
        return out;
    };
    for (unsigned ctx = 13; ctx < contexts; ++ctx) {
        for (unsigned row = 0; row <= length; ++row) {
            branch.tight[ctx].push_back(
                {read_interval(), read_interval(), read_interval(), read_interval()});
        }
    }
    std::string extra;
    assert(!(cuts >> extra));

    build_cover(scan, branch);
    Group{scan, branch}.run();
    std::cout << "complete 1\n";
}
