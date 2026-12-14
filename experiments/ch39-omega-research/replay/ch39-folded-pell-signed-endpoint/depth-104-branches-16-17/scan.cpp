// Depth-104 residual partition. Dyadic state arithmetic follows the depth-101 scan.
#include <algorithm>
#include <array>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <fstream>
#include <string>
#include <string_view>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;
using Count = std::uint64_t;
constexpr Int unit = Int{1} << 48;
constexpr unsigned prefix_length = 30;
constexpr unsigned suffix_length = 74;
constexpr unsigned contexts = 40;
constexpr unsigned depth = 104;

struct Box { Int lo, hi; };
constexpr Box one{unit, unit};
constexpr Box zero{0, 0};
constexpr Int transverse_limit = (unit * 137 + 9999) / 10000;
constexpr Box k_domain{0, unit/16};
constexpr Box t_domain{0, transverse_limit};
constexpr Box h_domain{-transverse_limit, transverse_limit};

Int narrow(Wide value) {
    assert(value >= std::numeric_limits<Int>::min() && value <= std::numeric_limits<Int>::max());
    return static_cast<Int>(value);
}

Box operator+(Box a, Box b) {
    return {narrow(Wide(a.lo)+b.lo), narrow(Wide(a.hi)+b.hi)};
}

Box operator-(Box a) { return {-a.hi, -a.lo}; }
Box operator-(Box a, Box b) { return a + (-b); }

Int lower_product(Wide value) { return narrow(value >> 48); }
Int upper_product(Wide value) { return narrow(-((-value) >> 48)); }

Box operator*(Box a, Box b) {
    if (a.lo >= 0 && b.lo >= 0)
        return {lower_product(Wide(a.lo)*b.lo), upper_product(Wide(a.hi)*b.hi)};
    const auto [lo, hi] = std::minmax({Wide(a.lo)*b.lo, Wide(a.lo)*b.hi,
                                       Wide(a.hi)*b.lo, Wide(a.hi)*b.hi});
    return {lower_product(lo), upper_product(hi)};
}

Int divide_down(Int value, Int divisor) {
    assert(divisor > 0);
    const Wide scaled = Wide(value)*unit;
    return narrow((scaled - (value < 0 ? divisor-1 : 0)) / divisor);
}

Int divide_up(Int value, Int divisor) { return -divide_down(-value, divisor); }

Box operator/(Box a, Box b) {
    return {divide_down(a.lo, a.lo < 0 ? b.lo : b.hi),
            divide_up(a.hi, a.hi < 0 ? b.hi : b.lo)};
}

Box square(Box a) {
    const Wide x = Wide(a.lo)*a.lo, y = Wide(a.hi)*a.hi;
    return {a.lo <= 0 && a.hi >= 0 ? 0 : lower_product(std::min(x,y)),
            upper_product(std::max(x,y))};
}

Box meet(Box a, Box b) {
    const Box out{std::max(a.lo,b.lo), std::min(a.hi,b.hi)};
    assert(out.lo <= out.hi);
    return out;
}

bool disjoint(Box a, Box b) { return a.hi < b.lo || b.hi < a.lo; }

Box blend(Box p, Box a, Box b) {
    const auto mix = [](Int w, Int x, Int y) { return Wide(unit-w)*x + Wide(w)*y; };
    return {lower_product(std::min(mix(p.lo,a.lo,b.lo),mix(p.hi,a.lo,b.lo))),
            upper_product(std::max(mix(p.lo,a.hi,b.hi),mix(p.hi,a.hi,b.hi)))};
}

Box mobius(Box e, Box q) {
    // (e+q)/(1+eq) increases in e and q inside (-1,1)^2.
    assert(e.lo > 0 && e.hi < unit && q.lo > -unit && q.hi < unit);
    const Box low_e{e.lo, e.lo}, low_q{q.lo, q.lo};
    const Box high_e{e.hi, e.hi}, high_q{q.hi, q.hi};
    return {((low_e+low_q)/(one+low_e*low_q)).lo,
            ((high_e+high_q)/(one+high_e*high_q)).hi};
}

struct State { Box ratio, k, t, h; };
struct Move { unsigned next; Box gain; };
using Union = std::vector<Box>;
using CellCount = std::array<Count, 31>;

bool hits(Box ratio, const Union& cover) {
    const auto found = std::lower_bound(cover.begin(), cover.end(), ratio.lo,
                                       [](Box x, Int lo) { return x.hi < lo; });
    return found != cover.end() && found->lo <= ratio.hi;
}

void merge(Union& values) {
    std::sort(values.begin(), values.end(), [](Box a, Box b) { return a.lo < b.lo; });
    std::size_t size = 0;
    for (const Box next : values) {
        if (size && next.lo <= values[size-1].hi)
            values[size-1].hi = std::max(values[size-1].hi, next.hi);
        else
            values[size++] = next;
    }
    values.resize(size);
}

struct Chart {
    Box c, e, terminal;
    State step(State s, unsigned row) const {
        const Box rr = square(s.ratio);
        const Box den_p = one+rr;
        const Box p{divide_down(rr.lo,den_p.lo), divide_up(rr.hi,den_p.hi)};
        Box a = one, d = c, j = s.t, g = s.h, ratio = s.ratio*c;
        if (row != 2) {
            const Box h = row == 0 ? s.h : -s.h;
            const Box u = one+e*s.t, v = one+e*h;
            a = (one-e)/u;
            d = v/u;
            j = mobius(e,s.t);
            g = mobius(e,h);
            ratio = s.ratio*(v/(one-e));
        }
        const Box mass = one-s.k;
        const Box d2 = square(d);
        const Box den = one+mass*blend(p,square(a),d2);
        const Box next_k = square((one+one)/den-one);
        const Box next_t = (square(j)+square(g)*(mass*p*d2))/den;
        const Box next_h = row == 1 ? -(j*g) : j*g;
        return {ratio, meet(next_k,k_domain), meet(next_t,t_domain), meet(next_h,h_domain)};
    }
};

struct Tail {
    std::string word;
    std::array<Box, contexts> inlet;
};

struct Branch {
    unsigned n, centers;
    std::string word;
    Count mass;
    State cut;
    unsigned tail_index;
    unsigned leading;
    std::array<std::vector<State>, contexts> tight;
};

struct Entry {
    Box inlet;
    unsigned id;
};

struct Cell {
    Union ratios;
    std::vector<Entry> leaves;
};

using Layer = std::array<std::array<Cell, contexts>, prefix_length+1>;

Count mass(unsigned n, unsigned centers) {
    if (centers > n)
        return 0;
    Count binomial = 1;
    for (unsigned i = 1; i <= centers; ++i)
        binomial = binomial * (n - i + 1) / i;
    return binomial << (n - centers);
}

Box read_box() {
    Box result;
    std::cin >> result.lo >> result.hi;
    assert(std::cin && result.lo <= result.hi);
    return result;
}

struct Scan {
    Chart chart;
    std::array<std::array<Move,3>,contexts> moves;
    std::array<Tail,29> tails;
    std::vector<Branch> branches;
    std::vector<Layer> layers{prefix_length+1};
    std::array<CellCount,prefix_length+1> count{};
    std::array<CellCount,prefix_length+1> leaf_count{};
    unsigned from, to, last = 0;
    Count expected_full = 0;

    void read() {
        chart.c = read_box();
        chart.e = read_box();
        chart.terminal = read_box();
        Count whole;
        std::cin >> whole;
        assert(whole == 5970842830744821ULL);

        for (auto& row : moves)
            for (auto& move : row) {
                std::cin >> move.next;
                assert(std::cin && move.next < contexts);
                move.gain = read_box();
                assert(move.gain.lo > 0);
            }
        for (auto& tail : tails) {
            unsigned mask;
            std::cin >> tail.word >> mask;
            assert(std::cin && tail.word.size() == suffix_length && mask);
            for (auto& interval : tail.inlet) {
                interval = read_box();
                assert(interval.lo > 0);
            }
        }
        unsigned size;
        std::cin >> size;
        assert(std::cin && size == 7068);
        branches.resize(size);
        Count total = 0;
        for (Branch& branch : branches) {
            std::cin >> branch.n >> branch.centers >> branch.word >> branch.mass;
            assert(std::cin && branch.word.size() + branch.n == depth);
            assert(branch.centers + std::count(branch.word.begin(), branch.word.end(), '3') == 35);
            assert(branch.mass == mass(branch.n,branch.centers));
            branch.cut = {read_box(), read_box(), read_box(), read_box()};
            branch.leading = prefix_length - branch.n;
            const auto tail = std::find_if(tails.begin(), tails.end(), [&](const Tail& next) {
                return std::string_view(branch.word).substr(branch.leading) == next.word;
            });
            assert(tail != tails.end() && branch.cut.ratio.lo > 0);
            branch.tail_index = tail - tails.begin();
            total += branch.mass;
        }
        assert(total == 874760781920800ULL);
        std::string extra;
        assert(!(std::cin >> extra));
    }

    void cover() {
        for (unsigned id = from; id < to; ++id) {
            Branch& branch = branches[id];
            last = std::max(last, branch.n);
            expected_full += branch.mass;
            ++leaf_count[branch.n][branch.centers];
            for (unsigned context = 0; context < contexts; ++context) {
                unsigned next = context;
                std::vector<Box> gains;
                for (unsigned j = 0; j < branch.leading; ++j) {
                    const Move& move = moves[next][branch.word[j]-'1'];
                    gains.push_back(move.gain);
                    next = move.next;
                }
                Box inlet = tails[branch.tail_index].inlet[next];
                for (auto g = gains.rbegin(); g != gains.rend(); ++g)
                    inlet = inlet / *g;
                if (!disjoint(inlet, branch.cut.ratio)) {
                    inlet = meet(inlet,branch.cut.ratio);
                    const auto& tight = branch.tight[context];
                    if (!tight.empty()) {
                        if (disjoint(inlet,tight.front().ratio))
                            continue;
                        inlet = meet(inlet,tight.front().ratio);
                    }
                    auto& cell = layers[branch.n][branch.centers][context];
                    cell.leaves.push_back({inlet, id});
                    cell.ratios.push_back(inlet);
                }
            }
        }

        for (int n = last; n >= 0; --n)
            for (unsigned centers = 0; centers <= unsigned(n); ++centers) {
                count[n][centers] = leaf_count[n][centers];
                if (unsigned(n) < last)
                    count[n][centers] += 2*count[n+1][centers] + count[n+1][centers+1];
                if (!count[n][centers])
                    continue;
                for (unsigned context = 0; context < contexts; ++context) {
                    auto& cell = layers[n][centers][context];
                    if (unsigned(n) < last)
                        for (unsigned row = 0; row < 3; ++row) {
                            const Move move = moves[context][row];
                            const auto& child = layers[n+1][centers + (row == 2)][move.next];
                            for (const Box box : child.ratios)
                                cell.ratios.push_back(box/move.gain);
                        }
                    merge(cell.ratios);
                }
            }
        assert(count[0][0] == expected_full);
    }

};

constexpr unsigned outer_depth = 5;
constexpr unsigned midpoint = 18;
constexpr unsigned parts = 243;
constexpr unsigned prior_first = 16;
constexpr unsigned max_selected_branches = 2;
using Weights = std::array<Count, max_selected_branches>;

struct Counts {
    Count old_ratio = 0;
    Count old_cell = 0;
    Count new_through_midpoint = 0;
    Count new_after_midpoint = 0;
    Count new_branch_cut = 0;
    Count new_fixed_suffix = 0;
    Count new_terminal = 0;
    Count unresolved = 0;

    Count sum() const {
        return old_ratio + old_cell + new_through_midpoint + new_after_midpoint +
               new_branch_cut + new_fixed_suffix + new_terminal + unresolved;
    }
};

Int separation(Box left, Box right) {
    return std::max(left.lo-right.hi, right.lo-left.hi);
}

bool clip(State& state, const State& bound) {
    if (disjoint(state.ratio,bound.ratio) || disjoint(state.k,bound.k) ||
        disjoint(state.t,bound.t) || disjoint(state.h,bound.h))
        return false;
    state = {meet(state.ratio,bound.ratio), meet(state.k,bound.k),
             meet(state.t,bound.t), meet(state.h,bound.h)};
    return true;
}

struct Audit {
    Scan prior{}, tighter{};
    std::array<std::string,parts> closed;
    std::array<std::array<Weights,prefix_length+1>,prefix_length+1> ownership{};
    std::array<Counts,max_selected_branches> counts{};
    struct Candidate {
        unsigned branch;
        std::string word;
        Box ratio;
    };
    std::vector<Candidate> candidates;
    std::array<Count,midpoint+1> histogram{};
    unsigned part = 0;
    Count passed_cells = 0;
    unsigned matched_closed = 0;

    void read(const char* closed_path, const char* cuts_path) {
        prior.read();
        prior.from = prior_first;
        prior.to = prior.branches.size();
        prior.cover();
        tighter.chart = prior.chart;
        tighter.branches = prior.branches;
        tighter.moves = prior.moves;
        tighter.tails = prior.tails;

        std::ifstream cells(closed_path);
        for (auto& word : closed) {
            cells >> word;
            assert(cells && word.size() == midpoint && word.find_first_not_of("123") == word.npos);
        }
        std::string extra;
        assert(!(cells >> extra));

        std::ifstream cuts(cuts_path);
        cuts >> tighter.from >> tighter.to;
        assert(cuts && ((tighter.from == 16 && tighter.to == 18) ||
                        (tighter.from == 18 && tighter.to == 19) ||
                        (tighter.from == 19 && tighter.to == 20)));
        auto read_interval = [&cuts]() {
            Box b;
            cuts >> b.lo >> b.hi;
            assert(cuts && b.lo <= b.hi);
            return b;
        };
        for (unsigned id = tighter.from; id < tighter.to; ++id) {
            unsigned label, length;
            cuts >> label >> length;
            auto& branch = tighter.branches[id];
            assert(cuts && label == id && length == branch.word.size() && branch.n >= midpoint);
            for (unsigned context = 13; context < contexts; ++context)
                for (unsigned i = 0; i <= length; ++i)
                    branch.tight[context].push_back(
                        {read_interval(),read_interval(),read_interval(),read_interval()});
            for (unsigned depth = outer_depth; depth <= branch.n; ++depth)
                for (unsigned centers = 0; centers <= branch.centers; ++centers)
                    ownership[depth][centers][id-tighter.from] =
                        mass(branch.n-depth,branch.centers-centers);
        }
        assert(!(cuts >> extra));
        tighter.cover();
    }

    void add(const Weights& weights, Count Counts::*field) {
        for (unsigned i = 0; i < counts.size(); ++i)
            counts[i].*field += weights[i];
    }

    void verify_suffix(State state, unsigned context, unsigned id, const std::string& prefix) {
        const auto& branch = tighter.branches[id];
        auto& tally = counts[id-tighter.from];
        if (!clip(state,branch.cut)) {
            ++tally.new_branch_cut;
            return;
        }
        const auto& bounds = branch.tight[context];
        assert(bounds.size() == branch.word.size()+1);
        for (unsigned row = 0; row < branch.word.size(); ++row) {
            if (!clip(state,bounds[row])) {
                ++tally.new_fixed_suffix;
                return;
            }
            state = tighter.chart.step(state,branch.word[row]-'1');
        }
        if (separation(state.ratio,tighter.chart.terminal) > 0)
            ++tally.new_terminal;
        else {
            ++tally.unresolved;
            candidates.push_back({id, prefix + branch.word, state.ratio});
        }
    }

    void extend(State state, unsigned context, unsigned centers, std::string& word) {
        const unsigned depth = word.size();
        auto remaining = ownership[depth][centers];
        const auto& weights = ownership[depth][centers];
        if (weights[0] + weights[1] == 0)
            return;
        const auto& cell = tighter.layers[depth][centers][context];
        if (!hits(state.ratio,cell.ratios)) {
            add(weights,&Counts::new_after_midpoint);
            return;
        }
        for (unsigned id = tighter.from; id < tighter.to; ++id) {
            const unsigned i = id - tighter.from;
            if (!weights[i] || depth != tighter.branches[id].n)
                continue;
            assert(weights[i] == 1);
            remaining[i] = 0;
            const auto leaf = std::find_if(cell.leaves.begin(),cell.leaves.end(),
                                           [id](const Entry& item) { return item.id == id; });
            if (leaf == cell.leaves.end() || disjoint(leaf->inlet,state.ratio))
                ++counts[i].new_after_midpoint;
            else
                verify_suffix(state,context,id,word);
        }
        if (remaining[0] + remaining[1] == 0)
            return;
        for (unsigned row = 0; row < 3; ++row) {
            word.push_back('1'+row);
            extend(tighter.chart.step(state,row),tighter.moves[context][row].next,
                   centers+(row == 2),word);
            word.pop_back();
        }
    }

    void midpoint_walk(State state, unsigned context, unsigned centers,
                       std::string& word, bool passes_new) {
        const unsigned depth = word.size();
        if (!hits(state.ratio,prior.layers[depth][centers][context].ratios)) {
            add(ownership[depth][centers],&Counts::old_ratio);
            return;
        }
        passes_new = passes_new && hits(state.ratio,tighter.layers[depth][centers][context].ratios);
        if (depth == midpoint) {
            if (passed_cells++ == 0)
                assert(word == closed[part]);
            if (word == closed[part]) {
                ++matched_closed;
                add(ownership[depth][centers],&Counts::old_cell);
                return;
            }
            ++histogram[centers];
            if (passes_new)
                extend(state,context,centers,word);
            else
                add(ownership[depth][centers],&Counts::new_through_midpoint);
            return;
        }
        for (unsigned row = 0; row < 3; ++row) {
            word.push_back('1'+row);
            midpoint_walk(prior.chart.step(state,row),prior.moves[context][row].next,
                          centers+(row == 2),word,passes_new);
            word.pop_back();
        }
    }

    void run(const std::vector<unsigned>& groups) {
        for (const unsigned group : groups) {
            part = group;
            counts = {};
            candidates.clear();
            histogram = {};
            passed_cells = 0;
            matched_closed = 0;
            std::string word(outer_depth,'1');
            unsigned digits = part;
            for (unsigned i = outer_depth; i > 0; --i) {
                word[i-1] += digits%3;
                digits /= 3;
            }
            State state{{3*unit/4,3*unit/4},zero,zero,zero};
            unsigned context = 0, centers = 0;
            for (const char row : word) {
                state = prior.chart.step(state,row-'1');
                context = prior.moves[context][row-'1'].next;
                centers += row == '3';
            }
            midpoint_walk(state,context,centers,word,true);
            assert(matched_closed == 1);

            std::cout << "part " << part << " cells " << closed[part];
            for (const Count bin : histogram)
                std::cout << ' ' << bin;
            std::cout << '\n';
            for (unsigned id = tighter.from; id < tighter.to; ++id) {
                const unsigned i = id - tighter.from;
                const auto& result = counts[i];
                assert(result.sum() == ownership[outer_depth][centers][i]);
                Count residual = 0;
                for (unsigned j = 0; j <= midpoint; ++j)
                    residual += histogram[j]*ownership[midpoint][j][i];
                assert(result.old_ratio+result.old_cell+residual == result.sum());
                std::cout << "branch " << id << ' ' << result.sum()
                          << ' ' << result.old_ratio << ' ' << result.old_cell << ' ' << residual
                          << ' ' << result.new_through_midpoint << ' ' << result.new_after_midpoint
                          << ' ' << result.new_branch_cut << ' ' << result.new_fixed_suffix
                          << ' ' << result.new_terminal << ' ' << result.unresolved << '\n';
            }
            for (const auto& candidate : candidates)
                std::cout << "candidate " << candidate.branch << ' ' << candidate.word
                          << ' ' << candidate.ratio.lo << ' ' << candidate.ratio.hi << '\n';
        }
        std::cout << "complete " << groups.size() << '\n';
    }
};

unsigned read_part(std::string_view value) {
    unsigned part;
    const auto [end, error] = std::from_chars(value.data(), value.data()+value.size(), part);
    assert(error == std::errc{} && end == value.data()+value.size());
    return part;
}

int main(int argc,char** argv) {
    assert(argc >= 3);
    std::vector<unsigned> groups;
    if (argc == 3) {
        for (unsigned part = 0; part < parts; ++part)
            groups.push_back(part);
    }
    for (int i = 3; i < argc; ++i) {
        const unsigned part = read_part(argv[i]);
        assert(part < parts && (groups.empty() || groups.back() < part));
        groups.push_back(part);
    }
    Audit audit;
    audit.read(argv[1],argv[2]);
    audit.run(groups);
}
