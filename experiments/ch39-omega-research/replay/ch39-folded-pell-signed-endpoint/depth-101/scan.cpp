// Depth 101, physical root 0, accepting tag 10. All bounds are dyadic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;
using Count = std::uint64_t;
constexpr Int unit = Int{1} << 48;
constexpr unsigned split = 13;
constexpr unsigned prefix_length = 27;
constexpr unsigned suffix_length = 74;
constexpr unsigned contexts = 40;
constexpr unsigned tags = 16;
constexpr unsigned target_tag = 10;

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
struct Suffix {
    std::string word;
    unsigned mask;
    std::array<Box,contexts> inlet;
};
using Union = std::vector<Box>;
struct Cell { Union ratios; Count count = 0; };
using Layer = std::array<std::array<Cell,tags>,contexts>;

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

struct Scan {
    Box c, e, terminal;
    Count expected;
    std::array<std::array<unsigned,3>,tags> dfa;
    std::array<std::array<Move,3>,contexts> moves;
    std::array<Suffix,29> suffixes;
    std::array<Layer,prefix_length-split+1> right;
    std::array<Count,prefix_length+1> visited{}, survived{};
    Count charged = 0, inlet_hits = 0, terminal_hits = 0;
    Int min_gap = std::numeric_limits<Int>::max();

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

    static Box read_box() {
        Box result;
        std::cin >> result.lo >> result.hi;
        assert(std::cin && 0 < result.lo && result.lo <= result.hi);
        return result;
    }

    unsigned follow(const std::string& word, unsigned start) const {
        for (const char letter : word) {
            assert('1' <= letter && letter <= '3');
            start = dfa[start][letter-'1'];
        }
        return start;
    }

    void read() {
        c = read_box();
        e = read_box();
        terminal = read_box();
        std::cin >> expected;
        for (auto& transition : dfa)
            for (auto& tag : transition) {
                std::cin >> tag;
                assert(std::cin && tag < tags);
            }
        for (auto& transitions : moves)
            for (auto& move : transitions) {
                std::cin >> move.next;
                assert(std::cin && move.next < contexts);
                move.gain = read_box();
            }
        for (auto& suffix : suffixes) {
            std::cin >> suffix.word >> suffix.mask;
            assert(std::cin && suffix.word.size() == suffix_length);
            unsigned mask = 0;
            for (unsigned tag = 0; tag < tags; ++tag)
                if (follow(suffix.word,tag) == target_tag)
                    mask |= 1u << tag;
            assert(mask == suffix.mask);
            for (auto& box : suffix.inlet)
                box = read_box();
        }
        std::string extra;
        assert(!(std::cin >> extra));
    }

    void cover() {
        for (unsigned context = 0; context < contexts; ++context)
            for (unsigned tag = 0; tag < tags; ++tag) {
                Cell& cell = right[0][context][tag];
                for (const Suffix& suffix : suffixes)
                    if (suffix.mask & (1u << tag)) {
                        cell.ratios.push_back(suffix.inlet[context]);
                        ++cell.count;
                    }
                merge(cell.ratios);
            }
        for (unsigned n = 1; n < right.size(); ++n)
            for (unsigned context = 0; context < contexts; ++context)
                for (unsigned tag = 0; tag < tags; ++tag) {
                    Cell& cell = right[n][context][tag];
                    for (unsigned row = 0; row < 3; ++row) {
                        const Move& move = moves[context][row];
                        const Cell& child = right[n-1][move.next][dfa[tag][row]];
                        cell.count += child.count;
                        for (const Box box : child.ratios)
                            cell.ratios.push_back(box/move.gain);
                    }
                    merge(cell.ratios);
                }
    }

    void finish(State s, unsigned context, unsigned tag, const std::string& prefix) {
        for (const Suffix& suffix : suffixes) {
            if (!(suffix.mask & (1u << tag)))
                continue;
            ++charged;
            if (disjoint(s.ratio, suffix.inlet[context]))
                continue;
            ++inlet_hits;
            State next = s;
            for (const char letter : suffix.word)
                next = step(next, letter-'1');
            const std::string word = prefix+suffix.word;
            assert(word.size() == 101 && follow(word,0) == target_tag);
            const Int gap = std::max(terminal.lo-next.ratio.hi, next.ratio.lo-terminal.hi);
            min_gap = std::min(min_gap,gap);
            terminal_hits += (gap <= 0);
            std::cout << "candidate " << word << ' ' << next.ratio.lo << ' '
                      << next.ratio.hi << '\n';
        }
    }

    void visit(State s, unsigned context, unsigned tag, std::string& prefix) {
        const unsigned length = prefix.size();
        ++visited[length];
        if (length >= split) {
            const Cell& cell = right[prefix_length-length][context][tag];
            if (!hits(s.ratio,cell.ratios)) {
                charged += cell.count;
                return;
            }
        }
        ++survived[length];
        if (length == prefix_length) {
            finish(s,context,tag,prefix);
            return;
        }
        for (unsigned row = 0; row < 3; ++row) {
            prefix.push_back('1'+row);
            visit(step(s,row), moves[context][row].next, dfa[tag][row], prefix);
            prefix.pop_back();
        }
    }

    void run() {
        cover();
        std::string prefix;
        const State seed{{3*unit/4,3*unit/4},zero,zero,zero};
        visit(seed,0,0,prefix);
        assert(charged == expected);
        std::cout << "grid " << unit << "\nmidpoint " << split << '\n';
        for (unsigned i = 0; i <= prefix_length; ++i)
            std::cout << "layer " << i << ' ' << visited[i] << ' ' << survived[i] << '\n';
        std::cout << "charged " << charged << "\ninlet_hits " << inlet_hits
                  << "\nterminal_hits " << terminal_hits << '\n'
                  << "minimum_terminal_gap " << min_gap << '\n';
    }
};

int main() {
    Scan scan{};
    scan.read();
    scan.run();
}
