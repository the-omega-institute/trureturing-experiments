// Exact bounds on every full-rank choice of ten shores for four weight types.
// See contact-bases.md for the inequalities.  All arithmetic is integral.
//
// Build: c++ -O3 -std=c++20 contact-bases.cpp -o contact-bases
// Run:   ./contact-bases        (about a minute, 1 GB of memory)

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>

using Int = __int128;
constexpr int N = 11;
int checks = 0;

void require(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL %s\n", what);
        std::exit(1);
    }
    checks++;
}

struct Fraction {  // den > 0
    Int num, den;
    bool operator<(const Fraction& o) const { return num * o.den < o.num * den; }
    bool operator==(const Fraction& o) const { return num * o.den == o.num * den; }
};
const Fraction NEVER{1, 0};  // no slack is possible at all

Fraction reduced(Fraction x) {
    Int a = x.num < 0 ? -x.num : x.num, b = x.den;
    while (b) std::swap(a %= b, b);
    return {x.num / a, x.den / a};
}

Int size(Int x) { return x < 0 ? -x : x; }

struct Type {
    std::vector<int> weights;  // sorted, heaviest first
    int total = 0, heavy = 0;
    explicit Type(std::vector<int> w) : weights(std::move(w)) {
        total = std::accumulate(weights.begin(), weights.end(), 0);
        heavy = static_cast<int>(std::count(weights.begin(), weights.end(), weights[0]));
    }
    std::vector<int> shores() const {  // five-label sets of half the weight, lexicographic
        std::vector<int> out;
        for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) for (int c = b + 1; c < N; c++)
            for (int d = c + 1; d < N; d++) for (int e = d + 1; e < N; e++)
                if (2 * (weights[a] + weights[b] + weights[c] + weights[d] + weights[e]) == total)
                    out.push_back(1 << a | 1 << b | 1 << c | 1 << d | 1 << e);
        return out;
    }
};

// The matrix with rows (1, s_i) and the columns (alpha_i, z_i) of its inverse.
struct Basis {
    int64_t det = 0;        // common denominator, positive
    int64_t z[N][10] = {};  // det * z_i
    bool invert(const int* shore, const Type& t) {
        int64_t m[N][2 * N] = {};
        for (int i = 0; i < N; i++) {
            m[i][0] = 1;
            for (int k = 0; k < 10; k++) m[i][k + 1] = shore[k] >> i & 1 ? 1 : -1;
            m[i][N + i] = 1;
        }
        int64_t previous = 1;
        for (int c = 0; c < N; c++) {  // fraction-free Gauss-Jordan elimination
            int p = c;
            while (p < N && !m[p][c]) p++;
            if (p == N) return false;
            std::swap_ranges(m[p], m[p] + 2 * N, m[c]);
            const int64_t pivot = m[c][c];
            for (int i = 0; i < N; i++)
                if (i != c) {
                    const int64_t f = m[i][c];
                    for (int j = 0; j < 2 * N; j++) m[i][j] = (pivot * m[i][j] - f * m[c][j]) / previous;
                }
            previous = pivot;
        }
        const int sign = previous < 0 ? -1 : 1;
        det = sign * previous;
        for (int i = 0; i < N; i++) {
            // the first row of the inverse must be the prescribed weights
            if (sign * m[0][N + i] * t.total != det * t.weights[i]) std::abort();
            for (int k = 0; k < 10; k++) z[i][k] = sign * m[k + 1][N + i];
        }
        for (int i = 0; i < N; i++)  // multiply back
            for (int j = 0; j < N; j++) {
                int64_t sum = sign * m[0][N + j];
                for (int k = 0; k < 10; k++) sum += (shore[k] >> i & 1 ? 1 : -1) * z[j][k];
                if (sum != (i == j ? det : 0)) std::abort();
            }
        return true;
    }
};

// delta >= needed(excess, slope) follows from excess + slope * delta <= 0 with delta >= 0.
Fraction needed(Fraction excess, Fraction slope) {
    if (excess.num <= 0) return {0, 1};
    if (slope.num >= 0) return NEVER;
    return {excess.num * slope.den, excess.den * -slope.num};
}
bool larger(const Fraction& a, const Fraction& b) {  // a > b, NEVER largest
    if (b.den == 0) return false;
    if (a.den == 0) return true;
    return b < a;
}
void raise(Fraction& bound, const Fraction& x) {
    if (larger(x, bound)) bound = x;
}

struct Bounds { Fraction size{0, 1}, projection{0, 1}, lighter{0, 1}; };

// Largest lower bound on delta = 1 - m - R from each of the three groups of tests.
Bounds examine(const Type& t, const int* shore, const Basis& b, bool with_lighter) {
    Bounds out;
    const Int det = b.det, total = t.total, top = t.weights[0];
    // with h_i = (x . z_i) / alpha_i the common denominator is det * scale
    static std::map<int, Int> scales;
    Int& scale = scales[t.total];
    if (!scale) {
        int64_t l = 1;
        for (int w : t.weights) l = std::lcm(l, static_cast<int64_t>(w));
        scale = 2 * l;
    }
    Int norm[N], widest = 0;
    for (int i = 0; i < N; i++) {
        norm[i] = 0;
        for (int k = 0; k < 10; k++) norm[i] += size(b.z[i][k]);
        widest = std::max(widest, norm[i]);
    }
    const Int least = t.weights[N - 1];  // C = widest * total / (det * least)
    // projections h_i = (x . z_i - [i == penalty] / 2) / alpha_i, times det * scale
    auto project = [&](const int* x, int penalty, Int* h) {
        for (int i = 0; i < N; i++) {
            Int dot = 0;
            for (int k = 0; k < 10; k++) dot += Int(x[k]) * b.z[i][k];
            h[i] = (2 * dot - (i == penalty ? det : 0)) * (total * scale / (2 * t.weights[i]));
        }
    };
    auto extreme = [&](const Int* h, int skip, int direction) {
        bool first = true;
        Int best = 0;
        for (int i = 0; i < N; i++)
            if (i != skip && (first || direction * h[i] > direction * best)) best = h[i], first = false;
        return best;
    };
    const Int unit = det * scale;
    for (int j = 0; j < t.heavy; j++) {
        // |z_j| <= 1 - m + (C - 1) delta
        const Fraction excess{norm[j] * total - (total - top) * det, det * total};
        raise(out.size, needed(excess, {det * least - widest * total, det * least}));
        int x[10];
        Int h[N];
        for (int k = 0; k < 10; k++) x[k] = (b.z[j][k] > 0) - (b.z[j][k] < 0);
        project(x, -1, h);
        raise(out.projection, needed(excess, {unit + extreme(h, j, -1), unit}));
        for (int l = 0; l < j; l++) {
            // |z_j - z_l| <= 1 + 2 C delta
            Int distance = 0;
            for (int k = 0; k < 10; k++) {
                const int64_t d = b.z[j][k] - b.z[l][k];
                distance += size(d);
                x[k] = (d > 0) - (d < 0);
            }
            const Fraction over{distance - det, det};
            raise(out.size, needed(over, {-2 * widest * total, det * least}));
            project(x, -1, h);
            raise(out.projection, needed(over, {extreme(h, j, -1) - extreme(h, l, 1), unit}));
        }
    }
    if (!with_lighter) return out;
    for (int a = t.heavy; a < N; a++) {
        int x[N][10] = {};
        bool used[N] = {};
        for (int k = 0; k < 10; k++) {
            const int side = shore[k] >> a & 1 ? 1 : -1;
            int chosen = -1;
            int64_t best = 0;
            for (int j = 0; j < t.heavy; j++)
                if ((shore[k] >> j & 1) == (shore[k] >> a & 1) && side * b.z[j][k] > best) best = side * b.z[j][k], chosen = j;
            if (chosen >= 0) x[chosen][k] = side, used[chosen] = true;
        }
        Int start = 0, slope = unit;
        for (int j = 0; j < t.heavy; j++)
            if (used[j]) {
                Int h[N];
                for (int k = 0; k < 10; k++) start += Int(x[j][k]) * b.z[j][k];
                project(x[j], a, h);
                slope += extreme(h, j, -1);
            }
        raise(out.lighter, needed({start * total - (total - top) * det, det * total}, {slope, unit}));
    }
    return out;
}

template <class F>
void choose(int n, int k, F&& visit) {
    std::vector<int> pick;
    std::function<void(int)> go = [&](int from) {
        if (static_cast<int>(pick.size()) == k) return visit(pick);
        for (int i = from; i <= n - (k - static_cast<int>(pick.size())); i++) {
            pick.push_back(i);
            go(i + 1);
            pick.pop_back();
        }
    };
    go(0);
}

// All full-rank bases of ten shores, with the shores forced by coverage.
struct Table { long long sets = 0, bases = 0; std::vector<std::pair<std::array<int, 10>, Bounds>> rows; };
Table tabulate(const Type& t, bool with_lighter) {
    Table out;
    const auto S = t.shores();
    std::vector<int> forced, free;
    for (int s : S) {
        bool only = false;
        for (int i = 0; i < N; i++)
            only |= (s >> i & 1) && std::count_if(S.begin(), S.end(), [&](int r) { return r >> i & 1; }) == 1;
        (only ? forced : free).push_back(s);
    }
    choose(static_cast<int>(free.size()), 10 - static_cast<int>(forced.size()), [&](const std::vector<int>& pick) {
        out.sets++;
        std::vector<int> chosen = forced;
        for (int i : pick) chosen.push_back(free[i]);
        std::sort(chosen.begin(), chosen.end(), [&](int a, int b) {
            return std::find(S.begin(), S.end(), a) < std::find(S.begin(), S.end(), b);
        });
        Basis b;
        if (!b.invert(chosen.data(), t)) return;
        out.bases++;
        std::array<int, 10> row;
        std::copy(chosen.begin(), chosen.end(), row.begin());
        out.rows.push_back({row, examine(t, chosen.data(), b, with_lighter)});
    });
    return out;
}

int permute(int s, const std::vector<int>& p) {
    int out = 0;
    for (int i = 0; i < N; i++) if (s >> i & 1) out |= 1 << p[i];
    return out;
}

std::set<std::set<int>> orbit(const Type& t, const std::set<int>& family) {
    std::set<std::set<int>> out;
    std::vector<int> p(N);
    std::iota(p.begin(), p.end(), 0);
    std::function<void(int)> go = [&](int from) {
        if (from == N) {
            std::set<int> image;
            for (int s : family) image.insert(permute(s, p));
            out.insert(image);
            return;
        }
        int to = from;
        while (to < N && t.weights[to] == t.weights[from]) to++;
        std::vector<int> block(p.begin() + from, p.begin() + to);
        std::sort(block.begin(), block.end());
        do {
            std::copy(block.begin(), block.end(), p.begin() + from);
            go(to);
        } while (std::next_permutation(block.begin(), block.end()));
    };
    go(0);
    return out;
}

int main() {
    {   // (8^4,7^3,6,5^3)/74, radius 8/9 needs delta < 1/9 - 4/37 = 1/333
        const Type t({8, 8, 8, 8, 7, 7, 7, 6, 5, 5, 5});
        const Table all = tabulate(t, false);
        const Fraction gap{1, 333};
        long long left = 0;
        Fraction least = NEVER;
        for (const auto& [shores, b] : all.rows)
            if (larger(gap, b.size)) {
                left++;
                if (larger(least, b.projection)) least = b.projection;
            }
        std::printf("4/37: %lld sets, %lld bases, %lld left, projection bound %lld/%lld\n", all.sets, all.bases, left,
                    (long long)reduced(least).num, (long long)reduced(least).den);
        require(all.sets == 31824 && all.bases == 11784, "4/37 counts");
        require(left == 72, "4/37 norm and distance bounds");
        require(least == Fraction{6, 629}, "4/37 projection bound");
        require(gap < least, "4/37 excluded");
    }
    {   // (10^3,9^2,8^2,7^4)/92, delta < 1/9 - 5/46 = 1/414
        const Type t({10, 10, 10, 9, 9, 8, 8, 7, 7, 7, 7});
        const Table all = tabulate(t, false);
        Fraction least = NEVER;
        for (const auto& [shores, b] : all.rows) if (larger(least, b.projection)) least = b.projection;
        std::printf("5/46: %lld sets, %lld bases, projection bound %lld/%lld\n", all.sets, all.bases,
                    (long long)reduced(least).num, (long long)reduced(least).den);
        require(t.shores().size() == 15 && all.sets == 3003 && all.bases == 384, "5/46 counts");
        require(least == Fraction{2, 299} && Fraction{1, 414} < least, "5/46 projection bound");
    }
    {   // (9^3,8^2,7^3,6^3)/82, delta < 1/9 - 9/82 = 1/738
        const Type t({9, 9, 9, 8, 8, 7, 7, 7, 6, 6, 6});
        const Table all = tabulate(t, true);
        const Fraction gap{1, 738};
        std::set<std::set<int>> left;
        Fraction least = NEVER;
        const auto S = t.shores();
        std::set<int> named;
        for (int k : {1, 2, 4, 6, 7, 8, 9, 10, 13, 16}) named.insert(S[k - 1]);
        for (const auto& [shores, b] : all.rows)
            if (larger(gap, b.size) && larger(gap, b.projection)) {
                left.insert({shores.begin(), shores.end()});
                if (larger(least, b.lighter)) least = b.lighter;
            }
        std::printf("9/82: %lld sets, %lld bases, %zu left, lighter-label bound %lld/%lld\n", all.sets, all.bases,
                    left.size(), (long long)reduced(least).num, (long long)reduced(least).den);
        require(all.sets == 43758 && all.bases == 5184, "9/82 counts");
        require(left == orbit(t, named) && left.size() == 18, "9/82 one orbit of eighteen");
        require(least == Fraction{5, 328} && gap < least, "9/82 lighter-label bound");
        // The representative: a = 7; coordinates 5, 7 (+) and 10 (-) for heavy label 1,
        // coordinate 9 (-) for label 2 and coordinate 8 (-) for label 3: R >= 44/41 - 13 delta.
        std::vector<int> rep(named.begin(), named.end());
        std::sort(rep.begin(), rep.end(), [&](int a, int b) {
            return std::find(S.begin(), S.end(), a) < std::find(S.begin(), S.end(), b);
        });
        Basis b;
        require(b.invert(rep.data(), t), "9/82 representative");
        const int a = 6;
        int x[3][10] = {};
        x[0][4] = x[0][6] = 1;
        x[0][9] = x[1][8] = x[2][7] = -1;
        Fraction start{0, b.det}, slope{0, 1};
        for (int j = 0; j < 3; j++) {
            Fraction lowest = NEVER;
            for (int k = 0; k < 10; k++) {
                start.num += Int(x[j][k]) * b.z[j][k];
                if (x[j][k]) {  // label a lies on the same side as label j, with sign x
                    const bool up = rep[k] >> a & 1;
                    require(up == (rep[k] >> j & 1) && (x[j][k] == 1) == up, "9/82 same side");
                }
            }
            for (int i = 0; i < N; i++) {
                if (i == j) continue;
                Int dot = 0;
                for (int k = 0; k < 10; k++) dot += Int(x[j][k]) * b.z[i][k];
                const Fraction h{(2 * dot - (i == a ? b.det : 0)) * t.total, Int(2) * b.det * t.weights[i]};
                if (larger(lowest, h)) lowest = h;
            }
            slope = {slope.num * lowest.den + lowest.num * slope.den, slope.den * lowest.den};
            slope = reduced(slope);
        }
        require(start == Fraction{44, 41} && slope == Fraction{-13, 1}, "9/82 representative values");
    }
    {   // (7^4,6^3,5^2,4^2)/64, delta < 1/9 - 7/64 = 1/576
        const Type t({7, 7, 7, 7, 6, 6, 6, 5, 5, 4, 4});
        const Table all = tabulate(t, false);
        const Fraction gap{1, 576};
        long long left = 0;
        for (const auto& row : all.rows) left += larger(gap, row.second.size);
        std::printf("7/64: %lld sets, %lld bases, %lld left\n", all.sets, all.bases, left);
        require(t.shores().size() == 32 && all.sets == 5852925 && all.bases == 1903968, "7/64 counts");
        require(left == 0, "7/64 norm and distance bounds");
    }
    {   // (4^5,3^4,2^2)/36: labels 0-4 heavy, 5-8 medium, 9 and 10 light; delta < 8/9 - 7/8 = 1/72
        const Type t({4, 4, 4, 4, 4, 3, 3, 3, 3, 2, 2});
        const Fraction gap{1, 72};
        std::vector<int> pairs;  // the ten omitted heavy pairs
        for (int i = 0; i < 5; i++) for (int j = i + 1; j < 5; j++) pairs.push_back(1 << i | 1 << j);
        auto edge = [](int i, int j) { return 1 << (5 + i) | 1 << (5 + j); };
        const std::vector<int> tail = {edge(0, 1), edge(0, 2), edge(1, 2), edge(0, 3)};  // triangle and pendant
        struct Case { int a, b, k; long long sets, bases; };
        const std::vector<Case> cases = {{2, 3, 0, 280000, 175140}, {2, 3, 1, 280000, 157440}, {2, 4, 1, 10000, 10000},
                                         {2, 4, 2, 10000, 0},       {3, 3, 1, 10000, 10000},   {3, 3, 2, 10000, 0}};
        long long bases = 0, by_size = 0, by_projection = 0, projection_alone = 0;
        for (const Case& c : cases) {
            std::vector<int> light;
            for (int i = 0; i < c.a; i++) light.push_back((31 ^ 1 << i) | 1 << 9);
            for (int i = 0; i < c.k; i++) light.push_back((31 ^ 1 << i) | 1 << 10);
            for (int i = c.a; i < c.a + c.b - c.k; i++) light.push_back((31 ^ 1 << i) | 1 << 10);
            std::vector<std::vector<int>> graphs;
            if (c.a + c.b == 6) graphs = {tail};
            else {
                auto g = tail;
                g.push_back(edge(1, 3));
                graphs.push_back(g);  // the complete graph without one edge
                for (int e : tail) {
                    g = tail;
                    g.push_back(e);
                    std::sort(g.begin(), g.end());
                    graphs.push_back(g);  // one edge doubled
                }
            }
            long long sets = 0, found = 0;
            for (const auto& g : graphs) {
                std::vector<int> pick(g.size());
                std::function<void(size_t)> go = [&](size_t at) {
                    if (at < g.size()) {
                        const int from = at && g[at] == g[at - 1] ? pick[at - 1] + 1 : 0;
                        for (pick[at] = from; pick[at] < 10; pick[at]++) go(at + 1);
                        return;
                    }
                    sets++;
                    std::vector<int> shores = light;
                    for (size_t e = 0; e < g.size(); e++) shores.push_back((31 ^ pairs[pick[e]]) | g[e]);
                    Basis b;
                    if (!b.invert(shores.data(), t)) return;
                    found++;
                    const Bounds x = examine(t, shores.data(), b, false);
                    projection_alone += !larger(gap, x.projection);
                    if (!larger(gap, x.size)) by_size++;
                    else if (!larger(gap, x.projection)) by_projection++;
                };
                go(0);
            }
            std::printf("1/9, (%d,%d,%d): %lld sets, %lld bases\n", c.a, c.b, c.k, sets, found);
            require(sets == c.sets && found == c.bases, "1/9 counts");
            bases += found;
        }
        std::printf("1/9: %lld bases, %lld by norm or distance, %lld by projection\n", bases, by_size, by_projection);
        require(bases == 352580 && by_size == 330196 && by_projection == 22384, "1/9 all bases excluded");
        require(projection_alone == bases, "1/9 projections alone suffice");
    }
    std::printf("PASS %d checks\n", checks);
}
