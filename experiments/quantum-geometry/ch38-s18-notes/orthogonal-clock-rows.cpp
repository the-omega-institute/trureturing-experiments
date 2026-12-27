// Exact row counts for orthogonal-clock-fits.md (sections 2 and 3).
//
// Compile and run:
//     g++ -std=c++17 -O2 -o orthogonal-clock-rows orthogonal-clock-rows.cpp && ./orthogonal-clock-rows
//
// For slopes u in R^3 the row r contains the eight numbers z_l = beta*(l.r mod 2) - u.l, l in {0,1}^3.  The program
// computes the maximum over u of the sum over the eight rows of the largest number of z_l in one open window of length w,
// on the line (beta = 1) or on the circle R/Z (beta = d <= 1/2, w <= 1/2).  All arithmetic is in 64 bit integers.
//
// The answer only changes when u crosses a plane n.u = c with n in {-1,0,1}^3 and c in {+-w, beta +- w, -beta +- w}
// (modulo 1 on the circle).  Every open cell of this arrangement has a vertex, a point where three planes meet.  Its
// coordinates have the denominator 12*M if the c have the denominator M, because the determinants are 1, 2, 3 or 4.  So it
// is enough to look at small displacements of all vertices into all cells of the planes that pass through them.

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
#include <unordered_map>
#include <vector>

using ll = long long;
using Vec = std::array<ll, 3>;
using Frac = std::pair<ll, ll>;                       // reduced, positive denominator
struct Less { bool operator()(const Frac& a, const Frac& b) const { return a.first*b.second < b.first*a.second; } };

static Frac frac(ll p, ll q) {
    if (q < 0) p = -p, q = -q;
    ll g = std::gcd(p < 0 ? -p : p, q);
    return {p/g, q/g};
}
static Frac add(Frac a, Frac b) { return frac(a.first*b.second + b.first*a.second, a.second*b.second); }
static Frac mul(Frac a, Frac b) { return frac(a.first*b.first, a.second*b.second); }

static int passed = 0, failed = 0;
static void check(const std::string& label, bool ok) {
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", label.c_str());
    std::fflush(stdout);
    (ok ? passed : failed)++;
}

static std::vector<Vec> normals;
static std::vector<Vec> generic;                      // one point in every cell of the 13 central planes
static ll dot(const Vec& a, const Vec& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
static Vec cross(const Vec& a, const Vec& b) {
    return {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]};
}

static const std::vector<Vec>& directions(int active) {
    static std::unordered_map<int, std::vector<Vec>> known;
    auto it = known.find(active);
    if (it != known.end()) return it->second;
    std::set<int> seen;
    std::vector<Vec> out;
    for (const Vec& d : generic) {
        int code = 0;
        for (int i = 0; i < 13; i++) if (active >> i & 1 && dot(normals[i], d) > 0) code |= 1 << i;
        if (seen.insert(code).second) out.push_back(d);
    }
    return known[active] = out;
}

// largest row sum; the numbers beta = B/M and w = W/M.  Sums below `need` are not completed.
static int maximum(bool circle, ll B, ll W, ll M, int need) {
    const ll unit = 12*M, eps = 640;                  // |n.d| <= 39 < eps for every direction d used
    auto rest = [M](ll x) { return (x % M + M) % M; };
    std::set<ll> levels, all;
    for (ll c : {W, -W, B + W, B - W, -B + W, -B - W}) levels.insert(circle ? rest(c) : c);
    if (circle) {
        for (ll c : levels) for (ll k = -2; k <= 2; k++) all.insert(c + k*M);     // -2 <= n.u < 3 on the unit cube
    } else all = levels;
    std::set<Vec> vertices;
    for (int i = 0; i < 13; i++) for (int j = i + 1; j < 13; j++) for (int k = j + 1; k < 13; k++) {
        const Vec bc = cross(normals[j], normals[k]), ca = cross(normals[k], normals[i]), ab = cross(normals[i], normals[j]);
        const ll det = dot(normals[i], bc);
        if (!det) continue;
        if (12 % det) std::abort();
        for (ll x : all) for (ll y : all) for (ll z : all) {
            Vec p;
            for (int t = 0; t < 3; t++) p[t] = 12/det*(x*bc[t] + y*ca[t] + z*ab[t]);
            if (p[0] > p[1] || p[1] > p[2]) continue;                              // permuting the coordinates permutes rows
            if (circle && (p[0] < 0 || p[2] >= unit)) continue;
            vertices.insert(p);
        }
    }
    int best = 0;
    for (const Vec& p : vertices) {
        int active = 0;
        for (int i = 0; i < 13; i++) {
            const ll t = dot(normals[i], p);
            if (t % 12 == 0 && levels.count(circle ? rest(t/12) : t/12)) active |= 1 << i;
        }
        for (const Vec& d : directions(active)) {
            const ll one = unit*eps, len = 12*W*eps;
            int total = 0;
            for (int r = 0; r < 8 && total + 8*(8 - r) >= need; r++) {
                ll z[16];
                for (int l = 0; l < 8; l++) {
                    ll v = __builtin_parity(r & l) ? 12*B*eps : 0;
                    for (int i = 0; i < 3; i++) if (l >> i & 1) v -= p[i]*eps + d[i];
                    z[l] = circle ? (v % one + one) % one : v;
                }
                std::sort(z, z + 8);
                const int size = circle ? 16 : 8;
                for (int l = 8; l < size; l++) z[l] = z[l - 8] + one;
                int most = 0;
                for (int i = 0, j = 0; i < 8; i++) {
                    while (j < std::min(size, i + 8) && z[j] - z[i] < len) j++;
                    most = std::max(most, j - i);
                }
                total += most;
            }
            best = std::max(best, total);
        }
    }
    return best;
}

// values of d in [lo, hi] at which the arrangement for beta = d, w = a + b d can change its type
static std::vector<Frac> critical(Frac a, Frac b, Frac lo, Frac hi) {
    std::set<std::vector<ll>> relations = {{1, 1}, {1, -1}};
    for (int i = 0; i < 13; i++) for (int j = i + 1; j < 13; j++) for (int k = j + 1; k < 13; k++) for (int l = k + 1; l < 13; l++) {
        const Vec &A = normals[i], &B = normals[j], &C = normals[k], &E = normals[l];
        std::vector<ll> m = {dot(B, cross(C, E)), -dot(A, cross(C, E)), dot(A, cross(B, E)), -dot(A, cross(B, C))}, s;
        ll g = 0;
        for (ll x : m) if (x) s.push_back(x), g = std::gcd(g, x < 0 ? -x : x);
        if (s.empty()) continue;
        const ll sign = s[0] < 0 ? -1 : 1;
        for (ll& x : s) x = x/g*sign;
        relations.insert(s);
    }
    std::set<std::pair<Frac, Frac>> levels;
    for (int s : {1, -1}) for (int t : {0, 1, -1})
        levels.insert({mul({s, 1}, a), add(mul({s, 1}, b), {t, 1})});
    std::set<Frac, Less> out = {lo, hi};
    for (const auto& m : relations) {
        std::set<std::pair<Frac, Frac>> sums = {{{0, 1}, {0, 1}}};
        for (ll x : m) {
            std::set<std::pair<Frac, Frac>> next;
            for (const auto& s : sums) for (const auto& c : levels)
                next.insert({add(s.first, mul({x, 1}, c.first)), add(s.second, mul({x, 1}, c.second))});
            sums.swap(next);
        }
        for (const auto& s : sums) {                  // s.first + s.second*d has to be an integer
            if (!s.second.first) continue;
            for (ll n = -40; n <= 40; n++) {
                const Frac d = mul(add({n, 1}, mul({-1, 1}, s.first)), frac(s.second.second, s.second.first));
                if (!Less()(d, lo) && !Less()(hi, d)) out.insert(d);
            }
        }
    }
    return {out.begin(), out.end()};
}

static int sweep(Frac a, Frac b, Frac lo, Frac hi, int need, size_t& pieces) {
    const auto cuts = critical(a, b, lo, hi);
    pieces = cuts.size() - 1;
    int best = 0;
    for (size_t i = 0; i < pieces; i++) {
        const Frac d = frac(cuts[i].first + cuts[i + 1].first, cuts[i].second + cuts[i + 1].second);
        const Frac w = add(a, mul(b, d));
        const ll M = std::lcm(d.second, w.second);
        best = std::max(best, maximum(true, d.first*(M/d.second), w.first*(M/w.second), M, need));
    }
    return best;
}

int main() {
    for (ll a = -1; a <= 1; a++) for (ll b = -1; b <= 1; b++) for (ll c = -1; c <= 1; c++)
        if (a > 0 || (a == 0 && b > 0) || (a == 0 && b == 0 && c > 0)) normals.push_back({a, b, c});
    std::set<int> cells;
    for (ll a = -13; a <= 13; a++) for (ll b = -13; b <= 13; b++) for (ll c = -13; c <= 13; c++) {
        int code = 0;
        bool inside = true;
        for (int i = 0; i < 13; i++) {
            const ll s = dot(normals[i], {a, b, c});
            inside = inside && s;
            if (s > 0) code |= 1 << i;
        }
        if (inside && cells.insert(code).second) generic.push_back({a, b, c});
    }
    std::map<Vec, std::set<int>> lines;               // intersection lines and the planes through them
    std::set<ll> dets;
    for (int i = 0; i < 13; i++) for (int j = i + 1; j < 13; j++) {
        Vec v = cross(normals[i], normals[j]);
        const ll g = std::gcd(std::gcd(std::llabs(v[0]), std::llabs(v[1])), std::llabs(v[2]));
        const ll s = v[0] ? v[0] : v[1] ? v[1] : v[2];
        for (ll& x : v) x = x/g*(s < 0 ? -1 : 1);
        lines[v].insert(i), lines[v].insert(j);
        for (int k = j + 1; k < 13; k++) dets.insert(std::llabs(dot(normals[k], cross(normals[i], normals[j]))));
    }
    int count = 1;
    for (const auto& l : lines) count += int(l.second.size()) - 1;
    check("13 central planes have " + std::to_string(2*count) + " cells and all are represented", 2*count == int(generic.size()));
    check("determinants of three normals are at most 4", *dets.rbegin() == 4);

    struct Line { int q; ll p, n; };
    for (const Line& x : {Line{15, 1, 1}, Line{16, 7, 8}, Line{27, 1, 2}}) {
        const int best = maximum(false, x.n, x.p, x.n, 0);
        check("line, open window " + std::to_string(x.p) + "/" + std::to_string(x.n) + ": at most " + std::to_string(best)
              + " points, fewer than " + std::to_string(64 - x.q), best < 64 - x.q);
    }
    struct Right { int q; ll p, n; };
    for (const Right& x : {Right{13, 1, 2}, Right{15, 2, 5}, Right{27, 1, 4}}) {
        const ll M = 2*x.n;
        const int best = maximum(true, x.n, 2*x.p, M, 0);
        check("circle, d = 1/2, open window " + std::to_string(x.p) + "/" + std::to_string(x.n) + ": at most "
              + std::to_string(best) + " points, fewer than " + std::to_string(64 - x.q), best < 64 - x.q);
    }
    struct Branch { int q; Frac a, b, lo, hi; const char* text; };
    for (const Branch& x : {Branch{13, {0, 1}, {1, 1}, {1, 3}, {1, 2}, "1/3 <= d <= 1/2, window d"},
                            Branch{15, {0, 1}, {1, 1}, {0, 1}, {1, 3}, "0 < d <= 1/3, window d"},
                            Branch{15, {1, 5}, {2, 5}, {1, 3}, {1, 2}, "1/3 <= d <= 1/2, window (1 + 2d)/5"}}) {
        size_t pieces = 0;
        const int best = sweep(x.a, x.b, x.lo, x.hi, 48, pieces);
        check("circle, " + std::string(x.text) + ": at most " + std::to_string(best) + " points on all "
              + std::to_string(pieces) + " intervals of d, fewer than " + std::to_string(64 - x.q), best < 64 - x.q);
    }
    if (failed) std::printf("FAILED %d of %d checks\n", failed, passed + failed);
    else std::printf("PASS %d checks\n", passed);
    return failed != 0;
}
