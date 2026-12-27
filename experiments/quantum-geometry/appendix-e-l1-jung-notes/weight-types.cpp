// Exhaustive search for the weight types of cut-certificates.md.
//
// D is the absolute determinant of ten five-label shore indicators under an
// all-ones row, A = 2 D m the largest weight numerator, b_i = A - a_i >= 0 the
// deficits and K = 5A - D their sum on every shore.  For each (D, A) in an
// interval of m the program lists all sorted integer deficits with total
// 11A - 2D whose square sum passes the projected-volume bound, and keeps those
// for which the shores of deficit K together with the all-ones row have rank 11.
//
// Build: c++ -O3 -std=c++20 weight-types.cpp -o weight-types
// Usage: weight-types            intervals 1, 2, 3, 13, 14 and 19 of the table (about 40 s)
//        weight-types 7 12       chosen intervals
//        weight-types --all      all intervals

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <set>
#include <string>
#include <vector>

using Row = std::array<int, 11>;
constexpr int PRIME = 1009;  // larger than every determinant that can occur
constexpr int LARGEST = 320; // Orrick: normalized determinants of order eleven
constexpr int PAD = 128;     // deficits and K stay below PAD

struct Interval {
    int p0, q0, p1, q1;  // p0/q0 < m <= p1/q1 (or < p1/q1 when open)
    bool open, spectrum; // spectrum: use Orrick's complete list instead of D <= 320
    int ranges;
    long long candidates;
    int rows, types, largest;
    uint64_t hash;
};
#include "weight-types-table.inc"

bool in_spectrum(int d) {
    return d <= 268 || (d >= 270 && d <= 276) || (d >= 278 && d <= 280) || (d >= 282 && d <= 286) || d == 288 ||
           d == 291 || (d >= 294 && d <= 297) || d == 304 || d == 312 || d == 315 || d == 320;
}

struct Big {  // unsigned integer in base 2^32
    std::vector<uint32_t> a;
    explicit Big(uint32_t x) : a{x} {}
    void times(uint64_t m) {
        unsigned __int128 carry = 0;
        for (auto& limb : a) {
            carry += static_cast<unsigned __int128>(limb) * m;
            limb = static_cast<uint32_t>(carry);
            carry >>= 32;
        }
        for (; carry; carry >>= 32) a.push_back(static_cast<uint32_t>(carry));
    }
    bool at_most(const Big& o) const {
        if (a.size() != o.a.size()) return a.size() < o.a.size();
        return std::lexicographical_compare(a.rbegin(), a.rend(), o.a.rbegin(), o.a.rend()) || a == o.a;
    }
};

// S (99 S)^9 <= 10 [10 (30 S - D^2)]^9 with S = 11 (sum of squares) - total^2
bool volume_allows(int D, int total, int squares) {
    const long long S = 11LL * squares - 1LL * total * total, rest = 30 * S - 1LL * D * D;
    if (rest <= 0) return false;
    Big left(static_cast<uint32_t>(S)), right(10);
    for (int i = 0; i < 9; i++) left.times(99ULL * S), right.times(10ULL * rest);
    return left.at_most(right);
}

int inverse[PRIME], D, A, K, low, high, slack;
long long candidates;
std::vector<Row> found;
int b[11];

// counts[p].h[k][PAD + s]: number of k-subsets of the first p deficits with sum s (mod 256;
// at most C(8,4) = 70 for the depths used)
struct Counts { uint8_t h[6][2 * PAD]; } counts[9];

// subsets of the first eight deficits by size and sum, as linked lists of masks
uint8_t head[6][PAD], following[256];
std::vector<int> masks[6];
bool listed;

void list_subsets() {
    static int sum[256];
    for (int i = 0; i < 8; i++)
        for (int x = 0; x < 1 << i; x++) sum[(1 << i) + x] = sum[x] + b[i];
    for (int k = 2; k <= 5; k++) {
        std::memset(head[k], 0, PAD);
        for (int x : masks[k])
            if (sum[x] <= K) following[x] = head[k][sum[x]], head[k][sum[x]] = static_cast<uint8_t>(x);
    }
    // Every determinant is divisible by N, hence by D/g for a common divisor g of D and the
    // first eight weights.  If the rank over the field with two elements is 11 - d, it is also
    // divisible by 2^d.  A nonzero determinant of size at most 320 bounds d.
    int g = std::gcd(D, A);
    for (int i = 1; i < 8; i++) g = std::gcd(g, b[i]);
    slack = 0;
    for (int d = 1; d <= 9; d++)
        if (std::lcm(D / g, 1 << d) <= LARGEST) slack = d;
    listed = true;
}

int shore[462], shores, basis2[11], rank2, spare;

// Append the shores made of a k-subset of the first eight labels with the given sum and the
// labels in `extra`, updating a basis over the field with two elements.  Return false once
// more shores are redundant modulo two than a full-rank row allows.
bool append(int k, int sum, int extra) {
    if (sum < 0) return true;
    for (int s = head[k][sum]; s; s = following[s]) {
        int x = s | extra;
        shore[shores++] = x;
        while (x) {
            const int j = std::countr_zero(static_cast<unsigned>(x));
            if (!basis2[j]) { basis2[j] = x; rank2++; break; }
            x ^= basis2[j];
        }
        if (!x && --spare < 0) return false;
    }
    return true;
}

bool rank_eleven_mod_prime() {
    int pivot[11][11];
    bool used[11] = {};
    std::fill(pivot[0], pivot[0] + 11, 1);
    used[0] = true;
    int rank = 1;
    for (int q = 0; q < shores; q++) {
        int row[11];
        for (int i = 0; i < 11; i++) row[i] = shore[q] >> i & 1;
        for (int j = 0; j < 11; j++) {
            if (!row[j]) continue;
            if (!used[j]) {
                const int f = inverse[row[j]];
                for (int k = 0; k < 11; k++) pivot[j][k] = row[k] * f % PRIME;
                used[j] = true;
                if (++rank == 11) return true;
                break;
            }
            const int f = row[j];
            for (int k = j; k < 11; k++) row[k] = (row[k] + (PRIME - f) * pivot[j][k]) % PRIME;
        }
    }
    return false;
}

// Labels 8, 9, 10 carry the deficits x <= y <= z; `number` is the count of all shores.
bool full_rank(int x, int y, int z, int number) {
    if (!listed) list_subsets();
    shores = 0;
    std::memset(basis2, 0, sizeof basis2);
    basis2[0] = 2047;
    rank2 = 1;
    spare = number - 10 + slack;
    if (!(append(4, K - z, 1024) && append(3, K - z - x, 1280) && append(4, K - y, 512) &&
          append(3, K - y - x, 768) && append(3, K - y - z, 1536) && append(2, K - y - z - x, 1792) &&
          append(5, K, 0) && append(4, K - x, 256)))
        return false;
    // Rank 11 over the field with two elements gives an odd minor.  Otherwise a nonzero minor
    // is a determinant of absolute value at most 320 < PRIME, so the rank modulo PRIME is exact.
    return rank2 == 11 || rank_eleven_mod_prime();
}

void extend(int filled, int least, int rest, int squares) {
    const int slots = 11 - filled;
    const Counts& c = counts[filled];
    if (slots == 3) {
        listed = false;
        const uint8_t *h2 = c.h[2] + PAD, *h3 = c.h[3] + PAD, *h4 = c.h[4] + PAD;
        for (int x = std::max(least, rest - 2 * K); x <= rest / 3; x++) {
            const int r = rest - x, s = squares + x * x;
            int y0 = std::max(x, r - K), y1 = r / 2;
            while (y0 <= y1 && s + y0 * y0 + (r - y0) * (r - y0) > high) y0++;
            while (y1 >= y0 && s + y1 * y1 + (r - y1) * (r - y1) < low) y1--;
            if (y0 > y1) continue;
            candidates += y1 - y0 + 1;
            uint8_t four[PAD];  // four-subsets of the first nine labels
            for (int i = 0; i < PAD; i++) four[i] = h4[i] + h3[i - x];
            const int common = c.h[5][PAD + K] + h4[K - x] + (K >= r ? h3[K - r] + h2[K - r - x] : 0);
            for (int y = y0; y <= y1; y++) {
                const int with_y = four[K - y], with_z = four[K - r + y];
                if (common + with_y + with_z < 10) continue;
                if (full_rank(x, y, r - y, common + with_y + with_z)) {
                    Row w;
                    for (int i = 0; i < 8; i++) w[i] = A - b[i];
                    w[8] = A - x, w[9] = A - y, w[10] = A - r + y;
                    found.push_back(w);
                }
            }
        }
        return;
    }
    const int mean = rest / slots, extra = rest % slots;
    if (squares + slots * mean * mean + extra * (2 * mean + 1) > high) return;
    const int excess = rest - slots * least;
    if (excess < 0 || rest > slots * K) return;
    int most = slots * least * least;
    if (least < K) {
        const int full = excess / (K - least), part = excess % (K - least);
        most += full * (K * K - least * least) + part * (2 * least + part);
    }
    if (squares + most < low) return;
    for (int v = std::max(least, rest - (slots - 1) * K); v <= mean; v++) {
        b[filled] = v;
        Counts& t = counts[filled + 1];
        for (int k = 1; k <= 5; k++)
            for (int i = PAD; i < 2 * PAD; i++) t.h[k][i] = c.h[k][i] + c.h[k - 1][i - v];
        extend(filled + 1, v, rest - v, squares + v * v);
    }
}

bool search() {  // false when the volume bound leaves no square sum
    K = 5 * A - D;
    const int total = 11 * A - 2 * D;
    if (K < 0 || total < 0) return false;
    if (K >= PAD) std::exit(2);
    low = 1 << 30, high = -1;
    for (int s = (total * total + 10) / 11; s <= K * total; s++)
        if (volume_allows(D, total, s)) low = std::min(low, s), high = std::max(high, s);
    if (high < low) return false;
    std::memset(counts, 0, sizeof counts);
    for (int p = 1; p < 9; p++) counts[p].h[0][PAD] = 1;
    counts[1].h[1][PAD] = 1;
    b[0] = 0;
    extend(1, 0, total, 0);
    return true;
}

int main(int argc, char** argv) {
    std::vector<int> chosen;
    if (argc == 1) chosen = {1, 2, 3, 13, 14, 19};
    else if (std::string(argv[1]) == "--all")
        for (int i = 1; i <= COUNT; i++) chosen.push_back(i);
    else
        for (int i = 1; i < argc; i++) chosen.push_back(std::atoi(argv[i]));
    inverse[1] = 1;
    for (int x = 2; x < PRIME; x++) inverse[x] = (PRIME - (PRIME / x) * inverse[PRIME % x] % PRIME) % PRIME;
    for (int x = 1; x < 256; x++)
        if (const int k = std::popcount(static_cast<unsigned>(x)); k >= 2 && k <= 5) masks[k].push_back(x);
    int checks = 0;
    for (int number : chosen) {
        if (number < 1 || number > COUNT) return 2;
        const Interval& t = TABLE[number - 1];
        int ranges = 0, rows = 0, largest = 0;
        candidates = 0;
        std::set<Row, std::greater<Row>> types;
        for (D = 1; D <= LARGEST; D++) {
            if (t.spectrum && !in_spectrum(D)) continue;
            for (A = 1; A < D; A++) {
                const long long above = 1LL * A * t.q0 - 2LL * D * t.p0, below = 2LL * D * t.p1 - 1LL * A * t.q1;
                if (above <= 0 || below < (t.open ? 1 : 0)) continue;
                found.clear();
                if (!search()) continue;
                ranges++;
                rows += static_cast<int>(found.size());
                for (Row w : found) {
                    int g = 0;
                    for (int x : w) g = std::gcd(g, x);
                    for (int& x : w) x /= g;
                    types.insert(w);
                    largest = std::max(largest, std::accumulate(w.begin(), w.end(), 0) / 2);
                }
            }
        }
        uint64_t hash = 14695981039346656037ULL;  // FNV-1a of the lines "a1,...,a11\n"
        for (const Row& w : types) {
            std::string line;
            for (int i = 0; i < 11; i++) line += (i ? "," : "") + std::to_string(w[i]);
            line += "\n";
            for (unsigned char ch : line) hash = (hash ^ ch) * 1099511628211ULL;
        }
        std::printf("%2d  %d/%d < m %s %d/%d  ranges %d  candidates %lld  rows %d  types %zu  largest N %d  %016llx\n",
                    number, t.p0, t.q0, t.open ? "<" : "<=", t.p1, t.q1, ranges, candidates, rows, types.size(),
                    largest, static_cast<unsigned long long>(hash));
        std::fflush(stdout);
        if (ranges != t.ranges || candidates != t.candidates || rows != t.rows ||
            static_cast<int>(types.size()) != t.types || largest != t.largest || hash != t.hash) {
            std::printf("FAIL interval %d\n", number);
            return 1;
        }
        checks += 6;
    }
    std::printf("PASS %d checks\n", checks);
}
