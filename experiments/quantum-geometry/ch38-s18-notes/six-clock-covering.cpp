// Coverings of the six dimensional torus for six-clock-covering.md.
//
//     python3 six-clock-covering.py phases > phases.txt
//     g++ -std=c++17 -O3 -o six-clock-covering six-clock-covering.cpp && ./six-clock-covering < phases.txt
//
// Every line of phases.txt contains the six phases of one zero as integers in units of 1/Q, Q = 2^48.  For three finite sets
// of points and one integer radius each, in units of 1/(2Q), the program proves that the closed cubes around the points cover
// the torus.  The torus is divided into 32^6 closed cells of side 1/32.  A cell is accepted if it lies in one cube.  This is
// first tested on the grid, then with exact integers.  The remaining cells are divided at the faces of the cubes that meet them.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <vector>

using I = std::int64_t;
using Word = std::uint64_t;
using Point = std::array<I, 6>;
constexpr I Q = I{1} << 48, P = 2*Q, H = P/64;       // unit 1/P; H is half the side of a cell
constexpr int N = 32;
struct Box { Point lo, hi; };

static I wrap(I v) { return ((v + P/2) % P + P) % P - P/2; }

// is the box contained in the union of the cubes?  Coordinates are exact integers.
static bool covered(const Box& box, const std::vector<Box>& cubes) {
    Box chosen{};
    double best = 0;                                  // only used to choose the next cube
    for (const Box& c : cubes) {
        Box part;
        bool full = true;
        double volume = 1;
        for (int d = 0; d < 6 && volume > 0; d++) {
            part.lo[d] = std::max(c.lo[d], box.lo[d]);
            part.hi[d] = std::min(c.hi[d], box.hi[d]);
            const I width = part.hi[d] - part.lo[d];
            full = full && width == box.hi[d] - box.lo[d];
            volume = width > 0 ? volume*double(width) : 0;
        }
        if (volume == 0) continue;
        if (full) return true;
        if (volume > best) best = volume, chosen = part;
    }
    if (best == 0) return false;
    Box core = box;
    for (int d = 0; d < 6; d++) {
        if (core.lo[d] < chosen.lo[d]) {
            Box slab = core;
            slab.hi[d] = chosen.lo[d];
            if (!covered(slab, cubes)) return false;
            core.lo[d] = chosen.lo[d];
        }
        if (core.hi[d] > chosen.hi[d]) {
            Box slab = core;
            slab.lo[d] = chosen.hi[d];
            if (!covered(slab, cubes)) return false;
            core.hi[d] = chosen.hi[d];
        }
    }
    return true;
}

static bool covering(const char* name, const std::vector<Point>& points, I radius) {
    // A point is within 1/64 of a grid node k/32.  In each direction it marks the R cells whose centres
    // (k + j - (R-1)/2)/32, 0 <= j < R, are within (R-1)/64 of the node.  Then the cell lies in the cube.
    const int R = int(radius/H) - 1;
    const auto centre = [R](int n) { return ((2*n - (R - 1)) % (2*N) + 2*N) % (2*N)*H; };
    if (R < 1 || (R + 1)*H > radius || radius + H >= P/2) return false;
    std::array<unsigned, 6> step{};
    unsigned rows = 1;
    for (int d = 1; d < 6; d++) step[d] = rows, rows *= N;
    std::vector<std::uint32_t> mark(rows), next(rows);
    for (const Point& x : points) {
        unsigned row = 0;
        int first = 0;
        for (int d = 0; d < 6; d++) {
            const int k = int((x[d]*N + P/2)/P % N);
            if (d) row += k*step[d]; else first = k;
        }
        mark[row] |= std::uint32_t{1} << first;
    }
    for (auto& bits : mark) {
        std::uint32_t v = bits;
        for (int j = 1; j < R; j++) v |= bits << j | bits >> (N - j);
        bits = v;
    }
    for (int d = 1; d < 6; d++) {
        const unsigned s = step[d], block = s*N;
        for (unsigned start = 0; start < rows; start += block) for (int j = 0; j < N; j++) {
            auto* to = &next[start + j*s];
            std::fill(to, to + s, 0);
            for (int b = 0; b < R; b++) {
                const auto* from = &mark[start + (j - b + N) % N*s];
                for (unsigned k = 0; k < s; k++) to[k] |= from[k];
            }
        }
        mark.swap(next);
    }
    // bit sets of the points whose cube contains (0) or meets (1) the cell in one direction, then in two directions
    const size_t words = (points.size() + 63)/64;
    std::vector<Word> one(2*6*N*words), two(2*3*N*N*words);
    const auto axis = [&](int k, int d, int n) { return &one[((k*6 + d)*N + n)*words]; };
    const auto pair = [&](int k, int d, int n) { return &two[((k*3 + d)*N*N + n)*words]; };
    for (int d = 0; d < 6; d++) for (int n = 0; n < N; n++) for (size_t j = 0; j < points.size(); j++) {
        const I dist = std::abs(wrap(points[j][d] - centre(n)));
        if (dist <= radius - H) axis(0, d, n)[j/64] |= Word{1} << j % 64;
        if (dist <= radius + H) axis(1, d, n)[j/64] |= Word{1} << j % 64;
    }
    for (int k = 0; k < 2; k++) for (int d = 0; d < 3; d++) for (int n = 0; n < N*N; n++)
        for (size_t w = 0; w < words; w++) pair(k, d, n)[w] = axis(k, 2*d, n % N)[w] & axis(k, 2*d + 1, n/N)[w];
    unsigned open = 0, single = 0, joint = 0;
    for (unsigned row = 0; row < rows; row++) for (std::uint32_t rest = ~mark[row]; rest; rest &= rest - 1) {
        const unsigned cell = row*N + __builtin_ctz(rest);
        open++;
        const auto sets = [&](int k, int d) { return pair(k, d, cell >> 10*d & 1023); };
        const Word *a = sets(0, 0), *b = sets(0, 1), *c = sets(0, 2);
        size_t w = 0;
        while (w < words && !(a[w] & b[w] & c[w])) w++;
        if (w < words) { single++; continue; }
        a = sets(1, 0), b = sets(1, 1), c = sets(1, 2);
        std::vector<Box> cubes;
        for (w = 0; w < words; w++) for (Word near = a[w] & b[w] & c[w]; near; near &= near - 1) {
            const Point& x = points[64*w + __builtin_ctzll(near)];
            Box cube;
            for (int d = 0; d < 6; d++) {
                const I v = wrap(x[d] - centre(cell >> 5*d & 31));
                cube.lo[d] = v - radius, cube.hi[d] = v + radius;
            }
            cubes.push_back(cube);
        }
        Box box;
        box.lo.fill(-H), box.hi.fill(H);
        if (!covered(box, cubes)) { std::printf("FAIL %s: a cell is not covered\n", name); return false; }
        joint++;
    }
    std::printf("ok   %s: %zu points, radius %lld/2^49, %u cells left by the grid, %u in one cube, %u in several\n",
                name, points.size(), (long long)radius, open, single, joint);
    std::fflush(stdout);
    return true;
}

int main() {
    std::vector<Point> phase, all, forward;
    for (Point x; std::cin >> x[0] >> x[1] >> x[2] >> x[3] >> x[4] >> x[5];) phase.push_back(x);
    if (phase.size() != 380) { std::puts("FAIL 380 lines expected"); return 1; }
    std::vector<Point> single = phase;
    for (Point& x : single) for (I& v : x) v *= 2;
    for (size_t i = 0; i < 380; i++) for (size_t j = 0; j < 380; j++) {
        Point x;
        for (int d = 0; d < 6; d++) x[d] = 2*((phase[j][d] - phase[i][d] + Q) % Q);
        all.push_back(x);
        if (i <= j) forward.push_back(x);
    }
    const bool ok = covering("fixed reference", single, 168932907502861)
        && covering("two free zeros", all, 85498256042227) && covering("start before end", forward, 97632965742152);
    if (ok) std::puts("PASS 3 checks");
    return !ok;
}
