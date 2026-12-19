// Integer-enclosed Bellman calculation for the balanced sign-revelation experiment.
// All posterior and predictive weight preparation uses OpenSSL integers.
#ifdef NDEBUG
#error "Compile with assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <openssl/bn.h>
#include <omp.h>
#include <cassert>
#include <cstdint>
#include <cfenv>
#include <cmath>
#include <iomanip>

class Integer {
    BIGNUM* n;
    static BN_CTX* context() {
        struct Context {
            BN_CTX* ptr = BN_CTX_new();
            ~Context() { BN_CTX_free(ptr); }
        };
        static thread_local Context ctx;
        assert(ctx.ptr);
        return ctx.ptr;
    }
public:
    Integer(std::uint64_t value = 0) : n(BN_new()) {
        static_assert(sizeof(BN_ULONG) >= sizeof(value));
        assert(n && BN_set_word(n,value));
    }
    Integer(const Integer& other) : n(BN_dup(other.n)) { assert(n); }
    ~Integer() { BN_free(n); }
    Integer& operator=(const Integer& other) {
        if (this != &other) assert(BN_copy(n,other.n));
        return *this;
    }
    Integer& operator+=(const Integer& other) { assert(BN_add(n,n,other.n)); return *this; }
    Integer operator-() const {
        Integer copy(*this);
        BN_set_negative(copy.n,!BN_is_negative(n));
        return copy;
    }
    friend bool operator==(const Integer& a, const Integer& b) { return BN_cmp(a.n,b.n) == 0; }
    friend bool operator<(const Integer& a, const Integer& b) { return BN_cmp(a.n,b.n) < 0; }
    friend Integer operator+(const Integer& a, const Integer& b) {
        Integer c;
        assert(BN_add(c.n,a.n,b.n));
        return c;
    }
    friend Integer operator-(const Integer& a, const Integer& b) {
        Integer c;
        assert(BN_sub(c.n,a.n,b.n));
        return c;
    }
    friend Integer operator*(const Integer& a, const Integer& b) {
        Integer c;
        assert(BN_mul(c.n,a.n,b.n,context()));
        return c;
    }
    friend Integer operator/(const Integer& a, const Integer& b) {
        Integer c;
        assert(BN_div(c.n,nullptr,a.n,b.n,context()));
        return c;
    }
    std::uint64_t word() const {
        assert(!BN_is_negative(n) && BN_num_bits(n) < 64);
        return BN_get_word(n);
    }
};


using cpp_int = Integer;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i64 = std::int64_t;
using Score = std::array<int,5>;
#ifndef SELECTIVE
#define SELECTIVE 0
#endif
#ifndef CAP
#define CAP 15
#endif
constexpr int shared = CAP;
constexpr int companion = CAP;
constexpr int bridge = CAP;
#ifndef ZCAP
#define ZCAP 22
#endif
constexpr int zcap = ZCAP;
constexpr int horizon = 279;
constexpr int pairs = (shared+2)*(companion+2);
constexpr int zstates = zcap+2;
constexpr int stride = 4*((zstates+3)/4);
constexpr Score caps{shared, shared, companion, companion, bridge};
constexpr u64 grid = u64{1} << 48;
constexpr u64 denominator = 4000000000000ULL;

struct State { Score magnitude; int signs; };
struct Step { u32 target; double weight; };
using Steps = std::array<Step,10>;

int swap_companions(int mask) {
    return ((mask & 5) << 1) | ((mask & 10) >> 1) | (mask & 16);
}

int fixture_signs(int f) {
    const int x = f & 1, y = (f >> 1) & 1, c = (f >> 2) & 1;
    return x | (y << 1) | ((x^c) << 2) | ((y^c) << 3) | (c << 4);
}

class Geometry {
    std::array<std::array<int,32>,32> canonical{};
    std::vector<u32> ids;
    static constexpr u32 absent = std::numeric_limits<u32>::max();

    static int index(int p1, int p2, int c, int mask) {
        return 32*((bridge+2)*(pairs*p1+p2)+c)+mask;
    }

    static int support(const Score& m) {
        int s = 0;
        for (int e = 0; e < 5; ++e)
            if (m[e] != 0) s |= 1 << e;
        return s;
    }

public:
    std::vector<State> states;

    explicit Geometry(bool exchange) :
        ids(32*(bridge+2)*pairs*pairs, absent), exchange(exchange) {
        for (int s = 0; s < 32; ++s) {
            for (int m = 0; m < 32; ++m) {
                int best = 31;
                for (int f = 0; f < 8; ++f)
                    best = std::min(best, (m^fixture_signs(f)) & s);
                canonical[s][m] = best;
            }
        }
        for (int p1 = 0; p1 < pairs; ++p1) {
            for (int p2 = exchange ? p1 : 0; p2 < pairs; ++p2) {
                for (int c = 0; c <= bridge+1; ++c) {
                    Score m{p1/(companion+2), p2/(companion+2),
                        p1%(companion+2), p2%(companion+2), c};
                    const int s = support(m);
                    for (int mask = 0; mask < 32; ++mask) {
                        if (canonical[s][mask] != mask) continue;
                        ids[index(p1,p2,c,mask)] = states.size();
                        states.push_back({m,mask});
                    }
                }
            }
        }
    }

    u32 locate(const Score& m, int mask) const {
        int p1 = (companion+2)*m[0]+m[2];
        int p2 = (companion+2)*m[1]+m[3];
        int active = support(m);
        if (exchange && p1 > p2) {
            std::swap(p1,p2);
            mask = swap_companions(mask);
            active = swap_companions(active);
        }
        const u32 id = ids[index(p1,p2,m[4],canonical[active][mask])];
        assert(id != absent);
        return id;
    }

private:
    bool exchange;
};

double rounded(const cpp_int& numerator, const cpp_int& den) {
    const u64 integer = (grid*numerator/den).word();
    assert(integer <= grid);
    return std::ldexp(static_cast<double>(integer), -48);
}

std::array<Step,2> scalar_z(int z, u64 high, u64 low,
        const cpp_int& ph, const cpp_int& pl) {
    if (z < zcap) {
        const cpp_int total = denominator*(ph+pl);
        return {{{u32(z+1),rounded(2*(high*ph+low*pl),total)},
                 {u32(z == 0 ? 1 : z-1),rounded(2*(low*ph+high*pl),total)}}};
    }
    if (z == zcap) {
        const cpp_int total = denominator*(ph+pl);
        return {{{zcap+1,rounded(2*(high-low)*ph,total)},
                 {zcap-1,rounded(2*(low*ph+high*pl),total)}}};
    }
    return {{{u32(z),0},{u32(z),0}}};
}

int main(int argc, char** argv) {
    static_assert(SELECTIVE == 1);
    static_assert(std::numeric_limits<double>::is_iec559 &&
        std::numeric_limits<double>::digits == 53);
    assert(std::fegetround() == FE_TONEAREST);
    assert(argc == 2);
    const auto microppm = std::stoull(argv[1]);
    assert(microppm <= 100000000);
    // Fine agreement cells at the double setting and four single settings.
    const u64 double_high = 224000000000ULL - microppm;
    const u64 single_high = 224000000000ULL - 2*microppm;
    const std::array<u64,6> high{double_high,double_high,single_high,single_high,single_high,single_high};
    std::array<u64,6> low{};
    std::array<std::array<cpp_int,std::max(CAP,ZCAP)+2>,6> ph{}, pl{};
    for (int e = 0; e < 6; ++e) {
        assert(high[e] >= 160000000000ULL && high[e] <= 224000000000ULL);
        low[e] = 320000000000ULL-high[e];
        ph[e][0] = pl[e][0] = 1;
        for (int j = 1; j <= std::max(CAP,ZCAP)+1; ++j) {
            ph[e][j] = high[e]*ph[e][j-1];
            pl[e][j] = low[e]*pl[e][j-1];
        }
    }

    const Geometry geometry(true);
    const auto& states = geometry.states;
    const unsigned count = states.size();
    std::vector<Steps> transitions(count);
    std::vector<double> old(count*stride), next(count*stride);
    std::array<std::array<Step,2>,zstates> zsteps{};
    for (int z = 0; z < zstates; ++z)
        zsteps[z] = scalar_z(z,high[5],low[5],ph[5][z],pl[5][z]);

    unsigned impossible = 0;
    #pragma omp parallel for schedule(static) reduction(+:impossible)
    for (unsigned id = 0; id < count; ++id) {
        const auto [m, mask] = states[id];
        assert(geometry.locate(m,mask) == id);
        cpp_int mass = 0, category = 0;
        std::array<cpp_int,5> positive{};
        for (int f = 0; f < 8; ++f) {
            const int signs = fixture_signs(f);
            cpp_int likelihood = 1;
            for (int e = 0; e < 5; ++e) {
                const bool disagree = ((mask^signs) >> e) & 1;
                if (m[e] == caps[e]+1) {
                    if (disagree) {
                        likelihood = 0;
                        break;
                    }
                } else {
                    likelihood = likelihood*(disagree ? pl[e][m[e]] : ph[e][m[e]]);
                }
            }
            mass += likelihood;
            category += ((f ^ (f>>1) ^ (f>>2)) & 1) ? -likelihood : likelihood;
            for (int e = 0; e < 5; ++e)
                if (!(signs & (1<<e))) positive[e] += likelihood;
        }
        if (mass == 0) {
            ++impossible;
            continue;
        }
        if (category < 0) category = -category;
        for (int z = 0; z <= zcap; ++z)
            old[id*stride+z] = rounded(category*(ph[5][z]-pl[5][z]),
                mass*(ph[5][z]+pl[5][z]));
        old[id*stride+zcap+1] = rounded(category,mass);
        for (int e = 0; e < 5; ++e) {
            const int bit = 1<<e;
            for (int side = 0; side < 2; ++side) {
                auto& step = transitions[id][2*e+side];
                if (m[e] > caps[e]) continue;
                cpp_int agree = side ? mass-positive[e] : positive[e];
                Score child = m;
                bool negative = side != 0;
                // The excess outward mass discloses the agreeing sign.
                if (m[e] == caps[e] && side == bool(mask & bit)) {
                    if (agree == 0) continue;
                    child[e] += 1;
                    step.weight = rounded(2*(high[e]-low[e])*agree,denominator*mass);
                } else {
                    const int signed_next = (mask & bit ? -m[e] : m[e]) + (side ? -1 : 1);
                    child[e] = std::abs(signed_next);
                    negative = signed_next < 0;
                    step.weight = rounded(2*(low[e]*mass+(high[e]-low[e])*agree),denominator*mass);
                }
                step.target = geometry.locate(child,(mask & ~bit) | (negative ? bit : 0))*stride;
            }
        }
    }
    assert(geometry.locate({},0) == 0);
    std::cout << "selective=" << SELECTIVE << " high=" << high[0] << "," << high[1] << "," << high[5]
        << " denominator=" << denominator << " grid=" << grid << " caps="
        << shared << "," << shared << "," << companion << "," << companion << ","
        << bridge << "," << zcap << " states=" << count*zstates
        << " impossible_geometry_states=" << impossible << std::endl;

    // The precomputed probabilities are exact dyadics. Retain binary64
    // reliability through the iteration and certify its roundoff separately.
    for (int h = 1; h <= horizon; ++h) {
        #pragma omp parallel
        {
        assert(std::fegetround() == FE_TONEAREST);
        #pragma omp for schedule(static)
        for (unsigned id = 0; id < count; ++id) {
            const auto& s = transitions[id];
            const double* old_base = old.data() + id*stride;
            double* next_base = next.data() + id*stride;
            std::array<const double*,10> children{};
            for (unsigned index = 0; index < children.size(); ++index)
                children[index] = old.data() + s[index].target;
            #pragma omp simd
            for (int z = 0; z < zstates; ++z) {
                const double value = old_base[z];
                auto step = [&](int k) { return s[k].weight*(children[k][z]-value); };
                const double z_gain =
                    zsteps[z][0].weight*(old_base[zsteps[z][0].target]-value) +
                    zsteps[z][1].weight*(old_base[zsteps[z][1].target]-value);
                const double best = std::max({0.0,
                    (step(0)+step(1))+(step(2)+step(3)),
                    step(4)+step(5), step(6)+step(7), step(8)+step(9), z_gain});
                next_base[z] = value + best;
            }
        }
        }
        old.swap(next);
        if (h % 50 == 0 || h >= 278) {
            const auto root_floor = static_cast<u64>(std::ldexp(old[0],48));
            std::cout << "h=" << h << " root_floor=" << root_floor
                << " risk_grid_numerator_ceiling=" << grid-root_floor
                << " root_hex=" << std::hexfloat << old[0] << std::defaultfloat << std::endl;
        }
    }
}
