// Exact cap-15 revelation relaxation for the 52.9 ppm balanced law.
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
#include <cassert>
#include <cstdint>

class Integer {
    BIGNUM* n;
    static BN_CTX* context() {
        struct Context {
            BN_CTX* ptr = BN_CTX_new();
            ~Context() { BN_CTX_free(ptr); }
        };
        static Context ctx;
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
constexpr int shared = 15;
constexpr int companion = 15;
constexpr int bridge = 15;
constexpr int zcap = 15;
constexpr int horizon = 279;
constexpr int pairs = (shared+2)*(companion+2);
constexpr int zstates = zcap+2;
constexpr Score caps{shared, shared, companion, companion, bridge};
constexpr u64 grid = u64{1} << 32;
constexpr int denominator = 40000000;

struct State { Score magnitude; int signs; };
struct Step { u32 target; u64 weight; };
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

u64 rounded(const cpp_int& numerator, const cpp_int& den) {
    return (grid*numerator/den).word();
}

std::array<Step,2> scalar_z(int z, int high, int low,
        const cpp_int& ph, const cpp_int& pl) {
    if (z < zcap) {
        const cpp_int total = denominator*(ph+pl);
        return {{{u32(z+1),rounded(2*(high*ph+low*pl),total)},
                 {u32(z == 0 ? 1 : z-1),rounded(2*(low*ph+high*pl),total)}}};
    }
    if (z == zcap)
        return {{{zcap+1,rounded(4*ph,25*(ph+pl))},
                 {zcap+1,rounded(4*pl,25*(ph+pl))}}};
    return {{{u32(z),0},{u32(z),0}}};
}

i64 contribution(Step s, unsigned offset, u64 value, const u64* old) {
    return i64(s.weight)*(i64(old[s.target+offset])-i64(value));
}

int main() {
    // Fine agreement cells at the double setting and four single settings.
    constexpr std::array<int,6> high{2239471,2239471,2238942,2238942,2238942,2238942};
    std::array<int,6> low{};
    std::array<std::array<cpp_int,17>,6> ph{}, pl{};
    for (int e = 0; e < 6; ++e) {
        assert(high[e] >= 1600000 && high[e] <= 2240000);
        low[e] = 3200000-high[e];
        ph[e][0] = pl[e][0] = 1;
        for (int j = 1; j <= 16; ++j) {
            ph[e][j] = high[e]*ph[e][j-1];
            pl[e][j] = low[e]*pl[e][j-1];
        }
    }

    const Geometry geometry(true);
    const auto& states = geometry.states;
    const unsigned count = states.size();
    std::vector<Steps> transitions(count);
    std::vector<u64> old(count*zstates), next(count*zstates);
    std::array<std::array<Step,2>,zstates> zsteps{};
    for (int z = 0; z < zstates; ++z)
        zsteps[z] = scalar_z(z,high[5],low[5],ph[5][z],pl[5][z]);

    unsigned impossible = 0;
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
            old[id*zstates+z] = rounded(category*(ph[5][z]-pl[5][z]),
                mass*(ph[5][z]+pl[5][z]));
        old[id*zstates+zcap+1] = rounded(category,mass);
        for (int e = 0; e < 5; ++e) {
            const int bit = 1<<e;
            for (int side = 0; side < 2; ++side) {
                auto& step = transitions[id][2*e+side];
                if (m[e] > caps[e]) continue;
                cpp_int agree = side ? mass-positive[e] : positive[e];
                Score child = m;
                bool negative = side != 0;
                // A cap hit reveals the true sign instead of the usual score.
                if (m[e] == caps[e]) {
                    if (agree == 0) continue;
                    child[e] += 1;
                    step.weight = rounded(4*agree,25*mass);
                } else {
                    const int signed_next = (mask & bit ? -m[e] : m[e]) + (side ? -1 : 1);
                    child[e] = std::abs(signed_next);
                    negative = signed_next < 0;
                    step.weight = rounded(2*(low[e]*mass+(high[e]-low[e])*agree),denominator*mass);
                }
                step.target = geometry.locate(child,(mask & ~bit) | (negative ? bit : 0))*zstates;
            }
        }
    }
    assert(geometry.locate({},0) == 0);
    assert(count*zstates == 41810769 && impossible == 577);
    std::cout << "high=" << high[0] << "," << high[1] << "," << high[5]
        << " denominator=" << denominator << " grid=" << grid << " caps="
        << shared << "," << shared << "," << companion << "," << companion << ","
        << bridge << "," << zcap << " states=" << count*zstates
        << " impossible_geometry_states=" << impossible << std::endl;

    // Floor each hit weight, assign residual mass to stay, then floor reliability.
    for (int h = 1; h <= horizon; ++h) {
        for (unsigned id = 0; id < count; ++id) {
            const auto& s = transitions[id];
            const u64* old_base = old.data() + id*zstates;
            for (unsigned z = 0; z < zstates; ++z) {
                const u64 value = old_base[z];
                auto step = [&](int k) { return contribution(s[k],z,value,old.data()); };
                const i64 best = std::max({
                    i64(0), step(0)+step(1)+step(2)+step(3),
                    step(4)+step(5), step(6)+step(7), step(8)+step(9),
                    contribution(zsteps[z][0],0,value,old_base) +
                    contribution(zsteps[z][1],0,value,old_base)
                });
                next[id*zstates+z] = value+(u64(best)>>32);
            }
        }
        old.swap(next);
        if (h == 278) assert(old[0] == 3861294372ULL);
        if (h == 279) assert(old[0] == 3865464663ULL);
        if (h >= 278)
            std::cout << "h=" << h << " root=" << old[0]
                << " risk_grid_numerator=" << grid-old[0] << std::endl;
    }
}
