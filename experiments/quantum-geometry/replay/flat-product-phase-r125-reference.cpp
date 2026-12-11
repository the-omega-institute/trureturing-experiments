// Bellman enclosure with selective revelation and a final-shot class shift.
// The prefix recurrence matches flat-product-phase-selective-reveal.cpp.
// That historical source remains pinned by the stationary certificates.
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
#ifndef CAP
#define CAP 17
#endif
constexpr int shared = CAP;
constexpr int companion = CAP;
constexpr int bridge = CAP;
#ifndef ZCAP
#define ZCAP 22
#endif
constexpr int zcap = ZCAP;
#ifndef HORIZON
#define HORIZON 279
#endif
constexpr int horizon = HORIZON;
static_assert(horizon >= 2);
constexpr int pairs = (shared+2)*(companion+2);
constexpr int zstates = zcap+2;
constexpr int stride = 4*((zstates+3)/4);
constexpr Score caps{shared, shared, companion, companion, bridge};
constexpr u64 grid = u64{1} << 48;
constexpr u64 radius_denominator = 100000000000000ULL;
constexpr u64 denominator = 4*radius_denominator;

struct State { Score magnitude; int signs; };
struct Step { u32 target; double weight; };
using Steps = std::array<Step,10>;
using Reveals = std::array<Step,8>;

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

#include "flat-product-phase-two-shot.hpp"

int main(int argc, char** argv) {
    static_assert(std::numeric_limits<double>::is_iec559 &&
        std::numeric_limits<double>::digits == 53);
    assert(std::fegetround() == FE_TONEAREST);
    assert(argc == 2);
    const auto units = std::stoull(argv[1]);
    assert(units <= radius_denominator/10000);
    // Fine agreement cells at the double setting and four single settings.
    constexpr u64 nominal_high = 7*(denominator/125);
    const u64 double_high = nominal_high - units;
    const u64 single_high = nominal_high - 2*units;
    const std::array<u64,6> high{double_high,double_high,single_high,single_high,single_high,single_high};
    std::array<u64,6> low{};
    std::array<std::array<cpp_int,std::max(CAP,ZCAP)+2>,6> ph{}, pl{};
    for (int e = 0; e < 6; ++e) {
        assert(high[e] >= denominator/25 && high[e] <= nominal_high);
        low[e] = 2*(denominator/25)-high[e];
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
    std::vector<Reveals> disclosures(count);
    std::vector<double> old(count*stride), next(count*stride);
    std::array<std::array<Step,2>,zstates> zsteps{};
    for (int z = 0; z < zstates; ++z)
        zsteps[z] = scalar_z(z,high[5],low[5],ph[5][z],pl[5][z]);

    // Nominal one-step z reliability, conditional on existing z score.
    auto absolute = [](const cpp_int& n) { return n < cpp_int(0) ? -n : n; };
    std::array<double,zstates> z_mean{}, z_best{};
    for (int z = 0; z <= zcap; ++z) {
        const auto sum = ph[5][z]+pl[5][z];
        const auto diff = ph[5][z]-pl[5][z];
        z_mean[z] = rounded(diff,sum);
        const auto nominal = 105*diff
            + absolute(14*ph[5][z]-6*pl[5][z])
            + absolute(6*ph[5][z]-14*pl[5][z]);
        z_best[z] = rounded(nominal,125*sum);
    }
    z_mean[zcap+1] = z_best[zcap+1] = 1;
    const double tv = rounded(units,radius_denominator);

    // Both sides of the shared setting keep the same likelihood ratios.
    // The selector uses the two exact extremal scalings 1±u.
    const double routing = rounded(units,2*(radius_denominator*14/125)-units);
    std::cout << "routing_floor=" << u64(std::ldexp(routing,48)) << std::endl;

    // Base signed-hit rays for the weakened and strengthened edge;
    // "certain" is the additional mass at the true sign on the latter.
    const u64 alpha = 2*double_high, beta = 2*low[0];
    const double weak = rounded(alpha-beta-4*units, alpha-beta);
    const cpp_int gap(alpha-beta), twice(2*units), total(alpha+beta);
    const cpp_int base_den = cpp_int(alpha)*beta*gap;
    const double strong = rounded(base_den - twice*alpha*gap - twice*total*beta,base_den);
    const cpp_int pair_den = base_den*denominator;
    const cpp_int h2 = twice*total*alpha*alpha;
    const cpp_int l2 = twice*total*beta*beta;
    const cpp_int h_cap_minus_one = twice*total*alpha*beta;
    const cpp_int rev_cap_minus_one = h2-h_cap_minus_one;
    const cpp_int rev_cap = h2-l2;
    const cpp_int certain_num = cpp_int(2*units)*(alpha+beta);
    const cpp_int certain_den = cpp_int(beta)*denominator;
    std::cout << "weak_floor=" << u64(std::ldexp(weak,48))
              << " strong_floor=" << u64(std::ldexp(strong,48)) << std::endl;

    std::array<std::array<double,2>,zstates> z_prior{};
    for (int z=0; z<=zcap; ++z) {
        const auto sum = ph[5][z]+pl[5][z];
        z_prior[z]={rounded(ph[5][z],sum),rounded(pl[5][z],sum)};
    }
    std::vector<std::array<double, (LAST_Z+1)*6>> alternatives(count);
    unsigned impossible = 0;
    #pragma omp parallel for schedule(static) reduction(+:impossible)
    for (unsigned id = 0; id < count; ++id) {
        const auto [m, mask] = states[id];
        assert(geometry.locate(m,mask) == id);
        cpp_int mass = 0, category = 0;
        std::array<cpp_int,8> likelihoods{};
        std::array<cpp_int,5> positive{}, signed_positive{};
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
            likelihoods[f] = likelihood;
            mass += likelihood;
            const auto signed_weight = ((f ^ (f>>1) ^ (f>>2)) & 1) ? -likelihood : likelihood;
            category += signed_weight;
            for (int e = 0; e < 5; ++e) {
                if (signs & (1<<e)) continue;
                positive[e] += likelihood;
                signed_positive[e] += signed_weight;
            }
        }
        if (mass == 0) {
            ++impossible;
            continue;
        }
        for (int e = 0; e < 2; ++e) {
            if (m[e] > caps[e]) continue;
            const int bit = 1 << e;
            const int score = (mask & bit) ? -m[e] : m[e];
            const auto row_den = pair_den*mass;
            for (int side=0; side<2; ++side) {
                const auto agree = side ? mass-positive[e] : positive[e];
                const auto disagree = mass-agree;
                const int next_score = score+(side ? -2 : 2);
                const int target_m = std::abs(next_score);
                const int target_mask = (mask & ~bit) | ((next_score<0) ? bit : 0);
                Score child = m;
                if (target_m <= caps[e]+1) {
                    child[e] = std::min(target_m,caps[e]);
                    auto& move = disclosures[id][4*e+2*side];
                    move.target = geometry.locate(child,target_mask)*stride;
                    const auto& hi = (target_m <= caps[e]) ? h2 : h_cap_minus_one;
                    move.weight = rounded(hi*agree+l2*disagree,row_den);
                }
                if (target_m > caps[e] && !(agree == 0)) {
                    child[e] = caps[e]+1;
                    auto& reveal = disclosures[id][4*e+2*side+1];
                    reveal.target = geometry.locate(child,target_mask)*stride;
                    reveal.weight = rounded((target_m == caps[e]+1 ? rev_cap_minus_one : rev_cap)*agree,row_den);
                }
            }
        }
        const auto abs_class = absolute(category);
        std::array<double,8> geometry_prior{};
        for (int f=0;f<8;++f) geometry_prior[f]=rounded(likelihoods[f],mass);
        for (int z=0; z<=std::min(LAST_Z,zcap); ++z) {
            final_two::Weights prior{};
            for (int f=0;f<16;++f) prior[f]=geometry_prior[f&7]*z_prior[z][f>>3];
            for (int a=-1;a<5;++a)
                alternatives[id][z*6+a+1]=final_two::alternative(prior,a,tv);
        }
        const double geom_mean = rounded(abs_class,mass);
        std::array<cpp_int,5> edge_abs{};
        for (int e = 0; e < 5; ++e) {
            const auto& signed_agree = signed_positive[e];
            edge_abs[e] = absolute(6*category+8*signed_agree)
                + absolute(14*category-8*signed_agree);
        }
        auto nominal = 85*abs_class+edge_abs[0]+edge_abs[1];
        for (int e = 2; e < 5; ++e) {
            const auto singleton = 105*abs_class+edge_abs[e];
            if (nominal < singleton) nominal = singleton;
        }
        const double geom_best = rounded(nominal,125*mass);
        for (int z = 0; z <= zcap+1; ++z) {
            const double stop = geom_mean*z_mean[z];
            const double raw = std::max(geom_best*z_mean[z], geom_mean*z_best[z]);
            old[id*stride+z] = std::max(stop,raw-2*tv);
        }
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
    std::cout << "selective=1 high=" << high[0] << "," << high[1] << "," << high[5]
        << " denominator=" << denominator << " grid=" << grid << " caps="
        << shared << "," << shared << "," << companion << "," << companion << ","
        << bridge << "," << zcap << " states=" << count*zstates
        << " impossible_geometry_states=" << impossible << std::endl;

    // The precomputed probabilities are exact dyadics. Retain binary64
    // reliability through the iteration and certify its roundoff separately.
    for (int h = 2; h <= horizon; ++h) {
        u64 improved=0, strict_shared_improved=0;
        #pragma omp parallel reduction(+:improved,strict_shared_improved)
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
            const auto& d = disclosures[id];
            std::array<const double*,8> revealed{};
            for (unsigned k=0; k<d.size(); ++k)
                revealed[k] = old.data() + d[k].target;
            #pragma omp simd reduction(+:strict_shared_improved)
            for (int z = 0; z < zstates; ++z) {
                const double value = old_base[z];
                auto step = [&](int k) { return s[k].weight*(children[k][z]-value); };
                const double z_gain =
                    zsteps[z][0].weight*(old_base[zsteps[z][0].target]-value) +
                    zsteps[z][1].weight*(old_base[zsteps[z][1].target]-value);
                const double gx = step(0)+step(1);
                const double gy = step(2)+step(3);
                double shared_gain = gx+gy;
                if (h>2) {
                    shared_gain -= routing*std::abs(gx-gy);
                    const auto extra = [&](int k) {
                        return d[k].weight*(revealed[k][z]-value);
                    };
                    const double rx = (extra(0)+extra(1))+(extra(2)+extra(3));
                    const double ry = (extra(4)+extra(5))+(extra(6)+extra(7));
                    const double alternative = std::min(weak*gx+strong*gy+ry,
                                                        weak*gy+strong*gx+rx);
                    strict_shared_improved += (h % 50 == 0 || h == horizon)
                                         && alternative+1e-12<shared_gain;
                    shared_gain = std::min(shared_gain,alternative);
                }
                if (h==2 && z<=LAST_Z) {
                    const std::array<double,6> branch{0.0, shared_gain,
                        step(4)+step(5), step(6)+step(7), step(8)+step(9), z_gain};
                    double best=0, inherited=0;
                    for (int a=0;a<6;++a) {
                        const double selected=value+branch[a];
                        inherited=std::max(inherited,selected);
                        best=std::max(best,std::min(selected,alternatives[id][z*6+a]));
                    }
                    improved += best+1e-12<inherited;
                    next_base[z]=best;
                } else {
                    const double best = std::max({0.0,
                        shared_gain,
                        step(4)+step(5), step(6)+step(7), step(8)+step(9), z_gain});
                    next_base[z] = value + best;
                }
            }
        }
        }
        old.swap(next);
        if (h==2) {
            std::cout << "two_shot=1 last_z=" << LAST_Z << " improvement_count=" << improved << std::endl;
            decltype(alternatives)().swap(alternatives);
        }
        if (horizon < 50 || h % 50 == 0 || h >= horizon-1) {
            std::cout << "strict_shared_improved=" << strict_shared_improved << std::endl;
            const auto root_floor = static_cast<u64>(std::ldexp(old[0],48));
            std::cout << "h=" << h << " root_floor=" << root_floor
                << " risk_grid_numerator_ceiling=" << grid-root_floor
                << " root_hex=" << std::hexfloat << old[0] << std::defaultfloat << std::endl;
        }
    }
}
