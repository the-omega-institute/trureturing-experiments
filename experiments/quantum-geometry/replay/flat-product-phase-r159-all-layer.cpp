#ifdef NDEBUG
#error "Compile with assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <vector>
#include <memory>
#include <openssl/bn.h>
#include <openssl/evp.h>

using Score = std::array<int, 6>;
class Big {
    std::unique_ptr<BIGNUM, decltype(&BN_free)> n{BN_new(),BN_free};
    static BN_CTX* context() {
        static thread_local std::unique_ptr<BN_CTX, decltype(&BN_CTX_free)> ctx{BN_CTX_new(),BN_CTX_free};
        assert(ctx);
        return ctx.get();
    }
public:
    Big(uint64_t value=0) { assert(n && BN_set_word(n.get(),value)); }
    Big(const Big& other) : Big() { assert(BN_copy(n.get(),other.n.get())); }
    Big(Big&&) noexcept = default;
    Big& operator=(Big other) { n.swap(other.n); return *this; }
    Big& operator+=(const Big& r) { assert(BN_add(n.get(),n.get(),r.n.get())); return *this; }
    Big& operator-=(const Big& r) { assert(BN_sub(n.get(),n.get(),r.n.get())); return *this; }
    Big& operator*=(const Big& r) { assert(BN_mul(n.get(),n.get(),r.n.get(),context())); return *this; }
    friend Big operator+(Big l,const Big& r) { return l+=r; }
    friend Big operator-(Big l,const Big& r) { return l-=r; }
    friend Big operator*(Big l,const Big& r) { return l*=r; }
    friend Big operator/(const Big& l,const Big& r) {
        Big out;
        assert(BN_div(out.n.get(),nullptr,l.n.get(),r.n.get(),context()));
        return out;
    }
    friend Big abs(Big x) { BN_set_negative(x.n.get(),0); return x; }
    bool zero() const { return BN_is_zero(n.get()); }
    bool positive() const { return !BN_is_negative(n.get()) && !zero(); }
    uint64_t as_u64() const {
        assert(!BN_is_negative(n.get()) && BN_num_bits(n.get())<=63);
        return BN_get_word(n.get());
    }
    int32_t as_i32() const {
        assert(!BN_is_negative(n.get()) && BN_num_bits(n.get())<=31);
        return BN_get_word(n.get());
    }
};
static_assert(sizeof(BN_ULONG)>=8);
constexpr int H = 279;
constexpr uint64_t D = 1000000000, U = 1000000000000;
constexpr uint64_t FINE_D = uint64_t{1}<<40, FINE_U = uint64_t{1}<<40;
constexpr uint64_t ANCHOR = 54139953;
static_assert(125*FINE_U < INT64_MAX);
constexpr int64_t Q = int64_t{1} << 30;
constexpr std::array<unsigned, 8> flips{0, 5, 10, 15, 28, 25, 22, 19};
constexpr std::array<int, 8> cls{1, -1, -1, 1, -1, 1, 1, -1};
constexpr std::array<std::array<int,2>,6> axes{{{0,1},{2,-1},{3,-1},{-1,-1},{4,-1},{5,-1}}};
constexpr std::array<int,6> perm{0,2,1,3,4,5};
constexpr unsigned swap_pair(unsigned mask) {
    return ((mask & 5) << 1) | ((mask & 10) >> 1) | (mask & 16);
}

struct Geometry {
    Score cap, stride;
    unsigned orbit[32][32]{};
    std::vector<int> ids;
    std::vector<Score> reps;
    int pairs, dense;

    int slot(int p, int q, int c, int z, unsigned mask) const {
        return ((((p*pairs + q) * (cap[4]+1) + c) * (cap[5]+1) + z)*32) + mask;
    }
    std::pair<int,bool> key(const Score& s) const {
        Score m{};
        unsigned mask = 0, support = 0;
        for (int e=0; e<6; ++e) m[e]=std::abs(s[e]);
        for (int e=0; e<5; ++e) {
            if (s[e]<0) mask |= 1u << e;
            if (s[e]!=0) support |= 1u << e;
        }
        int p=m[0]*(cap[2]+1)+m[2], q=m[1]*(cap[2]+1)+m[3];
        const bool swap=p>q;
        if (swap) {
            std::swap(p,q);
            mask=swap_pair(mask);
            support=swap_pair(support);
        }
        const auto lookup=ids[slot(p,q,m[4],m[5],orbit[support][mask])];
        assert(lookup>=0);
        return {lookup,swap};
    }
    int index(const Score& s) const {
        int i=0;
        for (int e=0; e<6; ++e) i+=stride[e]*(s[e]+cap[e]);
        return i;
    }
    explicit Geometry(Score caps): cap(caps) {
        pairs=(cap[0]+1)*(cap[2]+1);
        stride[0]=1;
        for (int e=1; e<6; ++e) stride[e]=stride[e-1]*(2*cap[e-1]+1);
        dense=stride[5]*(2*cap[5]+1);
        ids.assign(pairs*pairs*(cap[4]+1)*(cap[5]+1)*32,-1);
        for (unsigned support=0; support<32; ++support) {
            for (unsigned mask=0; mask<32; ++mask) {
                orbit[support][mask]=31;
                for (unsigned f:flips)
                    orbit[support][mask]=std::min(orbit[support][mask],(mask^f)&support);
            }
        }
        for (int p=0; p<pairs; ++p) for (int q=p; q<pairs; ++q)
            for (int c=0; c<=cap[4]; ++c) {
                Score s{p/(cap[2]+1),q/(cap[2]+1),p%(cap[2]+1),q%(cap[2]+1),c,0};
                unsigned support=0;
                for (int e=0; e<5; ++e) if (s[e]) support|=1u<<e;
                for (unsigned mask=0; mask<32; ++mask) {
                    if (mask!=orbit[support][mask]) continue;
                    for (int z=0; z<=cap[5]; ++z) {
                        Score r=s;
                        r[5]=z;
                        for (int e=0; e<5; ++e) if (mask&(1u<<e)) r[e]=-r[e];
                        ids[slot(p,q,c,z,mask)]=reps.size();
                        reps.push_back(r);
                        assert((key(r)==std::pair<int,bool>(int(reps.size()-1),false)));
                    }
                }
            }
    }
};

struct Planner {
    using Pair = std::array<Big,2>;
    std::array<uint64_t,6> agree{}, disagree{};
    std::array<std::vector<Pair>,6> powers;
    Planner(const Score& cap, uint64_t tune, uint64_t shared_penalty) {
        for (int e=0; e<6; ++e) {
            const uint64_t transfer=e<2 ? shared_penalty : 2*tune;
            agree[e]=2*D*14/125-transfer;
            disagree[e]=2*D*6/125+transfer;
            powers[e].push_back({1,1});
            for (int k=1;k<=cap[e];++k)
                powers[e].push_back({powers[e][k-1][0]*agree[e],powers[e][k-1][1]*disagree[e]});
        }
    }
    struct Posterior {
        Big mass=0, margin=0;
        std::array<Big,5> positive{};
    };
    Posterior posterior(const Score& s, bool marginals) const {
        Posterior p;
        for (unsigned f=0; f<8; ++f) {
            Big w=1;
            for (int e=0; e<5; ++e) {
                const bool negative=flips[f]&(1u<<e);
                w*=powers[e][std::abs(s[e])][negative ? s[e]>0 : s[e]<0];
            }
            p.mass+=w;
            if (cls[f]>0) p.margin+=w;
            else p.margin-=w;
            if (marginals)
                for (int e=0;e<5;++e) if (!(flips[f]&(1u<<e))) p.positive[e]+=w;
        }
        return p;
    }
};

struct GeometryRow {
    std::array<int,12> to{};
    std::array<int32_t,12> weight{};
};

std::vector<std::vector<uint8_t>> plan(const Geometry& g, const Planner& model) {
    const size_t n=g.reps.size();
    std::vector<GeometryRow> rows(n);
    std::vector<int32_t> before(n), after(n);
    std::vector<std::vector<uint8_t>> actions(H+1, std::vector<uint8_t>(n));
    const size_t step=g.cap[5]+1;
    assert(n%step==0);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static)
#endif
    for(size_t first=0;first<n;first+=step) {
        const auto p=model.posterior(g.reps[first],true);
        for(size_t i=first;i<first+step;++i) {
        const Score& s=g.reps[i];
        const auto& zp=model.powers[5][s[5]];
        const Big num=abs(p.margin)*(zp[0]-zp[1])*Q;
        const Big den=p.mass*(zp[0]+zp[1]);
        before[i]=(num/den).as_i32();
        auto& row=rows[i];
        for (int e=0;e<6;++e) {
            const Big mass=e<5 ? p.mass : zp[0]+zp[1];
            const Big positive=e<5 ? p.positive[e] : zp[0];
            if (std::abs(s[e])==g.cap[e]) continue;
            for (int side=0;side<2;++side) {
                const int k=2*e+side;
                Score r=s;
                r[e]+=side ? -1 : 1;
                row.to[k]=g.key(r).first;
                const Big aligned=side ? mass-positive : positive;
                const Big w=model.disagree[e]*mass+(model.agree[e]-model.disagree[e])*aligned;
                row.weight[k]=((Q*w)/(2*D*mass)).as_i32();
            }
        }
    }
    }
    for (int h=1;h<=H;++h) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static)
#endif
        for (size_t i=0;i<n;++i) {
            const auto& row=rows[i];
            const int64_t v=before[i];
            std::array<int64_t,6> delta{};
            for (int e=0;e<6;++e) {
                const int k=2*e;
                delta[e]=row.weight[k]*(before[row.to[k]]-v)+
                    row.weight[k+1]*(before[row.to[k+1]]-v);
            }
            const std::array<int64_t,6> candidates{delta[0]+delta[1],delta[2],delta[3],0,delta[4],delta[5]};
            const auto it=std::max_element(candidates.begin(),candidates.end());
            const int choice=it-candidates.begin();
            actions[h][i]=choice;
            after[i]=v+(*it/Q);
        }
        before.swap(after);
    }
    std::cout << "planning_grid_reliability=" << before[0] << "/" << Q << std::endl;
    return actions;
}

std::vector<uint32_t> orient(const Geometry& g, const Planner& model,
                             std::vector<int64_t>& initial) {
    assert(g.reps.size() < (1u<<25));
    const auto cap=g.cap;
    std::vector<uint32_t> state(g.dense);
#ifdef _OPENMP
    #pragma omp parallel for collapse(2) schedule(static)
#endif
    for (int c=-cap[4];c<=cap[4];++c)
        for (int a=-cap[3];a<=cap[3];++a)
            for (int b=-cap[2];b<=cap[2];++b)
                for (int y=-cap[1];y<=cap[1];++y)
                    for (int x=-cap[0];x<=cap[0];++x) {
                        const auto posterior=model.posterior({x,y,b,a,c,0},false);
                        const auto& margin=posterior.margin;
                        const Big magnitude=abs(margin)*10000;
                        const Big difference=posterior.mass-magnitude;
                        // Store a signed vote on the dyadic grid, clipped to one.
                        const uint64_t mag=difference.positive()
                           ? ((magnitude*FINE_U)/posterior.mass).as_u64() : FINE_U;
                        const int64_t phase_vote=margin.positive() ? int64_t(mag) : -int64_t(mag);
                        for (int z=-cap[5];z<=cap[5];++z) {
                            const Score s{x,y,b,a,c,z};
                            const auto [slot,swap]=g.key(s);
                            unsigned live=0;
                            for (int e=0;e<6;++e)
                                if (std::abs(s[e])<cap[e]) live|=1u<<e;
                            const int64_t vote = z>0 ? phase_vote : (z<0 ? -phase_vote : 0);
                            const int i=g.index(s);
                            state[i] = (uint32_t(slot)<<7) | (unsigned(swap)<<6) | live;
                            initial[i] = vote;
                        }
                    }
    return state;
}

// floor of nominal expectation, then subtract a ceiling of TV times span.
// Each operation rounds conservatively by less than one signed grid unit.
int64_t lower_row(int64_t numerator, uint64_t span, uint64_t tv) {
    const int64_t nominal=numerator>=0 ? numerator/125 : (numerator-124)/125;
    const uint64_t penalty=(static_cast<__uint128_t>(tv)*span+FINE_D-1)>>40;
    return nominal-int64_t(penalty);
}

struct FixedFixture {
    float weight;
    int index;
};
using FixtureSet = std::array<FixedFixture, 16>;

std::vector<FixtureSet> fixed_fixtures(const Geometry& g, const Planner& model) {
    std::array<std::vector<double>, 6> ratios;
    for (int e=0;e<6;++e) {
        ratios[e].push_back(1.0);
        for (int k=1;k<=g.cap[e];++k)
            ratios[e].push_back(ratios[e].back()*double(model.disagree[e])/double(model.agree[e]));
    }
    std::vector<FixtureSet> states(g.reps.size());
    #pragma omp parallel for schedule(static)
    for (size_t i=0;i<g.reps.size();++i) {
        const Score& score=g.reps[i];
        for (int f=0;f<16;++f) {
            const unsigned signs=flips[f%8] | ((f/8u)<<5);
            Score oriented;
            double weight=1.0;
            for (int e=0;e<6;++e) {
                oriented[e]=(signs&(1u<<e)) ? -score[e] : score[e];
                if (oriented[e]<0) weight*=ratios[e][-oriented[e]];
            }
            auto& record=states[i][f];
            record.weight=weight;
            record.index=g.index(oriented);
        }
    }
    return states;
}

uint64_t select_actions(const Geometry& g, const std::vector<FixtureSet>& fixtures,
                       const std::vector<int64_t>& before, std::vector<uint8_t>& action,
                       uint64_t tv) {
    uint64_t changed=0;
    #pragma omp parallel for schedule(static) reduction(+:changed)
    for (size_t i=0;i<g.reps.size();++i) {
        const Score& score=g.reps[i];
        std::array<double,6> cost{};
        for (const auto& f:fixtures[i]) {
            const int index=f.index;
            const int64_t stay=before[index];
            std::array<int64_t,6> deltas{};
            std::array<int64_t,6> lows, highs;
            lows.fill(stay);
            highs.fill(stay);
            for (int e=0;e<6;++e) {
                if (std::abs(score[e])==g.cap[e]) continue;
                const int64_t miss=before[index-g.stride[e]], hit=before[index+g.stride[e]];
                deltas[e]=int64_t(6*miss+14*hit)-int64_t(20*stay);
                lows[e]=std::min({stay,miss,hit});
                highs[e]=std::max({stay,miss,hit});
            }
            const double r=double(tv)/FINE_D;
            for (int a: {0,1,2,4,5}) {
                const int e=axes[a][0];
                const int second=axes[a][1];
                const int64_t delta=deltas[e]+(second<0 ? 0 : deltas[second]);
                const auto low=second<0 ? lows[e] : std::min(lows[e],lows[second]);
                const auto high=second<0 ? highs[e] : std::max(highs[e],highs[second]);
                cost[a]+=f.weight*(double(delta)/125 - r*double(high-low));
            }
        }
        const auto best=std::max_element(cost.begin(),cost.end())-cost.begin();
        if (cost[best]>cost[action[i]]+0.02) {
            action[i]=best;
            ++changed;
        }
    }
    return changed;
}

int64_t certify(const Geometry& g, std::vector<std::vector<uint8_t>>& actions,
              const std::vector<uint32_t>& state, std::vector<int64_t> before,
              uint64_t tv, const std::vector<FixtureSet>& fixtures) {
    std::vector<int64_t> after(g.dense);
    uint64_t changed=0;
    for (int h=1;h<=H;++h) {
        // Select the action for this layer once, then certify that action.
        changed+=select_actions(g,fixtures,before,actions[h],tv);
        #pragma omp parallel for schedule(static)
        for (int i=0;i<g.dense;++i) {
            const auto spec=state[i];
            int action=actions[h][spec>>7];
            if (spec&64) action=perm[action];
            int stay=125;
            const int64_t v=before[i];
            int64_t lo=v, hi=v, value=0;
            for (int e:axes[action]) {
                if (e<0 || !(spec&(1u<<e))) continue;
                stay-=20;
                const int64_t missed=before[i-g.stride[e]], hit=before[i+g.stride[e]];
                value+=6*missed+14*hit;
                lo=std::min({lo,missed,hit});
                hi=std::max({hi,missed,hit});
            }
            value+=stay*v;
            after[i]=std::max(-int64_t(FINE_U),lower_row(value,hi-lo,tv));
        }
        before.swap(after);
        if(h%32==0 || h==H) std::cout << "completed_layer=" << h << std::endl;
    }
    std::cout << "switched_entries=" << changed << std::endl;
    return before[g.index({})];
}

// One byte per action, in increasing remaining time and representative order.
void print_policy_digest(const std::vector<std::vector<uint8_t>>& actions) {
    const std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx{
        EVP_MD_CTX_new(), EVP_MD_CTX_free};
    assert(ctx && EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) == 1);
    for (int h=1; h<=H; ++h)
        assert(EVP_DigestUpdate(ctx.get(), actions[h].data(), actions[h].size()) == 1);
    std::array<unsigned char,32> digest{};
    unsigned length=0;
    assert(EVP_DigestFinal_ex(ctx.get(), digest.data(), &length) == 1);
    assert(length==digest.size());
    std::cout << "policy_sha256=" << std::hex << std::setfill('0');
    for (auto byte:digest) std::cout << std::setw(2) << unsigned(byte);
    std::cout << std::dec << std::endl;
}

int main() {
    const Geometry g({14,14,14,14,5,14});
    const Planner model(g.cap,50000,50000);
    std::cout << "caps=14,14,14,14,5,14 tune=50000 shared_penalty=50000"
              << " orbit_states=" << g.reps.size() << " oriented_states=" << g.dense << std::endl;
    auto actions=plan(g,model);
    const auto fixtures=fixed_fixtures(g,model);
    std::vector<int64_t> initial(g.dense);
    const auto state=orient(g,model,initial);
    std::cout << "orientation_complete" << std::endl;
    const auto lower=certify(g,actions,state,std::move(initial),ANCHOR,fixtures);
    print_policy_digest(actions);
    assert(lower>=-int64_t(FINE_U) && lower<=int64_t(FINE_U));
    std::cout << "terminal_rule=clipped_phase_margin_times_sign_z threshold=1/10000"
              << " raw_tv=" << ANCHOR << "/" << FINE_D
              << " signed_vote_lower=" << lower << "/" << FINE_U
              << " error_upper=" << int64_t(FINE_U)-lower << "/" << 2*FINE_U
              << " strict_pass=" << (10*lower>9*int64_t(FINE_U)) << std::endl;
}
