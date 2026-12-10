// Exact nominal action selection and integer upper envelopes under conditional TV.
// OpenSSL BIGNUM retains the integer likelihood weights for the nominal controller.
#ifdef NDEBUG
#error "Compile with assertions enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <system_error>
#include <vector>
#include <openssl/bn.h>
#include <memory>

using Natural = std::unique_ptr<BIGNUM, decltype(&BN_free)>;
using Score = std::array<int,5>;

Natural nat() { return {BN_new(), BN_free}; }

struct Policy {
    Score cap;
    int horizon;
    uint64_t scale;
    uint64_t den;
};

constexpr Policy published{{10,10,9,9,11},280,10000000000,100000000};
constexpr Policy r68{{12,12,11,11,13},279,1000000000000,5000000000};
constexpr std::array<int,5> perm{0,2,1,3,4};
constexpr std::array<std::array<int,2>,5> axes{{{0,1},{2,-1},{3,-1},{-1,-1},{4,-1}}};

struct Key {
    int slot;
    bool swap;
};

int id(const Score& s, const Score& cap, const Score& stride) {
    int i = 0;
    for (int e=0; e<5; ++e) i += stride[e]*(s[e]+cap[e]);
    return i;
}

Key key(const Score& s, const Score& cap) {
    Score m;
    for (int e=0; e<5; ++e) m[e] = std::abs(s[e]);
    bool swap = std::pair{m[0],m[2]} > std::pair{m[1],m[3]};
    if (swap) {
        std::swap(m[0],m[1]);
        std::swap(m[2],m[3]);
    }
    int parity = m[0] && m[1] && m[2] && m[3] &&
        ((s[0]<0) ^ (s[1]<0) ^ (s[2]<0) ^ (s[3]<0));
    int i = m[0] + (cap[0]+1)*(m[1]+(cap[1]+1)*(m[2]+(cap[2]+1)*(m[3]+(cap[3]+1)*m[4])));
    return {2*i+parity, swap};
}

Natural margin(const Score& s) {
    std::array<std::array<BN_ULONG,2>,5> factors{};
    for (int e=0; e<5; ++e) {
        factors[e] = {1,1};
        for (int k=0; k<std::abs(s[e]); ++k) {
            factors[e][0] *= 3;
            factors[e][1] *= 7;
        }
    }
    auto result = nat(), likelihood = nat();
    assert(result && likelihood);
    for (int x : {-1,1}) for (int y : {-1,1})
        for (int c : {-1,1}) for (int z : {-1,1}) {
            Score t{x,y,x*c,y*c,z};
            assert(BN_one(likelihood.get()));
            for (int e=0; e<5; ++e)
                assert(BN_mul_word(likelihood.get(), factors[e][s[e]*t[e]>0]));
            if (x*y*c*z>0)
                assert(BN_add(result.get(),result.get(),likelihood.get()));
            else
                assert(BN_sub(result.get(),result.get(),likelihood.get()));
        }
    return result;
}

struct Row {
    std::array<int,2> to{};
    std::array<int,2> weight{};
};

template<const Policy& policy>
int replay(int argc, char** argv, int first_radius) {
    constexpr Score cap = policy.cap;
    constexpr Score stride{1,2*cap[0]+1,(2*cap[0]+1)*(2*cap[1]+1),
        (2*cap[0]+1)*(2*cap[1]+1)*(2*cap[2]+1),
        (2*cap[0]+1)*(2*cap[1]+1)*(2*cap[2]+1)*(2*cap[3]+1)};
    constexpr int size = stride[4]*(2*cap[4]+1);
    constexpr int horizon = policy.horizon;
    constexpr uint64_t scale = policy.scale;
    constexpr uint64_t den = policy.den;
    static_assert(den%125 == 0 && scale%2 == 0);
    static_assert(scale <= UINT64_MAX/125);
    static_assert(den*6/125 <= UINT64_MAX/den-2);
    static_assert(sizeof(BN_ULONG) >= 8);
    // Every nonconstant continuation has at least two raw labels in
    // each nonempty successor fiber, with total mass at least 6/125.
    std::vector<uint64_t> tolerances;
    for (int arg = first_radius; arg < argc; ++arg) {
        const std::string_view input(argv[arg]);
        uint64_t tolerance = 0;
        const auto end = input.data() + input.size();
        const auto parsed = std::from_chars(input.data(), end, tolerance);
        if (parsed.ec != std::errc{} || parsed.ptr != end || tolerance > den*6/125) {
            std::cerr << "Expected an integer conditional-TV numerator over "
                      << den << " at most " << den*6/125 << ".\n";
            return 2;
        }
        tolerances.push_back(tolerance);
    }

    std::vector<Score> representatives;
    std::vector<int> ids(2*(cap[0]+1)*(cap[1]+1)*(cap[2]+1)*(cap[3]+1)*(cap[4]+1),-1);
    for (int x=0; x<=cap[0]; ++x) for (int y=0; y<=cap[1]; ++y)
        for (int b=0; b<=cap[2]; ++b) for (int a=0; a<=cap[3]; ++a)
            for (int z=0; z<=cap[4]; ++z) {
                if (std::pair{x,b} > std::pair{y,a}) continue;
                for (int p=0; p<=int(x && y && b && a); ++p) {
                    Score s{x,y,p ? -b : b,a,z};
                    auto k=key(s,cap);
                    assert(!k.swap && ids[k.slot]==-1);
                    ids[k.slot]=representatives.size();
                    representatives.push_back(s);
                }
            }
    int count=representatives.size();
    assert(ids[key({},cap).slot]==0 && count < (1<<24));
    std::cout << count << " nominal signed-score orbits, " << size << " oriented states" << std::endl;
    std::vector<std::vector<uint8_t>> actions(horizon+1, std::vector<uint8_t>(count));
    // Finish nominal selection before allocating the oriented drift state.
    {
        std::vector<Natural> old_nominal, new_nominal;
        old_nominal.reserve(count);
        new_nominal.reserve(count);
        std::vector<std::array<Row,5>> rows(count);
        for (int i=0; i<count; ++i) {
            auto s=representatives[i];
            old_nominal.push_back(nat());
            new_nominal.push_back(nat());
            int z = s[4];
            s[4] = 1;
            auto m = margin(s);
            s[4] = z;
            BN_set_negative(m.get(), 0);
            assert(BN_mod_word(m.get(),4)==0);
            assert(BN_rshift(old_nominal[i].get(),m.get(),2));
            BN_ULONG high = 1, low = 1;
            for (int j = 0; j < z; ++j) {
                high *= 7;
                low *= 3;
            }
            assert(BN_mul_word(old_nominal[i].get(), high - low));
            for (int e=0; e<5; ++e) {
                if (std::abs(s[e])==cap[e]) continue;
                for (int side=0; side<2; ++side) {
                    int d=side ? 1 : -1;
                    auto next=s;
                    next[e]+=d;
                    rows[i][e].to[side]=ids[key(next,cap).slot];
                    assert(rows[i][e].to[side]>=0);
                    rows[i][e].weight[side]=s[e]*d<0 ? 42 : 2;
                }
            }
        }

        auto pow125=nat(), value=nat(), term=nat(), magnitude=nat(), units=nat();
        auto context=std::unique_ptr<BN_CTX, decltype(&BN_CTX_free)>(BN_CTX_new(), BN_CTX_free);
        assert(BN_one(pow125.get()));
        auto add_scaled = [&](const Natural& n, int coefficient) {
            assert(BN_copy(term.get(),n.get()));
            assert(BN_mul_word(term.get(),coefficient));
            assert(BN_add(value.get(),value.get(),term.get()));
        };
        for (int h=1; h<=horizon; ++h) {
            assert(BN_mul_word(pow125.get(),125));
            for (int i=0; i<count; ++i) {
                auto& best=new_nominal[i];
                for (int a=0; a<5; ++a) {
                    int stay=125;
                    BN_zero(value.get());
                    for (int e : axes[a]) {
                        if (e<0 || rows[i][e].weight[0]==0) continue;
                        stay-=20;
                        const auto& row=rows[i][e];
                        for (int j=0; j<2; ++j)
                            add_scaled(old_nominal[row.to[j]],row.weight[j]);
                    }
                    add_scaled(old_nominal[i],stay);
                    if (a==0 || BN_cmp(value.get(),best.get())>0) {
                        assert(BN_copy(best.get(),value.get()));
                        actions[h][i]=a;
                    }
                }
            }
            old_nominal.swap(new_nominal);
            if (h>=278) {
                assert(BN_copy(magnitude.get(),pow125.get()));
                assert(BN_mul_word(magnitude.get(),16));
                assert(BN_sub(value.get(),magnitude.get(),old_nominal[0].get()));
                assert(BN_mul_word(value.get(),10000000000000000ULL));
                assert(BN_mul_word(magnitude.get(),2));
                assert(BN_div(units.get(),nullptr,value.get(),magnitude.get(),context.get()));
                auto bound=BN_get_word(units.get());
                std::cout << "nominal " << h << " floor(1e16 risk) " << bound << std::endl;
            }
        }
    }
    if (tolerances.empty()) return 0;

    constexpr unsigned terminal_shift = 30;
    constexpr uint32_t action_mask = (uint32_t{1} << terminal_shift) - 1;
    std::vector<uint32_t> states(size);
    for (int x=-cap[0]; x<=cap[0]; ++x) for (int y=-cap[1]; y<=cap[1]; ++y)
        for (int b=-cap[2]; b<=cap[2]; ++b) for (int a=-cap[3]; a<=cap[3]; ++a) {
            auto m=margin({x,y,b,a,1});
            for (int z=-cap[4]; z<=cap[4]; ++z) {
                Score s{x,y,b,a,z};
                auto k=key(s,cap);
                int index=id(s,cap,stride);
                int canonical=ids[k.slot];
                assert(canonical>=0);
                uint32_t live=0;
                for (int e=0; e<5; ++e)
                    live |= uint32_t(std::abs(s[e])<cap[e]) << e;
                states[index]=uint32_t(canonical)*64+uint32_t(k.swap)*32+live;
                const uint32_t loss=z==0 || BN_is_zero(m.get()) ? 1 :
                    ((!BN_is_negative(m.get()))==(z>0) ? 0 : 2);
                states[index]|=loss<<terminal_shift;
            }
        }

    for (const uint64_t tolerance : tolerances) {
        std::vector<uint64_t> old(size), next(size);
        for (int i=0; i<size; ++i) old[i]=(states[i]>>terminal_shift)*(scale/2);
        for (int h=1; h<=horizon; ++h) {
            for (int i=0; i<size; ++i) {
                uint32_t spec=states[i];
                int action=actions[h][(spec&action_mask)>>6];
                if (spec&32) action=perm[action];
                int stay=125;
                uint64_t lo=old[i], hi=lo;
                uint64_t value=0;
                for (int e : axes[action]) {
                    if (e<0 || !(spec&(1<<e))) continue;
                    stay-=20;
                    uint64_t low=old[i-stride[e]], high=old[i+stride[e]];
                    value+=6ULL*low+14ULL*high;
                    lo=std::min({lo,low,high});
                    hi=std::max({hi,low,high});
                }
                value+=uint64_t(stay)*old[i];
                // Split both terms before rounding to keep the accepted
                // radius range in uint64_t.
                const uint64_t spread=hi-lo;
                const uint64_t remainder=(den/125)*(value%125)+
                    tolerance*(spread%den);
                next[i]=value/125+tolerance*(spread/den)+(remainder+den-1)/den;
            }
            old.swap(next);
            if (h>=278) {
                const uint64_t up = old[id({},cap,stride)];
                const uint64_t down = up >= uint64_t(h) ? up-h : 0;
                if constexpr (&policy == &published) {
                    if (tolerance == 4730 && h == 279)
                        assert(up == 499999655 && up < scale/20);
                    if (tolerance == 10449 && h == 280)
                        assert(up == 499999725 && up < scale/20);
                } else if (h == 279) {
                    if (tolerance == 237649)
                        assert(up == 49999999647 && up < scale/20);
                    if (tolerance == 237650)
                        assert(down == 50000001053 && down > scale/20);
                }
                std::cout << "robust " << tolerance << "/" << den << " h " << h
                    << " grid risk [" << down << "," << up << "]/" << scale << std::endl;
            }
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string_view(argv[1]) == "--r68-279")
        return replay<r68>(argc,argv,2);
    return replay<published>(argc,argv,1);
}
