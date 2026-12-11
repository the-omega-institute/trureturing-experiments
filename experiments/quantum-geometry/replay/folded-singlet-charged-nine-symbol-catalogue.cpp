#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

using I = std::int64_t;
using W = __int128_t;
constexpr I unit = 1000000000000LL, budget = 19883426384000LL, epsilon = 2000*1289;
constexpr I signal_weight = 10000000, null_weight1 = 3928426, null_weight5 = 6385480;
constexpr std::array<I,9> null1{0,0,0,320,320,320,320,360,360};
constexpr std::array<I,9> null5{160,160,320,0,0,320,320,360,360};
constexpr std::array<I,9> signal0{140,60,200,120,120,320,320,360,360};
constexpr std::array<int,9> incumbent{7961,7634,7825,7817,7817,7821,7821,7821,7820};
constexpr I incumbent_d0 = 19915789682600LL;

struct State {
    int index;
    I size, miss;
};
struct Candidate {
    State state;
    I extra_cost;
};
struct Pair {
    int first, second;
    I size, miss, extra_cost;
};
struct Result {
    std::array<int,9> indices;
    I size, objective;
};

std::string decimal(W x) {
    if (x < 0) return "-" + decimal(-x);
    std::string result;
    do {
        result.push_back('0'+x%10);
        x/=10;
    } while (x);
    std::reverse(result.begin(),result.end());
    return result;
}

I size_before_nonjoint(I selected, I erasure, I other) {
    return std::max({640*erasure,320*(erasure+other),selected+320*std::max(erasure,other)});
}

Result evaluate(const std::vector<State>& bank, const std::array<int,9>& indices) {
    std::array<I,9> size{};
    I miss=0;
    for (int s=0;s<9;++s) {
        size[s]=bank[indices[s]].size;
        miss+=signal0[s]*bank[indices[s]].miss;
    }
    const I selected=std::max(320*size[1],160*(size[0]+size[1]))+320*size[2];
    return {indices,size_before_nonjoint(selected,size[3]+size[4],size[5]+size[6])
                    +360*(size[7]+size[8]),miss};
}

std::vector<Pair> combined(const std::vector<Candidate>& children, I extra_limit) {
    std::vector<Pair> pairs;
    for (std::size_t i=0; i<children.size(); ++i) {
        for (std::size_t j=i; j<children.size(); ++j) {
            const auto& a=children[i];
            const auto& b=children[j];
            const auto extra=a.extra_cost+b.extra_cost;
            if (extra>extra_limit) continue;
            pairs.push_back({a.state.index,b.state.index,a.state.size+b.state.size,a.state.miss+b.state.miss,extra});
        }
    }
    return pairs;
}

I price_size(int symbol) {
    return null1[symbol]*null_weight1+null5[symbol]*null_weight5;
}
I price_miss(int symbol) {
    return signal0[symbol]*signal_weight;
}
W cost(int symbol, const State& state) {
    return W(price_size(symbol))*state.size + W(price_miss(symbol))*state.miss;
}

Result solve(const std::vector<State>& bank, I cap) {
    Result best=evaluate(bank,incumbent);
    assert(best.size<=cap && best.objective==incumbent_d0);
    std::array<W,9> minimum{};
    std::array<int,9> minimizers{};
    W sum_minimum=0;
    for (int s=0; s<9; ++s) {
        for (const auto& row:bank) {
            const W value=cost(s,row);
            if (row.index==0 || value<minimum[s]) {
                minimum[s]=value;
                minimizers[s]=row.index;
            }
        }
        sum_minimum+=minimum[s];
    }
    const W unadjusted_lower = sum_minimum - W(null_weight1+null_weight5)*cap;
    const W max_extra = W(signal_weight)*best.objective - unadjusted_lower;
    assert(0<=max_extra && max_extra<1'000'000'000'000'000'000LL);

    std::array<std::vector<Candidate>,9> candidates;
    for (int s=0; s<9; ++s) {
        for (const auto& row:bank) {
            const W extra=cost(s,row)-minimum[s];
            if (extra<=max_extra) candidates[s].push_back({row,I(extra)});
        }
    }
    std::cout<<"cap "<<cap<<" sum_minimum "<<decimal(sum_minimum)<<" maximum_extra "<<decimal(max_extra)<<'\n';
    std::cout<<"minima";
    for (W x:minimum) std::cout<<' '<<decimal(x);
    std::cout<<'\n'<<"minimizers";
    for (int i:minimizers) std::cout<<' '<<i;
    std::cout<<'\n'<<"candidate_counts";
    for (const auto& choices:candidates) std::cout<<' '<<choices.size();
    std::cout<<'\n';
    for (int s : {3,5,7}) {
        assert(price_size(s)==price_size(s+1) && price_miss(s)==price_miss(s+1));
        assert(candidates[s].size()==candidates[s+1].size());
    }

    const auto e_pairs=combined(candidates[3],I(max_extra));
    const auto o_pairs=combined(candidates[5],I(max_extra));
    auto n_pairs=combined(candidates[7],I(max_extra));
    std::sort(n_pairs.begin(),n_pairs.end(),[](const Pair& a,const Pair& b){
        return std::tie(a.size,a.miss,a.first,a.second)<std::tie(b.size,b.miss,b.first,b.second);
    });
    std::vector<Pair> n_frontier;
    for (auto pair:n_pairs) {
        if (n_frontier.empty() || pair.miss<n_frontier.back().miss) n_frontier.push_back(pair);
    }
    std::cout<<"pair_counts "<<e_pairs.size()<<' '<<o_pairs.size()<<' '<<n_pairs.size()<<' '<<n_frontier.size()<<'\n';

    I enumerated=0, fitted=0;
    for (const auto& p:candidates[0]) {
        for (const auto& m:candidates[1]) {
            for (const auto& x:candidates[2]) {
                const I selected_extra=p.extra_cost+m.extra_cost+x.extra_cost;
                if (selected_extra>max_extra) continue;
                const I selected_size=std::max(320*m.state.size,160*(p.state.size+m.state.size))
                                       +320*x.state.size;
                const I selected_miss=140*p.state.miss+60*m.state.miss+200*x.state.miss;
                for (const auto& e:e_pairs) {
                    if (selected_extra+e.extra_cost>max_extra) continue;
                    for (const auto& o:o_pairs) {
                        if (selected_extra+e.extra_cost+o.extra_cost>max_extra) continue;
                        ++enumerated;
                        const I fixed_size=size_before_nonjoint(selected_size,e.size,o.size);
                        if (fixed_size>cap) continue;
                        const auto end=std::upper_bound(n_frontier.begin(),n_frontier.end(),(cap-fixed_size)/360,
                                      [](I size,const Pair& pair){return size<pair.size;});
                        if (end==n_frontier.begin()) continue;
                        ++fitted;
                        const auto& n=*std::prev(end);
                        const I objective=selected_miss+120*e.miss+320*o.miss+360*n.miss;
                        const I size=fixed_size+360*n.size;
                        if (std::tie(objective,size)<std::tie(best.objective,best.size)) {
                            best={{p.state.index,m.state.index,x.state.index,e.first,e.second,
                                   o.first,o.second,n.first,n.second},size,objective};
                        }
                    }
                }
            }
        }
    }
    const Result check=evaluate(bank,best.indices);
    assert(check.size==best.size && check.objective==best.objective && best.size<=cap);
    std::cout<<"enumerated "<<enumerated<<" fitted "<<fitted<<'\n';
    std::cout<<"minimum "<<best.size<<' '<<best.objective;
    for(int i:best.indices) std::cout<<' '<<i;
    std::cout<<'\n';
    return best;
}

int main(int argc, char** argv) {
    assert(argc==2);
    std::ifstream input(argv[1]);
    assert(input);
    std::vector<State> bank;
    State row{};
    int budget_node;
    while (input>>row.index>>budget_node>>row.size>>row.miss) {
        assert(row.index==int(bank.size()) && 0<=row.size && row.size<=unit && 0<=row.miss && row.miss<=unit);
        int ignored;
        for (int s=0;s<9;++s) assert(input>>ignored);
        bank.push_back(row);
    }
    assert(input.eof() && bank.size()==21505);
    solve(bank,budget);
    solve(bank,budget+epsilon);
}
