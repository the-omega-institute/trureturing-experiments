#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>

using Cell = std::uint32_t;
using Wide = std::uint64_t;
constexpr Wide unit = (Wide{1} << 32) - 1;
struct Atom { int shift; Cell weight; };
using Action = std::array<Atom,12>;

int main() {
    int radius, cap, count, cutoff_window, groups;
    assert(std::cin >> radius >> cap >> count >> cutoff_window >> groups);
    assert(radius > cutoff_window && cutoff_window > 0 && count > 0 && groups > 0);
    std::vector<Action> actions(count*groups);
    int pad = 0;
    for(auto& action : actions) {
        Wide weight_sum = 0;
        for(auto& atom : action) {
            assert(std::cin >> atom.shift >> atom.weight);
            assert(-radius <= atom.shift && atom.shift <= radius);
            pad = std::max(pad, std::abs(atom.shift));
            weight_sum += atom.weight;
        }
        assert(weight_sum <= unit);
    }
    const int center = radius + pad;
    const int last = pad + 2*radius;
    std::vector<Cell> previous(2*center+1), next(previous.size());
    for(int j=pad;j<=last;++j) assert(std::cin >> previous[j]);
    assert(std::cin >> std::ws && std::cin.eof());
    for(int time=1;time<=cap;++time) {
        for(int state=pad;state<=last;++state) {
            const auto value=[&](int index) {
                Wide sum = 0;
                for(auto atom : actions[index])
                    sum += Wide(atom.weight)*previous[state+atom.shift];
                return std::pair(sum,index);
            };
            // This selects an actual action even if rounding disturbs concavity.
            // The two omitted parts of each interval are irrelevant to validity.
            auto best=std::pair(Wide(0),0);
            for(int group=0;group<groups;++group) {
                const int start=group*count;
                int lo=start, hi=start+count-1;
                auto local=std::pair(Wide(0),0);
                while(hi-lo>8) {
                    const int first=lo+(hi-lo)/3, second=hi-(hi-lo)/3;
                    const auto x=value(first), y=value(second);
                    local=std::max({local,x,y});
                    if(x.first<y.first) lo=first+1;
                    else if(x.first>y.first) hi=second-1;
                    else { lo=first; hi=second; }
                }
                for(int k=lo;k<=hi;++k) local=std::max(local,value(k));
                if(group>=2 && local.first<best.first) break;
                best=std::max(best,local);
            }
            next[state]=static_cast<Cell>(best.first/unit);
            if(time==cap && state==center) std::cout << "root_action_index " << best.second << '\n';
        }
        previous.swap(next);
        if(time>=cap-1) {
            std::cout << time;
            for(int k=-cutoff_window;k<=cutoff_window;++k) std::cout << ' ' << previous[center+k];
            std::cout << '\n';
        }
    }
}
