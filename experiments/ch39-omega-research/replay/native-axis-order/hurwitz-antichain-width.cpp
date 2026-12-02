// Weighted Dilworth computation for the squarefree heights in a finite band.
// Compile with c++ -O3 -std=c++17. The baseline split prime is 5.
#include <algorithm>
#include <cinttypes>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <queue>
#include <numeric>
#include <vector>
using U = std::uint64_t;
struct Arc { int to, reverse, capacity; };

class Network {
    std::vector<std::vector<Arc>> edges;
    std::vector<int> level, next;
    bool layers(int source, int sink) {
        std::fill(level.begin(), level.end(), -1);
        level[source] = 0;
        std::queue<int> q;
        q.push(source);
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (auto& e : edges[u]) {
                if (!e.capacity || level[e.to] >= 0) continue;
                level[e.to] = level[u] + 1;
                q.push(e.to);
            }
        }
        return level[sink] >= 0;
    }
    int push(int u, int sink, int limit) {
        if (u == sink) return limit;
        for (int& i = next[u]; i < static_cast<int>(edges[u].size()); ++i) {
            auto& e = edges[u][i];
            if (!e.capacity || level[e.to] != level[u]+1) continue;
            int amount = push(e.to, sink, std::min(limit, e.capacity));
            if (!amount) continue;
            e.capacity -= amount;
            edges[e.to][e.reverse].capacity += amount;
            return amount;
        }
        return 0;
    }
public:
    explicit Network(int n) : edges(n), level(n), next(n) {}
    void edge(int u, int v, int cap) {
        Arc forward{v, static_cast<int>(edges[v].size()), cap};
        Arc reverse{u, static_cast<int>(edges[u].size()), 0};
        edges[u].push_back(forward);
        edges[v].push_back(reverse);
    }
    int flow(int source, int sink) {
        int total = 0;
        while (layers(source,sink)) {
            std::fill(next.begin(), next.end(), 0);
            while (int f = push(source,sink,std::numeric_limits<int>::max())) total += f;
        }
        return total;
    }
};

int width(const std::vector<U>& product, U lower, U upper) {
    const int n = static_cast<int>(product.size()), source = 2*n, sink = 2*n+1;
    Network net(sink+1);
    int total = 0;
    for (int v = 0; v < n; ++v) {
        if (product[v] <= lower || product[v] > upper) continue;
        int w = 1;
        for (int bits = v; bits; bits &= bits-1) w *= 2;
        net.edge(source,v,w);
        net.edge(n+v,sink,w);
        total += w;
        for (int u = v; u; ) {
            u = (u-1) & v;
            if (product[u] > lower) net.edge(u,n+v,std::numeric_limits<int>::max());
        }
    }
    return total-net.flow(source,sink);
}

void replay(U q, const std::vector<U>& primes) {
    std::vector<U> product{1}, cutoffs;
    U density_denominator = q;
    for (U p : primes) {
        density_denominator *= p + 2;
        int old = static_cast<int>(product.size());
        for (int j = 0; j < old; ++j) product.push_back(product[j]*p);
    }
    for (U d : product) {
        cutoffs.push_back(d);
        cutoffs.push_back(q*d);
    }
    std::sort(cutoffs.begin(),cutoffs.end());
    cutoffs.erase(std::unique(cutoffs.begin(),cutoffs.end()),cutoffs.end());
    int unrestricted = 0;
    int prior_upper = 0, prior_lower = 0;
    std::int64_t upper_sum = 0, lower_sum = 0;
    const U common_denominator = q * product.back();
    for (U t : cutoffs) {
        if (std::find(product.begin(),product.end(),t) != product.end()) unrestricted = width(product,0,t);
        const int band = width(product,t/q,t);
        const auto factor = static_cast<std::int64_t>(common_denominator / t);
        upper_sum += (unrestricted - prior_upper) * factor;
        lower_sum += (band - prior_lower) * factor;
        prior_upper = unrestricted;
        prior_lower = band;
    }
    auto show = [density_denominator](std::int64_t n) {
        const auto g = std::gcd(static_cast<U>(n), density_denominator);
        std::cout << n / g << '/' << density_denominator / g;
    };
    std::cout << q << " cutoffs " << cutoffs.size() << " lower ";
    show(lower_sum);
    std::cout << " upper ";
    show(upper_sum);
    std::cout << '\n';
}

int main() {
    const std::vector<U> first_five{13,17,29,37,41};
    const std::vector<U> first_nine{13,17,29,37,41,53,61,73,89};
    replay(53,first_five);
    replay(90,first_nine);
    replay(97,first_nine);
}
