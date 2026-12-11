#include <array>
#include <atomic>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using Integer = std::int64_t;
constexpr int max_blocks = 36;
constexpr int prefix_depth = 15;
constexpr int residue_modulus = 4096;

struct Matrix {
    Integer a, b, c, d;

    // Append a complete pair. Both determinants of the original steps are 2,
    // and the four pairs have even entries, so this incorporates division by 2.
    Matrix append_pair(int pair) const {
        switch (pair) {
            case 0: return {5*a+2*b, 2*a+b, 5*c+2*d, 2*c+d};
            case 1: return {2*a+b, 3*a+2*b, 2*c+d, 3*c+2*d};
            case 2: return {2*a+3*b, a+2*b, 2*c+3*d, c+2*d};
            case 3: return {a+2*b, 2*a+5*b, c+2*d, 2*c+5*d};
            default: std::terminate();
        }
    }
    Integer trace() const { return a+d; }

    // At an odd depth, one block is still unpaired.
    Integer trace_with_last_block(int last) const {
        return last == 0 ? 3*a+b+c+d : a+b+c+3*d;
    }
};

struct Targets {
    std::array<Integer, residue_modulus> by_residue{};

    void add(Integer value) {
        auto& candidate = by_residue[value % residue_modulus];
        if (candidate != 0) throw std::runtime_error("Choose a larger residue table or bucket collisions");
        candidate = value;
    }
};

using Word = std::array<unsigned char,max_blocks+1>;
struct Prefix {
    int size, period;
    Matrix paired;
    Word letters;
};
struct Result {
    std::uint64_t count = 0;
    std::vector<std::string> hits;
};

struct Search {
    int length;
    const Targets& targets;
    Word word;

    void run(int pos, int period, Matrix paired, Result& result) {
        if (pos > length) {
            if (period != length) return;
            ++result.count;
            if (length == 1) return; // The one-letter words are the two pure directions.
            const auto trace = length & 1 ? paired.trace_with_last_block(word[length]) : paired.trace();
            if (targets.by_residue[trace % residue_modulus] != trace) return;
            std::string hit;
            for (int i=1; i<=length; ++i) hit += "AB"[word[i]];
            result.hits.push_back(std::move(hit));
            return;
        }

        const int prior_bit = word[pos-period];
        word[pos] = prior_bit;
        const bool complete_pair = pos % 2 == 0;
        const auto same = complete_pair ? paired.append_pair(2*word[pos-1]+prior_bit) : paired;
        run(pos+1,period,same,result);
        if (prior_bit == 0) {
            word[pos] = 1;
            const auto changed = complete_pair ? paired.append_pair(2*word[pos-1]+1) : paired;
            run(pos+1,pos,changed,result);
        }
    }
};

void roots_for_prefixes(std::vector<Prefix>& prefixes, const Prefix& p) {
    if (p.size == prefix_depth) {
        prefixes.push_back(p);
        return;
    }
    const int pos = p.size+1;
    const int bit = p.letters[pos-p.period];
    for (int selected=bit; selected<=1; ++selected) {
        auto next=p;
        next.size=pos;
        next.letters[pos]=selected;
        if (selected != bit) next.period=pos;
        if (pos % 2 == 0) next.paired=p.paired.append_pair(2*next.letters[pos-1]+selected);
        roots_for_prefixes(prefixes,next);
    }
}

struct Job { int length, prefix; };
struct JobResult { int length = 0; Result result; };

int main() {
    // If theta^j = u_j + v_j sqrt(2), the candidate trace after division by
    // 2^floor(m/2) is 2u_j for even m, and 4v_j for odd m.
    // Parity j=m (mod 2) follows from the integrality of this trace.
    std::array<Targets,max_blocks+1> targets;
    for (int length=2; length<=max_blocks; ++length) {
        Integer u=1, v=0;
        for (int exponent=0; exponent<=length; ++exponent) {
            if ((length-exponent)%2 == 0)
                targets[length].add(length%2==0 ? 2*u : 4*v);
            const Integer next=u+2*v;
            v=u+v;
            u=next;
        }
    }
    // Every row sum of a pair is at most 7. There are at most 18 pairs,
    // and the final unpaired block has row sum at most 4.
    constexpr auto row_bound = [] {
        Integer bound = 4;
        for (int k = 0; k < max_blocks/2; ++k) bound *= 7;
        return bound;
    }();
    static_assert(row_bound < std::numeric_limits<Integer>::max()/2);

    const Prefix root{0,1,Matrix{1,0,0,1},{}};
    std::vector<Prefix> prefixes;
    roots_for_prefixes(prefixes,root);
    std::vector<Job> jobs;
    for(int length=max_blocks; length>prefix_depth; --length)
        for(int number=0; number<static_cast<int>(prefixes.size()); ++number)
            jobs.push_back(Job{length,number});
    for(int length=2; length<=prefix_depth; ++length) jobs.push_back(Job{length,-1});
    std::vector<JobResult> found(jobs.size());
    std::atomic<std::size_t> next_job=0;
    std::vector<std::thread> workers;
    for(int worker=0; worker<10; ++worker) workers.emplace_back([&] {
        for(;;) {
            const auto i=next_job.fetch_add(1,std::memory_order_relaxed);
            if(i>=jobs.size()) break;
            const Job job=jobs[i];
            const Prefix& p=job.prefix<0 ? root : prefixes[job.prefix];
            auto& out=found[i];
            out.length=job.length;
            Search search{job.length,targets[job.length],p.letters};
            search.run(p.size+1,p.period,p.paired,out.result);
        }
    });
    for(auto& worker:workers) worker.join();

    std::array<std::uint64_t,max_blocks+1> word_counts{}, hit_counts{};
    std::uint64_t count=0,hits=0;
    for(auto& out:found) {
        word_counts[out.length]+=out.result.count;
        hit_counts[out.length]+=out.result.hits.size();
        for(const auto& hit:out.result.hits) std::cout << "match " << out.length << ' ' << hit << '\n';
    }
    std::array<std::uint64_t,max_blocks+1> primitive_words{};
    primitive_words[1] = 2;
    for (int length = 2; length <= max_blocks; ++length) {
        auto primitive = std::uint64_t{1} << length;
        for (int period = 1; period < length; ++period)
            if (length % period == 0) primitive -= primitive_words[period];
        primitive_words[length] = primitive;
        if (word_counts[length]*length != primitive)
            throw std::runtime_error("Unexpected number of primitive rotation classes");
        std::cout << length << ' ' << word_counts[length] << ' ' << hit_counts[length] << '\n';
        count+=word_counts[length];
        hits+=hit_counts[length];
    }
    std::cout << count << " primitive mixed block words, " << hits << " matches\n";
    if(count!=3933898962ULL || hits!=0) return 1;
}
