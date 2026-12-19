from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
import subprocess

G = 2**48
r = Q(5278870000,10**14)
physical = run_path("flat-product-phase-product-converse.py")
registry = physical["EDGE_SETTINGS"]
settings = [(4,0),(2,3),(1,2),(0,1),(3,4)]
fixtures = [tuple(-1 if (f>>e)&1 else 1 for e in range(4)) for f in range(16)]
classes = [x*y*c*z for x,y,c,z in fixtures]
bases = [physical["basis"](j) for j in range(5)]
fine, locations, grouped = {}, {}, {}
for a,(i,j) in enumerate(settings):
    edges = [edge for edge in registry if registry[edge]==(i,j)]
    locations[a] = []
    for (_,lh,ls),(_,rh,rs) in product(bases[i],bases[j]):
        edge = (lh,rh)
        locations[a].append(1+2*edges.index(edge)+int(-ls*rs==-1) if edge in edges else 0)
    for f,fixture in enumerate(fixtures):
        density = physical["density"](fixture)
        fine[a,f] = [physical["born"](density,left,right) for (left,_,_),(right,_,_) in product(bases[i],bases[j])]
        grouped[a,f] = [sum(p for i,p in zip(locations[a],fine[a,f]) if i==g) for g in range(1+2*len(edges))]

def exact_terminal(w):
    mass = sum(w)
    previous = abs(sum(c*p for c,p in zip(classes,w)))
    scores = [previous]
    for a in range(5):
        # Construct the shifted 25-label row explicitly.
        gap = [sum(classes[f]*w[f]*grouped[a,f][j] for f in range(16)) for j in range(len(grouped[a,0]))]
        budget = min(r*mass, sum(max(g,0) for g in gap), sum(max(-g,0) for g in gap))
        left = {-1:budget,1:budget}
        d = []
        for g in gap:
            s = 1 if g >= 0 else -1
            moved = min(abs(g),left[s])
            d.append(s*moved/mass if mass else Q(0))
            left[s] -= moved
        assert all(t==0 for t in left.values())
        counts = [locations[a].count(j) for j in range(len(grouped[a,0]))]
        shifted = [[p-classes[f]*d[j]/counts[j] for p,j in zip(fine[a,f],locations[a])] for f in range(16)]
        assert all(sum(row)==1 and min(row)>0 for row in shifted)
        assert all(sum(abs(p-q) for p,q in zip(fine[a,f],row))/2<=r for f,row in enumerate(shifted))
        scores.append(sum(abs(sum(classes[f]*w[f]*row[i] for f,row in enumerate(shifted))) for i in range(25)))
    return max(scores)

def exact_score(a, w, moves):
    size = len(grouped[a,0])
    q = []
    for f in range(16):
        nominal = grouped[a,f]
        row = [p if j==0 else p+(1 if p==Q(6,125) else -1)*r/((size-1)//2)
               for j,p in enumerate(nominal)]
        for fraction,indices in moves:
            lo,hi = indices[2*f:2*f+2]
            assert 0 <= lo < size and 0 <= hi < size
            extreme = [p+(int(j==lo)-int(j==hi))*r for j,p in enumerate(nominal)]
            row = [(1-fraction)*p + fraction*q for p,q in zip(row,extreme)]
        assert sum(row)==1 and min(row)>0
        assert sum(abs(p-q) for p,q in zip(row,nominal))/2<=r
        q.append(row)
    return sum(exact_terminal([w[f]*row[j] for f,row in enumerate(q)]) for j in range(size))

header = Path("two-shot.hpp").read_text()
s1 = "        std::array<Weights,5> extreme{};"
s2 = "            for (int j=0;j<groups;++j)\n                extreme[j][f]="
s3 = "        if (picked_fraction==0) break;"
for s in (s1,s2,s3):
    assert header.count(s)==1
header = header.replace(s1,s1+"\n        std::array<int,32> indices{};")
header = header.replace(s2,"            indices[2*f]=lo; indices[2*f+1]=hi;\n"+s2)
header = header.replace(s3,s3+"""
        std::cout << "move " << picked_fraction;
        for (int index:indices) std::cout << ' ' << index;
        std::cout << '\\n';""")
Path("audit.hpp").write_text(header)
src = Path("two-shot.cpp").read_text().split('#include "two-shot.hpp"')[0].replace('#ifdef NDEBUG','''#ifdef NDEBUG''')
Path("audit.cpp").write_text(src+'''#include "audit.hpp"
int main() {
    constexpr auto G = u64{1}<<48;
    const double r = double(5278870000ULL*G/radius_denominator)/G;
    // The multiply above needs more than 64 bits. Use the common exact routine.
    (void)r;
    const double t = rounded(5278870000ULL,radius_denominator);
    std::array<int,8> gi{};
    std::array<int,2> zi{};
    while (std::cin >> gi[0]) {
        for (int i=1;i<8;++i) std::cin >> gi[i];
        for (int& w:zi) std::cin >> w;
        int gs=0, zs=zi[0]+zi[1];
        for (int w:gi) gs+=w;
        final_two::Weights w{};
        for (int f=0;f<16;++f) w[f]=rounded(gi[f&7],gs)*rounded(zi[f>>3],zs);
        for (int a=0;a<5;++a) {
            std::cout << "action " << a << '\\n';
            const double value = final_two::alternative(w,a,t);
            std::cout << "value " << std::hexfloat << value << std::defaultfloat << '\\n';
        }
    }
}
''')
subprocess.run(["c++","-std=c++17","-O3","-fopenmp","-march=x86-64-v3","-ffp-contract=off",
                "-Wall","-Wextra","-Werror","audit.cpp","-lcrypto","-o","audit"],check=True)
samples = [
    ([1]*8,[1,1]),
    ([81,21,7,1,1,2,9,3],[1,1]),
    ([3,7,4,0,0,123,6,2],[2301,985]),
    ([0,0,0,0,0,0,0,1],[1,1]),
    ([0,100000,0,100000,0,100000,0,100001],[7,3]),
    ([924,453,3191,1,10000,2,7,1324],[7,3]),
    ([1,71,19,29,0,0,31,176],[1,1]),
]
sample_text = "".join(" ".join(map(str,g+z))+"\n" for g,z in samples)
lines = iter(subprocess.check_output(["./audit"],input=sample_text,text=True).splitlines())
count = count_moves = 0
max_error = Q(0)
for g,z in samples:
    w = [Q(g[f&7],sum(g))*Q(z[f>>3],sum(z)) for f in range(16)]
    for a in range(5):
        assert next(lines) == f"action {a}"
        moves = []
        while (parts := next(lines).split())[0]=="move":
            assert Q(parts[1]) in (Q(1),Q(1,2),Q(1,4))
            moves.append((Q(parts[1]),list(map(int,parts[2:]))))
        assert parts[0]=="value" and len(moves)<=2
        count_moves += len(moves)
        error = abs(Q(float.fromhex(parts[1]))-exact_score(a,w,moves))
        assert error < Q(128,G)
        max_error=max(max_error,error)
        count += 1
assert next(lines,None) is None and count_moves>0
print(f"exact_fine_label_candidate_checks={count} accepted_moves={count_moves} max_error={max_error}")
