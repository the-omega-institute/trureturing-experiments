"""Accelerate the exact 144-action margin search using a temporary compiler output."""

import argparse
from itertools import combinations
from pathlib import Path
from runpy import run_path
import subprocess
import tempfile

CPP = r'''
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using Row = std::array<int,4>;
using Margins = std::array<int,12>;
using Table = std::array<int,16>;
using Point = std::array<int,3>;
std::array<std::array<Point,16>,3> labels;
std::array<Table,3> latin;
std::array<std::vector<Margins>,3> profiles;
std::unordered_map<uint32_t,std::vector<Table>> cache;

template<std::size_t N>
uint64_t pack(const std::array<int,N>& values) {
    uint64_t key = 0;
    for (int n : values) key = (key << 4) | n;
    return key;
}

int totals(const Margins& weights) {
    int key = 0;
    for (int k=0;k<3;++k) {
        int total=0;
        for (int j=0;j<4;++j) total += weights[4*k+j];
        key = (key << 4) | total;
    }
    return key;
}

void fill_tables(std::vector<Table>& result, Table& cells,
                 const Row& rows, Row columns, int row) {
    if (row == 4) {
        if (columns == Row{}) result.push_back(cells);
        return;
    }
    int total=rows[row];
    for (int a=0; a<=std::min({2,total,columns[0]}); ++a) {
        for (int b=0; b<=std::min({2,total-a,columns[1]}); ++b) {
            for (int c=0; c<=std::min({2,total-a-b,columns[2]}); ++c) {
                int d=total-a-b-c;
                if (d>2 || d>columns[3]) continue;
                cells[4*row]=a;
                cells[4*row+1]=b;
                cells[4*row+2]=c;
                cells[4*row+3]=d;
                fill_tables(result,cells,rows,
                            {columns[0]-a,columns[1]-b,columns[2]-c,columns[3]-d},row+1);
            }
        }
    }
}

const std::vector<Table>& tables(const Margins& left, const Margins& right, int group) {
    std::array<int,8> key_data{};
    for (int j=0;j<4;++j) {
        key_data[j]=left[4*group+j];
        key_data[4+j]=right[4*group+j];
    }
    auto [item,created]=cache.try_emplace(pack(key_data));
    if (created) {
        Table cells{};
        fill_tables(item->second,cells,
                    {key_data[0],key_data[1],key_data[2],key_data[3]},
                    {key_data[4],key_data[5],key_data[6],key_data[7]},0);
    }
    return item->second;
}

int main() {
    for (auto& family : labels) for (auto& point : family)
        for (int& coordinate : point) if (!(std::cin >> coordinate)) return 2;
    for (auto& assignment : latin) for (int& value : assignment)
        if (!(std::cin >> value)) return 2;
    for (auto& family : profiles) {
        int count;
        if (!(std::cin >> count)) return 2;
        family.resize(count);
        for (auto& profile : family) for (int& value : profile)
            if (!(std::cin >> value)) return 2;
    }
    std::unordered_map<int,std::vector<Margins>> second;
    for (const auto& m:profiles[1]) second[totals(m)].push_back(m);
    std::unordered_set<uint64_t> third;
    for (const auto& m:profiles[2]) third.insert(pack(m));

    uint64_t checked=0, cross=0, third_ok=0;
    for (const auto& left:profiles[0]) for (const auto& right:second[totals(left)]) {
        std::vector<std::array<int,4>> bounds;
        for (const auto& a:labels[0]) for (const auto& b:labels[1]) {
            std::array<int,4> bound{};
            for (int k=0;k<3;++k) {
                bound[0]+=left[4*k+a[k]]+right[4*k+b[k]];
                bound[k+1]=4*a[k]+b[k];
            }
            bounds.push_back(bound);
        }
        std::sort(bounds.begin(),bounds.end());
        const auto& t0=tables(left,right,0);
        const auto& t1=tables(left,right,1);
        const auto& t2=tables(left,right,2);
        for (const auto& a:t0) for (const auto& b:t1) for (const auto& c:t2) {
            ++checked;
            if (std::any_of(bounds.begin(),bounds.end(),[&](const auto& t){
                return t[0]-2*(a[t[1]]+b[t[2]]+c[t[3]])<2;
            })) continue;
            ++cross;
            const std::array<const Table*,3> all{&a,&b,&c};
            Margins diagonal{};
            for (int k=0;k<3;++k) for (int j=0;j<16;++j)
                diagonal[4*k+latin[k][j]]+=(*all[k])[j];
            if (!third.count(pack(diagonal))) continue;
            ++third_ok;
            bool feasible=true;
            for (int side=0;side<2 && feasible;++side)
                for (const auto& u:labels[side]) for (const auto& v:labels[2]) {
                    int distance=0;
                    for (int k=0;k<3;++k) for (int j=0;j<16;++j) {
                        bool yes=side==0 ? j/4==u[k] : j%4==u[k];
                        if (yes!=(latin[k][j]==v[k])) distance+=(*all[k])[j];
                    }
                    if (distance<2) feasible=false;
                }
            if (feasible) {
                std::cout << "FOUND " << checked << ' ' << cross << ' ' << third_ok << '\n';
                for (const Table* table:all) {
                    for (int value:*table) std::cout<<value<<' ';
                    std::cout<<'\n';
                }
                return 0;
            }
        }
    }
    std::cout << "EXCLUDED " << checked << ' ' << cross << ' ' << third_ok << '\n';
}
'''


def verify_upper(gates, readings):
    core = gates['native_core']()
    block = [(0,r) for r in range(4)] + [(1,r) for r in range(4)]
    block += [(4,4),(4,7),(4,9),(4,10)]
    settings = []
    for _ in range(3):
        settings.extend(block)
        next_block = []
        for p,r in block:
            line = gates['multiply'](core[4],core[r])
            r_new = next(i for i,q in enumerate(core)
                         if line in (tuple(2*x for x in q),tuple(-2*x for x in q)))
            next_block.append((p,r_new))
        block = next_block
    assert len(settings) == len(set(settings)) == 36
    distance = min(sum((readings[q][a]==4)!=(readings[q][b]==4) for q in settings)
                   for a,b in combinations(range(144),2))
    assert distance == 2
    print('PASS 144 projective actions: 36 fixed settings with one known erasure')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('budget', type=int, choices=(10, 11))
    parser.add_argument('--sdk', type=Path)
    args = parser.parse_args()
    budget = args.budget
    root = Path(__file__).resolve().parent
    gates = run_path(str(root/'native-hurwitz-scalar-gate-budget.py'))
    erasure = run_path(str(root/'native-hurwitz-scalar-gate-erasure.py'))
    exact = run_path(str(root/'native-hurwitz-scalar-gate-erasure-144.py'))
    labels, latin, queries, permutations, readings = exact['geometry'](gates, erasure)
    marginal = erasure['feasible_marginals']
    marginal.__globals__['BUDGET'] = budget
    profiles = [[m for p in marginal(group).values() for m in p] for group in labels]
    profiles[0] = [m for m in profiles[0] if exact['canonical'](m, permutations)]
    print('Marginals',list(map(len,profiles)),flush=True)
    inputs = [value for family in labels for point in family for value in point]
    inputs.extend(value for table in latin for row in table for value in row)
    for family in profiles:
        inputs.append(len(family))
        inputs.extend(value for profile in family for pencil in profile for value in pencil)
    with tempfile.TemporaryDirectory(prefix='omega-scalar-erasure-') as name:
        folder = Path(name)
        source = folder/'enumerate.cpp'
        binary = folder/'enumerate'
        source.write_text(CPP)
        command=['c++','-std=c++17','-O3',str(source),'-o',str(binary)]
        if args.sdk:
            command.extend(('-isysroot',str(args.sdk)))
        subprocess.run(command,check=True)
        result = subprocess.check_output([str(binary)],input=' '.join(map(str,inputs)),text=True)
    assert not folder.exists()
    print(result.rstrip())
    expected={
        10:'EXCLUDED 4476000 768 448',
        11:'EXCLUDED 122310720 81792 31488',
    }
    assert result.strip() == expected[budget]
    if budget == 11:
        verify_upper(gates,readings)



if __name__ == '__main__':
    main()
