"""用十五个站对轨道与有理原始、对偶证书复算十一处的共同源误差。"""
from itertools import combinations_with_replacement, permutations
from pathlib import Path
from runpy import run_path
import json

from flint import acb, acb_mat, arb, fmpq

HERE = Path(__file__).resolve().parent
src = run_path(str(HERE / "ch39-prime-local-quartic-source.py"))
waves, inv, joint = (src[key] for key in ("waves", "inv", "joint"))
heights = joint["heights"]
ratios = joint["gw"]["returns"]["expected_ratios"]
rates = [arb(ratios[h][1], arb("0.000001"))**2 if h in ratios else arb(1) for h in heights]


def orbit_rows():
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    sites = model["sites"][:9]
    pairs = list(combinations_with_replacement(range(9), 2))
    rotate = [sites.index((y,z,x)) for x,y,z in sites]
    orbits = set()
    for i,j in pairs:
        group = []
        for _ in range(3):
            group.append(tuple(sorted((i,j))))
            i,j = rotate[i],rotate[j]
        orbits.add(tuple(sorted(group)))
    orbits = sorted(orbits)
    assert len(orbits) == 15 and sum(map(len,orbits)) == 45
    assert set(pair for orbit in orbits for pair in orbit) == set(pairs)
    distances = [sum((a-b)**2 for a,b in zip(sites[i],sites[j])) for (i,j),*_ in orbits]
    tags = {pow(2,k,13):k%3 for k in range(12)}
    groups = [[] for _ in range(3)]
    for axis,row in enumerate(inv["band_table"](model)):
        for band_index,band in enumerate(row,1):
            for n,(g,b) in band.items():
                groups[tags[n%13]].append(((724 if axis==0 else 804,band_index,n),g,b))
    bases = [acb_mat([[v[i,j] for j in range(3)] for i in range(9)])
             for v in waves["ports"]["rot"]["sectors"](model["sites"])]
    terms = [term for group in groups for term in group]
    gaps = [terms[a][1]+terms[b][1] for a,b in pairs]
    kernel = acb_mat([[waves["window_overlap"](g-f) for f in gaps] for g in gaps])
    roots = [acb(0,2*arb.pi()*k/13).exp() for k in range(13)]
    clocks = {h:[acb(0,acb.zeta_zero(h).imag*g).exp() for g in gaps] for h in heights}
    for perm in permutations(range(3)):
        cols = []
        for v,group in zip(bases,groups):
            grid = acb_mat([[roots[sum(x[i]*label[perm[i]] for i in range(3))%13]
                             for label,_,_ in group] for x in sites])
            frame = v*waves["polar"](waves["dag"](v)*grid)
            cols.extend([[frame[i,j]*b for i in range(9)] for j,(_,_,b) in enumerate(group)])
        # 展开两个站点波幅的乘积，其模方就是两站密度的乘积。
        lifted = [[cols[a][x]*cols[b][y] + (cols[b][x]*cols[a][y] if a!=b else 0)
                   for a,b in pairs] for x,y in pairs]
        raw = {}
        for h in heights:
            rays = acb_mat([[z*p for z,p in zip(row,clocks[h])] for row in lifted])
            gram = rays*kernel
            moments_xy = {pair:sum(gram[k,a]*rays[k,a].conjugate() for a in range(45)).real
                          for k,pair in enumerate(pairs)}
            raw[h] = [sum(moments_xy[pair] for pair in group) for group in orbits]
            assert all(x>0 for x in raw[h])
        rows = [[r*v/b for v,b in zip(raw[h],raw[36])] for h,r in zip(heights,rates)]
        yield perm, rows, distances


def verify():
    records = json.loads(Path(__file__).with_suffix(".json").read_text())
    denominator = records["denominator"]
    assert denominator > 0
    for perm, rows, distances in orbit_rows():
        parity = sum(a>b for index,a in enumerate(perm) for b in perm[index+1:]) % 2
        cases = records["odd" if parity else "even"]
        cuts = [cut for case in cases for cut in case["cuts"]]
        assert sorted(cuts) == sorted(set(distances))
        for case in cases:
            weights = {int(j): fmpq(v, denominator) for j,v in case["weights"].items()}
            dual = {heights.index(int(h)): v for h,v in case["dual"].items()}
            assert all(v>0 and distances[j]<=min(case["cuts"]) for j,v in weights.items())
            upper = arb(case["upper"])
            for row in rows:
                residual = sum(row[j]*w for j,w in weights.items()) - 1
                assert abs(residual)<upper
            # 在该组最大截断检验全部允许的列，较小截断共用同一证书。
            for j,distance in enumerate(distances):
                if distance<=max(case["cuts"]):
                    assert sum(y*rows[i][j] for i,y in dual.items())<0
            lower = fmpq(sum(dual.values()),sum(abs(y) for y in dual.values()))
            assert arb(lower)>arb(case["lower"])
            print(perm, case["cuts"], "共同最坏误差严格位于", case["lower"], case["upper"])


if __name__ == "__main__":
    verify()
