"""认证 724 纯钟相的 121 步最短原闭路与 804 纯钟相的偶数选择定则。"""
from collections import Counter, defaultdict
from itertools import pairwise, permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat

shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))
FLOW = ((0,7,7), (0,10,7), (13,0,1), (14,0,13), (6,1,6), (1,14,6),
        (2,14,3), (16,2,3), (14,3,5), (3,17,5), (5,14,2), (15,5,2),
        (6,7,6), (8,6,13), (6,13,1), (7,8,13), (9,14,7), (18,9,7),
        (10,18,7), (11,15,2), (17,11,2), (17,16,3))
SHORT_DUALS = [
    [1,1,1,-1,1,-1,0,-1,1,3,1,-1,1,1,0,1,1,0,0,-3,0,-1,2,
     2,0,2,1,1,2,1,0,0,2,1,0,2,2,0,2,2,2,0],
    [-1,-1,-3,-1,-1,1,0,1,-1,-1,0,1,-1,-1,0,-1,-1,0,0,3,0,1,-2,
     -2,0,-2,-1,-1,-2,-1,0,0,-2,-1,0,-2,-2,0,0,0,0,0],
]


def closed_walk():
    neighbours = defaultdict(list)
    for i,j,count in FLOW:
        neighbours[i].extend([j]*count)
    stack, reversed_walk = [14], []
    while stack:
        if neighbours[stack[-1]]:
            stack.append(neighbours[stack[-1]].pop())
        else:
            reversed_walk.append(stack.pop())
    walk = reversed_walk[::-1]
    assert len(walk)-1 == sum(c for _,_,c in FLOW) == 121 and walk[0] == walk[-1] == 14
    assert Counter(pairwise(walk)) == {(i, j): n for i, j, n in FLOW}
    return walk


def signature(walk):
    real, imag, winding = shell["walk_product"](walk)
    return real, imag, winding[724], winding[804]


def length_bound():
    labels, valuations, phase, _ = shell["type_data"]()
    offset = [0]*23
    for i,v in ((5,1),(7,-1),(9,1),(11,1),(12,-1)):
        offset[i] = v
    target = [int(label == "724-clock") for label in labels]
    assert valuations*fmpz_mat([[v] for v in offset]) == fmpz_mat([[v] for v in target])
    dot, basis = shell["pairing"], shell["basis"]
    assert dot(phase, offset) % 12 == 6
    cols = shell["columns"]()
    coords = [basis(1,0,0), basis(0,1,0), basis(0,0,1), offset]
    for y, expected in zip(SHORT_DUALS, ([0,0,20,1], [0,0,-20,1])):
        assert max(dot(y, v) for v in cols) <= 1
        assert [dot(y[:23], v) for v in coords] == expected
    # 仅 804 类型的分裂素数 37 的有向估值差为奇数。
    for (i,j), d in shell["edges"].items():
        valuation, _ = shell["signature"](i,j)
        assert (valuation.get("37", 0) - int(d == 804)) % 2 == 0


def verify():
    ctx.prec = 256
    length_bound()
    path = closed_walk()
    double = [6,2,7,3,6]
    assert signature(path) == (1,0,1,0)
    assert signature(double) == (1,0,0,2)
    # 具有两次正 804 钟计数的三边闭路没有静态单位项。
    for i,j,k in permutations(range(19), 3):
        if all(tuple(sorted(edge)) in shell["edges"] for edge in ((i,j),(j,k),(k,i))):
            assert signature([i,j,k,i]) != (1,0,0,2)
    tri = run_path(str(Path(__file__).with_name("ch39-weyl-triangles-regge-clock.py")))
    ctx.prec = 256
    for n in (11366,11431,2346312,2346314):
        geo = shell["geo"]
        clocks = geo["phases"](acb.zeta_zero(n).imag)
        u = tri["transport"](path, clocks)
        assert u.overlaps(clocks[724]) and tri["transport"](double, clocks).overlaps(clocks[804]**2)
        # Q 是两块基本表示的张量积。中心元的两因子分别给 v³ 和 v⁻²。
        quark = u**3 * u.conjugate()**2
        p = abs((1+quark)/2)**2
        other = abs((1-quark)/2)**2
        assert (p+other).contains(1) and (p+other).rad() < arb("1e-40")
        assert p.overlaps((1+clocks[724].real)/2) and p.rad() < arb("1e-40")
        print("零点、121 步路径的相干伙伴概率", n, p.str(14))


if __name__ == "__main__":
    verify()
