"""从十九站的真实边相位，核对全高度闭路的长度下界与达到路径。"""
from collections import Counter
from functools import cache
from itertools import pairwise, combinations_with_replacement
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, fmpz, fmpz_mat, nmod_mat

HERE = Path(__file__).resolve().parent
geo = run_path(str(HERE / "ch39-arc-relative-determinant.py"))
sites, dot, det = (geo[key] for key in ("sites", "dot", "det"))
R = geo["R"]
POLE = 14
edges = {(i, j): d for i, j, d, _ in geo["edges"]}
assert sites[POLE] == (17, 17, 17) and R == 867


def numerator(i, j):
    """返回 a+b√−3。正实倍数不影响有向边的相位。"""
    d = edges[tuple(sorted((i, j)))]
    p, u, v = sites[POLE], sites[i], sites[j]
    a = 51 * (R + dot(p, u) + dot(u, v) + dot(v, p))
    b = -det(p, u, v)
    g = gcd(a, b) * (-1 if d == 200 else 1)
    return a // g, b // g


def walk_product(path):
    r, s = 1, 0
    clock = Counter()
    for i, j in pairwise(path):
        a, b = numerator(i, j)
        r, s = r*a - 3*s*b, r*b + s*a
        g = gcd(r, s)
        r, s = r//g, s//g
        d = edges[tuple(sorted((i, j)))]
        if d in (724, 804):
            clock[d] += 1 if i < j else -1
    return r, s, clock


def path_phase(path):
    r, s, clock = walk_product(path)
    assert not any(clock.values())
    return r, s


def multiply(z, w):
    # 基 (1, ω)，其中 ω²+ω+1=0。
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c-b*d


def conjugate(z):
    a, b = z
    return a-b, -b


def norm(z):
    a, b = z
    return a*a-a*b+b*b


@cache
def split_prime(p):
    for x in range(1, isqrt(2*p)+2):
        for y in range(1, x):
            if norm((x, y)) == p:
                return x, y
    raise ValueError(p)


def signature(i, j):
    a, b = numerator(i, j)
    z = (a+b, 2*b)  # √−3=1+2ω
    values = Counter()
    power = 0
    for prime, _ in fmpz(norm(z)).factor():
        p = int(prime)
        if p == 3:
            factors = [((1, -1), 0, -1)]  # arg(1−ω)=−π/6
        elif p % 3 == 1:
            pi = split_prime(p)
            factors = [(pi, 1, 0), (conjugate(pi), -1, 0)]
        else:
            factors = [((p, 0), 0, 0)]
        for factor, valuation, exponent in factors:
            n = norm(factor)
            while True:
                x, y = multiply(z, conjugate(factor))
                if x % n or y % n:
                    break
                z = x//n, y//n
                if valuation:
                    values[str(p)] += valuation
                power += exponent
    unit = (1, 0)
    for k in range(6):
        if z == unit:
            break
        unit = multiply(unit, (1, 1))
    else:
        raise ValueError(z)
    d = edges[i, j]
    if d in (724, 804):
        values[str(d) + "-clock"] = 1
    return values, (power+2*k) % 12


def basis(a, b, c):
    v = [0]*23
    for index, value in zip((2, 5, 7, 9, 11, 12, 15, 19, 22),
                            (c-a, -2*a-3*c, 2*a, c-a, -2*a-b-6*c, 2*a, 2*b+c, b, 3*c)):
        v[index] = value
    return v


def pairing(left, right):
    assert len(left) == len(right)
    return sum(x*y for x, y in zip(left, right))


def type_data():
    sigs = {edge: signature(*edge) for edge in edges}
    labels = sorted({key for values, _ in sigs.values() for key in values},
                    key=lambda key: (key.endswith("-clock"), key))
    types = {}
    tagged = []
    for (i, j), (values, phase) in sigs.items():
        v = tuple(values[label] for label in labels)
        first = next((x for x in v if x), 0)
        sign = (first > 0) - (first < 0)
        if sign:
            key = (tuple(sign*x for x in v), sign*phase % 12)
            tag = types.setdefault(key, len(types))
        else:
            assert phase == 0
            tag = None
        tagged.append((i, j, tag, sign))
    assert len(types) == 23
    valuation = fmpz_mat([list(v) for v, _ in types]).transpose()
    phase = [t for _, t in types]
    return labels, valuation, phase, tagged


def columns():
    _, valuation, phase, tagged = type_data()
    unit_vectors = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    kernel = [basis(*v) for v in unit_vectors]
    assert valuation.rank() == 20 and fmpz_mat(kernel).rank() == 3
    assert (valuation * fmpz_mat(kernel).transpose()).is_zero()
    assert [pairing(phase, v) % 12 for v in kernel] == [0, 0, 11]
    # x_19=b, x_15−2x_19=c, c−x_2=a 给出整数左逆。
    for v, abc in zip(kernel, unit_vectors):
        b = v[19]
        c = v[15]-2*b
        assert (c-v[2], b, c) == abc
    stations = sorted(range(len(sites)), key=str)
    result = []
    for i, j, tag, sign in tagged:
        v = [0]*len(phase)
        if tag is not None:
            v[tag] = sign
        v += [int(i == k)-int(j == k) for k in stations]
        result.extend((v, [-x for x in v]))
    return result


# 23 个有向相位类型上的系数，后接 19 个站点的势。每条有向边总得分至多一。
GLOBAL = [1,0,2,0,1,-1,0,0,1,2,0,-1,0,0,0,1,1,0,0,-3,0,-1,2,
          2,0,2,1,1,2,1,0,0,2,1,0,2,2,0,1,1,1,0]
FACE_ZERO = [-2,-1,-2,-1,-2,1,-1,0,-2,-2,-1,1,-1,-1,0,-2,-2,1,1,2,0,2,-2,
             0,2,0,1,1,0,1,2,2,0,1,2,0,0,2,1,1,1,2]
FACE_ONE = [-2,-1,-2,-1,-2,1,-1,0,-2,-2,-1,1,-1,-1,0,0,-2,1,1,3,0,2,-2,
            -2,0,-2,-1,-1,-2,-1,0,0,-2,-1,0,-2,-2,0,-1,-1,-1,0]
OTHER = [-1,0,-2,0,-1,1,0,1,-1,-2,0,1,0,0,0,0,-1,0,0,3,0,1,-2] + FACE_ONE[23:]
OTHER_TWO = OTHER.copy()
OTHER_TWO[15], OTHER_TWO[19] = -2, 1


def certify_lengths():
    cols = columns()
    scores = (GLOBAL, FACE_ZERO, FACE_ONE, OTHER, OTHER_TWO)
    for y in scores:
        assert max(pairing(y, col) for col in cols) <= 1
    unit_vectors = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    assert [pairing(GLOBAL[:23], basis(*v)) for v in unit_vectors] == [0, 0, 20]
    # 对相反方向亦成立，故 L≥20|c|。目标指数 4 要求 c≡−4 (mod 12)。
    # 目标指数 1 若 L≤21，则 c=−1，且 4|a|≤L、|b|≤L。
    survivors = []
    for a in range(-5, 6):
        for b in range(-21, 22):
            x = basis(a, b, -1)
            if sum(map(abs, x)) <= 21 and max(pairing(y[:23], x) for y in scores) <= 21:
                survivors.append((a, b))
    assert survivors == [(0, 0), (0, 1)]
    for (a, b), y in zip(survivors, (FACE_ZERO, FACE_ONE)):
        rhs = basis(a, b, -1) + [0]*19
        assert pairing(y, rhs) == 21
        tight = [col for col in cols if pairing(y, col) == 1]
        rank = nmod_mat(tight, 2).rank()
        assert nmod_mat(tight+[rhs], 2).rank() == rank+1
        print("长度 21 的候选、取等边数、模二秩与增广秩", (a, b), len(tight), rank, rank+1)


SHORT = [14,10,18,9,1,14,4,13,7,8,18,9,1,14,3,8,6,7,8,6,7,5,14]
THIRD = ([14] + [4,13,12,16,14]*3 + [4,13,12,16,2,14]*3
         + [4] + [6,7,8]*7 + [2,14,4,6,7,8,2,14,3,17,16,2,14]
         + [3,8,2,14]*2 + [0,10,15,14])


def certify_grid():
    assert len(SHORT)-1 == 22 and path_phase(SHORT) == (3, 1)
    assert len(THIRD)-1 == 80 and path_phase(THIRD) == (-1, 1)
    assert all(path_phase([i, POLE]) == (1, 0) for i in range(19) if i != POLE)
    # 选 0…8 作九站，横向不绕行，纵向在第 1、2 列分别插入闭路和逆闭路。
    links = {}
    for y in range(3):
        for x in range(3):
            i = 3*y+x
            for j, word in ((3*y+(x+1)%3, [POLE]),
                            (3*((y+1)%3)+x, ([POLE], THIRD, THIRD[::-1])[x])):
                links[i,j] = [i, *word, j]
                links[j,i] = links[i,j][::-1]
    assert max(map(len, links.values()))-1 == 82
    for y in range(3):
        for x in range(3):
            face = [3*y+x, 3*y+(x+1)%3, 3*((y+1)%3)+(x+1)%3, 3*((y+1)%3)+x, 3*y+x]
            walk = [face[0]]
            for i, j in pairwise(face):
                walk.extend(links[i,j][1:])
            assert path_phase(walk) == (-1, 1)
    print("十二分之一圈、三分之一圈的最短原边数", len(SHORT)-1, len(THIRD)-1)
    print("经极点插入完整闭路的构造，方胞数与最长有效边", 9, 82)


def split_sixty_degree_loops():
    # 每个片段略去共同的出发点 14，末尾仍回到 14。
    short = (4, 13, 12, 16, 14)
    repeated = (4,) + (6, 7, 8) * 4 + (2, 14)
    triangle = (3, 8, 2, 14)
    segments = (short, short, (4, 13, 12, 16, 2, 14), repeated, triangle, (3, 17, 16, 2, 14))
    prefix, suffix = {}, {}
    for first in (short, repeated, triangle):
        rest = list(segments)
        rest.remove(first)
        loop = (POLE,) + first + sum(rest, ())
        for rotation in range(3):
            path = tuple(sites.index(sites[i][rotation:] + sites[i][:rotation]) for i in loop)
            assert len(path) == 41 and path_phase(path) == (1, 1)
            i = path[3]
            assert i not in prefix
            prefix[i], suffix[i] = path[:4], path[3:]
    return prefix, suffix


def certify_optimal_grid():
    prefix, suffix = split_sixty_degree_loops()
    grid = ((1, 2, 5), (6, 7, 8), (11, 12, 18))
    assert set(prefix) == {i for row in grid for i in row}

    def site(x, y):
        return grid[y % 3][x % 3]

    def marked(x, y):
        return int((x-y) % 3 == 0)

    links = {}
    edge_lengths = Counter()
    for y in range(3):
        for x in range(3):
            i = site(x, y)
            right = (site(x+1, y), marked(x, y-1) - marked(x, y))
            up = (site(x, y+1), marked(x, y) - marked(x-1, y))
            for j, exponent in (right, up):
                if exponent == 1:
                    path = suffix[i] + prefix[j][1:]
                elif exponent == -1:
                    path = (suffix[j] + prefix[i][1:])[::-1]
                else:
                    path = prefix[i][::-1] + prefix[j][1:]
                assert (path[0], path[-1]) == (i, j)
                links[i, j], links[j, i] = path, path[::-1]
                edge_lengths[len(path)-1] += 1
    assert len(links) == 36 and edge_lengths == {40: 12, 6: 6}

    # 从原边型重算每个方胞的整数 c=x[15]−2*x[19]，取反向时变号。
    _, _, _, tagged = type_data()
    c_step = {}
    c_weights = {15: 1, 19: -2}
    for i, j, tag, sign in tagged:
        value = sign * c_weights.get(tag, 0)
        c_step[i, j], c_step[j, i] = value, -value

    walks = []
    face_data = Counter()
    boundary_use = Counter()
    for y in range(3):
        for x in range(3):
            i = site(x, y)
            boundary = (i, site(x+1, y), site(x+1, y+1), site(x, y+1), i)
            walk = [i]
            for edge in pairwise(boundary):
                walk.extend(links[edge][1:])
                boundary_use[edge] += 1
            assert path_phase(walk) == (-1, 1)
            c = sum(c_step[edge] for edge in pairwise(walk))
            assert c == (8 if marked(x, y) else -4)
            face_data[len(walk)-1, c] += 1
            walks.append(walk)
    assert set(boundary_use) == set(links) and all(count == 1 for count in boundary_use.values())
    assert face_data == {(160, 8): 3, (92, -4): 6}
    print("最优九站格，有效边长度与条数", dict(edge_lengths))
    print("方胞的（长度，c）与个数", dict(face_data))
    return walks


def check_original_transport(grid_walks=()):
    edge_phases = {(i, j): z for i, j, _, z in geo["edges"]}
    third_turn = acb(-arb(1)/2, arb(3).sqrt()/2)
    for index in (2345698, 2346228):
        clocks = geo["phases"](acb.zeta_zero(index).imag)
        def transport(path):
            u = acb(1)
            for i, j in pairwise(path):
                edge = tuple(sorted((i, j)))
                z = edge_phases[edge] * clocks.get(edges[edge], 1)
                u *= z if i < j else z.conjugate()
            return u

        for path, target in ((SHORT, acb(arb(3).sqrt()/2, arb(1)/2)), (THIRD, third_turn)):
            u = transport(path)
            assert u.overlaps(target) and u.rad() < arb("1e-40")
        print("原边区间算术核对实际零点", index)
        if grid_walks:
            balls = [transport(path) for path in grid_walks]
            assert all(u.contains(third_turn) and u.rad() < arb("4e-47") for u in balls)
            print("九个方胞相位的最大球半径上界", max(u.rad().upper() for u in balls))


def certify_characters():
    matrix = run_path(str(HERE / "ch39-weyl-higgs-cyclic-readout.py"))["matrix"]
    full = {}
    for a in combinations_with_replacement(range(6), 2):
        for b in combinations_with_replacement(range(6), 3):
            if sum(a) % 6 in (0, 3) and (sum(a)+sum(b)) % 6 == 0:
                d = int(matrix(6, a, b).det())
                if d:
                    full[a, b] = d
    assert full == {((1,2),(1,4,4)):6, ((1,2),(2,2,5)):-3, ((1,2),(5,5,5)):27,
                    ((4,5),(2,2,5)):6, ((4,5),(1,4,4)):-3, ((4,5),(1,1,1)):27}
    for color in ((2,-4,-4), (4,-8,-2), (-2,-2,-2)):
        assert sum(color) == -6
        key = ((1,2), tuple(sorted((k//2) % 6 for k in color)))
        assert key in full
    print("六阶满秩共轭类数", len(full))


if __name__ == "__main__":
    certify_grid()
    certify_lengths()
    check_original_transport(certify_optimal_grid())
    certify_characters()
