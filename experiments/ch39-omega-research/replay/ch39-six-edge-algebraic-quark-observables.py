"""六边球壳读数的整系数几何因子与全套夸克味可观测量。"""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
LOOP = (0, 7, 2, 9, 12, 13, 0)
EXPECTED_SCALE = Fraction(7080623907788318976, 7258667016988758007)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def exact_transport(vertices, graph, edges):
    """以 x+i√3 y 记未归一化的相位，返回互素整数对及两个钟的指数。"""
    sites = graph["sites"]
    north = (17, 17, 17)
    dot = graph["dot"]
    radius = graph["R"]
    x, y, a, b = 1, 0, 0, 0
    for i, j in zip(vertices, vertices[1:]):
        charge = edges[min(i, j), max(i, j)]
        direction = 1 if i < j else -1
        a += direction * (charge == 724)
        b += direction * (charge == 804)
        left, right = sites[i], sites[j]
        re = radius*(radius + dot(north, left) + dot(left, right) + dot(right, north))
        im = -17*graph["det"](north, left, right)
        if charge == 200:
            re, im = -re, -im
        x, y = x*re - 3*y*im, y*re + x*im
        common = gcd(x, y)
        x, y = x//common, y//common
    return x, y, a, b


def geometric_factor(graph):
    edges = {(i,j): q for i,j,q,_ in graph["edges"]}
    require(len(edges) == 135 and graph["R"] == 3*17**2, "球壳与极点规范")
    faces = []
    for i, j, k in combinations(range(19), 3):
        if sorted(edges.get(pair, 0) for pair in ((i,j), (i,k), (j,k))) == [32,724,804]:
            x, y, a, b = exact_transport((i,j,k,i), graph, edges)
            require(abs(a) == 1 and a == -b, "三角形钟方向")
            faces.append((x, y*a))
    require(sorted(faces) == [(816,-23)]*3 + [(816,23)]*3, "六面共轭相位")
    sites = graph["sites"]
    orbit = []
    for permutation in permutations(range(3)):
        word = tuple(sites.index(tuple(sites[i][j] for j in permutation)) for i in LOOP)
        x, y, a, b = exact_transport(word, graph, edges)
        require((a,b) == (1,-1), "六边双钟指数")
        orbit.append((x,y))
    require(sorted(orbit) == [(9782883,-851122)]*3 + [(9782883,851122)]*3,
            "六个闭路的整系数共轭相位")

    def squared_real(x,y):
        return Fraction(x*x, x*x+3*y*y)

    factor = squared_real(*faces[0]) * squared_real(*orbit[0])
    require(factor == EXPECTED_SCALE, "余弦前因子的平方")
    return (arb(factor.numerator)/factor.denominator).sqrt()


def main():
    for name, expected in (
        ("ch39-arc-relative-determinant.py", "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b"),
        ("ch39-cp-ensemble-test.py", "04f380027091e79ddef3c9f29520f7abbba7f16c28f41608d0555fe1e5027d22"),
    ):
        require(sha256((HERE/name).read_bytes()).hexdigest() == expected, name)
    model = run_path(str(HERE/"ch39-cp-ensemble-test.py"))
    ctx.prec, ctx.cap = 256, 3
    flavor = model["flavor"]
    factor = geometric_factor(flavor["geom"])
    matrix = flavor["reference_matrix"]()
    phase = model["two"]["invariant"]["phase"]
    readings = model["matrix_readings"]
    ref = flavor["singlet"](11661)[1]
    angle = 2*arb.pi()*arb("1e-7")
    coordinate = factor * angle.cos().union(arb(1))
    u0, masses0, j0 = readings(matrix, phase(ref))
    u, masses, j = readings(matrix, phase(coordinate))
    for levels in (masses0, masses):
        require(0 < levels[0] < levels[1] < levels[2], "下型谱的严格次序")
    require(min(u0) > 0 and j0 > 0, "相对偏差的分母")
    probs = [abs(v/r-1).upper() for v,r in zip(u,u0,strict=True)]
    mass_errors = [abs((v/r).sqrt()-1).upper() for v,r in zip(masses,masses0,strict=True)]
    j_error = abs(j/j0-1).upper()
    require(max(probs) < arb(".000885"), "九个 CKM 模方")
    require(max(mass_errors) < arb("1.57e-7"), "三个下型 Yukawa 奇异值")
    require(j_error < arb(".000541"), "有号 J")
    require(all(probs[6] > v for k,v in enumerate(probs) if k != 6), "投影上界的序号")
    print("squared amplitude", EXPECTED_SCALE)
    print("max |d| in turns 1/10000000")
    print("relative probability upper errors, ordered by column then row")
    for col in range(3):
        print(*(prob.str(12) for prob in probs[3*col:3*col+3]))
    print("down-type singular-value relative upper errors", *(v.str(12) for v in mass_errors))
    print("signed J relative upper error", j_error.str(12))


if __name__ == "__main__":
    main()

