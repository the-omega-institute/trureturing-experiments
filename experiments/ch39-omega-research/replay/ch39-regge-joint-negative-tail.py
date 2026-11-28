"""Certify a joint curvature and volume event under the squared-edge product law."""

from collections import defaultdict
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq as Q, fmpq_mat

prior = run_path(str(Path(__file__).with_name("ch39-regge-parity-average.py")))
geometry = prior["geometry"]
edges, variables = geometry["EDGES"], geometry["VARIABLES"]
det, first = prior["determinant"], prior["derivatives"]
faces = [(edges.index((i, j)), [edges.index(e) for e in ((a, b), (a, c), (b, c))], n)
         for i, j, a, b, c, n in geometry["FACES"]]
second = {(i, j): first[i].derivative(j) for i in range(10) for j in range(i, 10)
          if i == j or set(edges[i]).isdisjoint(edges[j])}
lower = ((95461, 88907, 35516, 92289), (95003, 91339, 35622, 92557))
upper = ((98841, 99830, 37607, 99564), (98841, 99663, 37722, 100000))
depth, v0, cap = Q(126101, 1000), Q(67624, 1000), Q(68015, 1000)


def box(parity):
    return [(Q(lower[(parity+i) % 2][j-i-1], 100000),
             Q(upper[(parity+i) % 2][j-i-1], 100000)) for i, j in edges]


def midpoint_sum(intervals):
    # All local midpoint angles use the exact determinant and its exact partials.
    grid = [[a+(b-a)*Q(2*k+1, 6) for k in range(3)] for a, b in intervals]
    area_table = []
    for _, face, valence in faces:
        table = {}
        for x, y, z in product(*(grid[j] for j in face)):
            area = arb(prior["area_polynomial"](x, y, z)).sqrt()/4
            table[x, y, z] = area
        area_table.append((table, arb.pi()*(Q(2, valence)-Q(1, 2))))
    action, volume = arb(0), arb(0)
    for q in product(*grid):
        root = arb(det(*q)).sqrt()
        volume += root/24
        for (opposite, (i, j, k), _), (areas, offset) in zip(faces, area_table):
            area = areas[q[i], q[j], q[k]]
            deficit = (arb(first[opposite](*q))/(2*area*root)).atan()+offset
            action += area*deficit
    return action/3**10, volume/3**10


def differential_bounds(cell):
    coordinates = [(a+b)/2+(b-a)*v/2 for (a, b), v in zip(cell, variables)]
    q = [arb(a).union(arb(b)) for a, b in cell]

    def enclose(poly):
        return geometry["range_on_unit_box"](poly.compose(*coordinates))

    d = enclose(det)
    root = d.sqrt()
    de = [enclose(p) for p in first]
    d2 = {key: enclose(p) for key, p in second.items()}
    v1 = [a/(48*root) for a in de]
    v2 = [(d2[i, i]-a*a/(2*d))/(48*root) for i, a in enumerate(de)]
    f1, f2 = [arb(0) for _ in edges], [arb(0) for _ in edges]
    for opposite, face, valence in faces:
        area = enclose(prior["area_polynomial"](*(variables[i] for i in face))).sqrt()/4
        cot = de[opposite]/(2*area*root)
        angle = cot.atan()+arb.pi()*(Q(2, valence)-Q(1, 2))
        for pos in range(3):
            i, j, k = (face[(pos+h) % 3] for h in range(3))
            da = (q[j]+q[k]-q[i])/(16*area)
            dda = -1/(16*area)-da*da/area
            dcot = (d2[tuple(sorted((i, opposite)))]
                    - de[opposite]*(da/area+de[i]/(2*d)))/(2*area*root)
            f1[i] += da*angle
            f2[i] += dda*angle+da*dcot/(1+cot*cot)
    scale = depth/(2*arb(v0).sqrt())
    return f2, v2, [f+scale*v for f, v in zip(f1, v1)], v1


def local(parity):
    intervals = box(parity)
    for q in product(*intervals):
        matrix = geometry["gram"](q)
        for k in range(1, 5):
            assert fmpq_mat([row[:k] for row in matrix[:k]]).det() > 0
        assert det(*q) > Q(625045, 10000000)*max(q)**4
    halves = [[(a, (a+b)/2), ((a+b)/2, b)] for a, b in intervals]
    hull = None
    for cell in product(*halves):
        values = differential_bounds(cell)
        if hull is None:
            hull = values
        else:
            hull = [[u.union(v) for u, v in zip(old, new)] for old, new in zip(hull, values)]
    means = list(midpoint_sum(intervals))
    for kind in range(2):
        means[kind] += sum(d2*(b-a)**2/216 for d2, (a, b) in zip(hull[kind], intervals))
    return means, hull[2:]


def main():
    ctx.prec = 192
    means = [arb(0), arb(0)]
    derivatives = [defaultdict(lambda: arb(0)) for _ in range(2)]
    for parity in range(2):
        local_means, local_derivatives = local(parity)
        for k in range(2):
            means[k] += 3072*local_means[k]
            for (i, j), value in zip(edges, local_derivatives[k]):
                derivatives[k][(parity+i) % 2, j-i] += (24//comb(4, j-i))*value
    variance = [arb(0), arb(0)]
    box_volume = arb(1)
    for parity, size in product(range(2), range(1, 5)):
        width = Q(upper[parity][size-1]-lower[parity][size-1], 100000)
        count = 128*comb(4, size)
        box_volume *= arb(width)**count
        for k in range(2):
            variance[k] += count*width**2*abs(derivatives[k][parity, size]).upper()**2/12
    a, v = (m.upper() for m in means)
    vw, vv = (b.upper() for b in variance)
    t = -depth*arb(v0).sqrt()-a-depth*(v-v0)/(2*arb(v0).sqrt())
    gap = cap-v
    assert t > 0 and gap > 0
    fraction = t*t/(vw+t*t)-vv/(vv+gap*gap)
    norm = prior["projected"]["normalization_bound"]()
    p = fraction*box_volume/(arb(cap)**1920*norm)
    bound = arb(Q(9798, 100))
    print("action and volume means", a, v, flush=True)
    print("score and volume variance bounds", vw, vv, flush=True)
    print("joint fraction", fraction, flush=True)
    assert a < arb("-1037.56379") and v < arb("67.623591")
    assert vw < arb("4.41831") and vv < arb("0.006661")
    assert fraction > arb("0.03144")
    assert p.log()/arb(10).log() > arb("-4913.315")
    print("log10 probability", p.log()/arb(10).log(), flush=True)
    for degree, threshold in ((15277, "-0.072"), (15279, "-3.72")):
        score = 1-p*(1+(degree*(arb(depth)/bound).acosh()).cosh())
        assert score < arb(threshold)
        print("Chebyshev expectation upper bound", degree, score, flush=True)


if __name__ == "__main__":
    main()
