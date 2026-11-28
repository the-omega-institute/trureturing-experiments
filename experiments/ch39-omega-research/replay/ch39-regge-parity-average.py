"""Average over a parity-dependent product box to certify a physical negative tail."""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq as Q, fmpq_mat

projected = run_path(str(Path(__file__).with_name("ch39-regge-projected-normalization.py")))
geometry = projected["geometry"]
edges = geometry["EDGES"]
determinant = geometry["determinant_polynomial"]()
derivatives = [determinant.derivative(i) for i in range(10)]
depth = Q(133867, 1000)


def box(parity):
    intervals = []
    for i, j in edges:
        if j-i == 3:
            lo = 3412 if (parity+i) % 2 else 3422
            hi = lo+175
        else:
            lo, hi = 9600, 10000
        intervals.append((Q(lo, 10000), Q(hi, 10000)))
    return intervals


def area_polynomial(x, y, z):
    return 2*(x*y+x*z+y*z)-x*x-y*y-z*z


def mean_action_error(intervals):
    # The inverse Gram metric has relative derivative norm at most speed
    # when a single squared edge varies at unit speed.
    min_center = min((a+b)/2 for a, b in intervals)
    row_error = 4*max((b-a)/2 for a, b in intervals)
    gram_floor = (min_center-row_error)/2
    assert gram_floor > Q(2, 15)
    speed = 1/(2*gram_floor)
    bounds = [arb(0) for _ in edges]
    for _, _, a, b, c, valence in geometry["FACES"]:
        triangle = [edges.index(pair) for pair in [(a, b), (a, c), (b, c)]]
        min_h = min(area_polynomial(*sides) for sides in product(*(intervals[e] for e in triangle)))
        root = arb(min_h).sqrt()
        for k in range(3):
            e, f, g = (triangle[(k+l) % 3] for l in range(3))
            slope = max(abs(y+z-x) for x, y, z in product(intervals[e], intervals[f], intervals[g]))
            first = slope/(4*root)
            second = 1/(4*root)+slope**2/(4*root**3)
            bounds[e] += arb.pi()*(1-Q(2, valence))*second + speed*first
    return sum(bound*(hi-lo)**2/24 for bound, (lo, hi) in zip(bounds, intervals))


def local_bounds(parity):
    intervals = box(parity)
    for vertex in product(*intervals):
        gram = geometry["gram"](vertex)
        for k in range(1, 5):
            assert fmpq_mat([row[:k] for row in gram[:k]]).det() > 0
        assert 16*determinant(*vertex) > max(vertex)**4
    center = [(lo+hi)/2 for lo, hi in intervals]
    d = determinant(*center)
    _, _, center_action, _ = geometry["face_enclosures"]([(x, x) for x in center],
                                                         determinant, derivatives)
    tmax = sum(abs(f(*center))*(hi-lo)/2 for f, (lo, hi) in zip(derivatives, intervals))/d
    center_volume = 256*arb(d).sqrt()
    assert center_volume*(1+tmax/4)**2 < Q(69939, 1000)
    mean_score = center_action + mean_action_error(intervals) + depth*center_volume.sqrt()/6144
    return d, mean_score


def main():
    ctx.prec = 192
    even_d, even_score = local_bounds(0)
    odd_d, odd_score = local_bounds(1)
    assert even_d == odd_d
    fraction = -(even_score+odd_score)/32
    assert fraction > 0
    numerator = fraction * arb(Q(1, 25))**2816 * arb(Q(7, 400))**1024 / arb(Q(69939, 1000))**1920
    norm = projected["normalization_bound"]()
    p = numerator/norm
    a = 5*arb(6144).sqrt()/4
    degree = (1/p-1).acosh()/(depth/a).acosh()
    power = (1/p).log()/(depth/a).log()
    response = (2*depth/(a*p)).log()/(depth-a)
    assert fraction > arb("1.08e-6")
    assert p > arb("1.61e-5622")
    assert 15564 < degree < 15565 and 41477 < power < 41478
    assert response < Q(36073, 100)
    print("fraction of the box with negative score", fraction)
    print("log10 probability lower bound", p.log()/arb(10).log())
    print("Chebyshev, monomial and response thresholds", degree, power, response)


if __name__ == "__main__":
    main()
