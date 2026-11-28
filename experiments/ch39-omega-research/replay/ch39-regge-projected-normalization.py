"""Upper-bound the cutoff volume using the ten-edge and middle five-edge charts."""

from math import ceil, comb, factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq as Q

half = run_path(str(Path(__file__).with_name("ch39-regge-half-box.py")))
geometry = half["geometry"]
floor = Q(131, 1000)
sum_floor = Q(6687, 1000)
middle_mean_floor = Q(598, 1000)


def check_geometry():
    determinant = geometry["determinant_polynomial"]()
    edges = geometry["EDGES"]
    # The determinant has degree four. Five rational evaluations per variable
    # identify the polynomial on each one-, two- or three-parameter family.
    for t in range(5):
        for b in range(5):
            for a in range(5):
                chart = [t if (i, j) == (0, 1) else a if i < 2 else b for i, j in edges]
                assert determinant(*chart) == Q(t*b*b, 4)*(3*a-Q(3*t, 4)-b)
            cycle = [t if j-i in (2, 3) else b for i, j in edges]
            assert determinant(*cycle) == Q(5, 16)*(3*b*t-b*b-t*t)**2
    assert floor/2 - 3*floor**2/16 < Q(1, 16)
    assert 5*(sum_floor/20)**4 < Q(1, 16)
    assert 125*middle_mean_floor**4 < 16


def uniform_sum(n, x):
    """CDF of a sum of n independent unit uniforms."""
    if x <= 0:
        return Q(0)
    if x >= n:
        return Q(1)
    return sum((-1)**j*comb(n, j)*(x-j)**n for j in range(int(x)+1))/factorial(n)


def chart_bounds():
    bins = 4096
    units = 10**18
    total = 0
    for i in range(bins):
        left = floor + (1-floor)*i/bins
        right = floor + (1-floor)*(i+1)/bins
        a = max(Q(1, 4) + left/3 + 1/(12*right**2), (sum_floor-1-3*right)/6)
        mass = uniform_sum(3, Q(3*(i+1), bins)) - uniform_sum(3, Q(3*i, bins))
        total += ceil(units*mass*uniform_sum(6, 6*(1-a)/(1-floor)))
    full = (1-floor)**9 * Q(total, units)
    projected = (1-floor)**4 * uniform_sum(4, (5-5*middle_mean_floor)/(1-floor))
    assert full < Q(28580714, 10**9) and projected < Q(398986386, 10**9)
    return arb(full)/arb(5).root(4), arb(projected)


def normalization_bound():
    full, projected = chart_bounds()
    j10 = 120 * 6**5 * full
    j5 = 15 * arb.pi().sqrt()/8 * arb(12)**2 * arb(12).sqrt() * projected
    return (j10*j5)**256/factorial(1920)


def main():
    ctx.prec = 192
    check_geometry()
    normalization = normalization_bound()
    half["check_corners"]()
    volume = half["curvature_bounds"]()
    probability = (2*arb(half["width"]))**3840/(2*volume**1920*normalization)
    upper = 5*arb(6144).sqrt()/4
    depth = arb(half["beta"])
    degree = (1/probability-1).acosh()/(depth/upper).acosh()
    power = (1/probability).log()/(depth/upper).log()
    response = (2*depth/(upper*probability)).log()/(depth-upper)
    assert probability > arb("4.22e-6334")
    assert 16736 < degree < 16737 and 42949 < power < 42950
    assert response < Q(368157, 1000)
    print("log10 volume upper bound", normalization.log()/arb(10).log())
    print("log10 probability lower bound", probability.log()/arb(10).log())
    print("Chebyshev, monomial and response thresholds", degree, power, response)


if __name__ == "__main__":
    main()
