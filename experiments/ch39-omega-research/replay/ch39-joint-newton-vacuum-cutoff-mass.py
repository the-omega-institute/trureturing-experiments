"""以 Arb 复算共同移尺下牛顿、真空两读数给出的截止总权区间。"""

from fractions import Fraction
from math import factorial, prod
import json

from flint import arb, ctx


NODES = tuple(Fraction(i, 3) for i in (3, 4, 5, 6))
WEIGHTS = tuple(1/prod(t-s for s in NODES if s != t) for t in NODES)


def ball(q):
    return arb(q.numerator)/q.denominator


def ticks(x, scale=10**12):
    return [int((scale*x.lower().fmpq()).floor()), int((scale*x.upper().fmpq()).ceil())]


def main():
    if not __debug__:
        raise RuntimeError("须启用区间断言")
    ctx.prec = 256
    z = arb(1)/4
    t = tuple(map(ball, NODES))
    weights = tuple(map(ball, WEIGHTS))
    assert [sum(l*s**k for l, s in zip(WEIGHTS, NODES)) for k in range(4)] == [0, 0, 0, 1]
    factors = {}
    moments = {}
    for j in (1, 2):
        sigma = sum(l*s**j*s.log() for l, s in zip(weights, t))
        m = 3-j
        moments[m] = factorial(3)*sigma/((-1)**(m-1)*factorial(j)*factorial(m-1))
        factors[j] = (-1)**(j+1)*factorial(j)/(z**j*sigma)

    def kernel(j, y):
        # H(t,y)=y^{-j} E_{j+1}(zty)，E 是广义指数积分。
        return factors[j]*sum(l*(z*s*y).expint(j+1) for l, s in zip(weights, t))/y**j

    slope = z*moments[1]/moments[2]
    assert (factors[1]/factors[2]).overlaps(slope) and slope > 0
    # 等距节点上的指数差商亦有独立的三次前向差分闭式。
    for y in (arb(1), arb(5)/4, arb(3)/2):
        dd = sum(l*(-z*s*y).exp() for l, s in zip(weights, t))
        exact = (-z*y).exp()*((-z*y/3).exp()-1)**3/(6*(arb(1)/3)**3)
        assert dd.overlaps(exact) and dd < 0
        dn, dv = (-factors[j]*dd/y**(j+1) for j in (1, 2))
        assert (dn/dv).overlaps(slope*y) and dn < 0 and dv < 0

    a, b = Fraction(1), Fraction(3, 2)
    N, V = arb(73)/100, arb(1)/2
    rho = N/V
    na, va = kernel(1, ball(a)), kernel(2, ball(a))
    nb, vb = kernel(1, ball(b)), kernel(2, ball(b))
    assert na/va < rho < nb/vb
    lo, hi = a, b
    for _ in range(80):
        middle = (lo+hi)/2
        value = kernel(1, ball(middle))-rho*kernel(2, ball(middle))
        if value < 0:
            lo = middle
        else:
            assert value > 0
            hi = middle
    ystar = ball(lo).union(ball(hi))
    single = V/kernel(2, ystar)
    determinant = va*nb-vb*na
    mass_a = (V*nb-N*vb)/determinant
    mass_b = (N*va-V*na)/determinant
    assert determinant > 0 and mass_a > 0 and mass_b > 0
    maximal = mass_a+mass_b
    assert (mass_a*va+mass_b*vb).contains(V) and (mass_a*na+mass_b*nb).contains(N)
    assert (single*kernel(1, ystar)).overlaps(N)
    assert V/va < single < maximal < V/vb
    row = {"kernel_at_a_NV": [ticks(na), ticks(va)], "kernel_at_b_NV": [ticks(nb), ticks(vb)],
           "derivative_ratio_constant": ticks(slope), "report_NV": ["73/100", "1/2"],
           "single_location": ticks(ystar), "min_mass": ticks(single), "max_mass": ticks(maximal),
           "max_endpoint_masses": [ticks(mass_a), ticks(mass_b)],
           "vacuum_only_bounds": [ticks(V/va), ticks(V/vb)], "denominator": 10**12}
    print("JOINT", json.dumps(row, separators=(",", ":")))


if __name__ == "__main__":
    main()
