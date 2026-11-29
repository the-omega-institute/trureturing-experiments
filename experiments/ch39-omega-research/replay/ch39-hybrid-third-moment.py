"""整塔等权、确定性正扩展配平平方质量前三个矩的最少新增模数。"""
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, arb_poly

local = run_path(str(Path(__file__).with_name("ch39-local-color-gap-source.py")))
six = local["six"]
ceiling = 288200


@dataclass
class Endpoint:
    count: int
    trace: arb
    squares: arb
    cubes: arb
    first: arb
    second: arb
    third: arb
    site: arb
    green: arb

    def bare(self, k):
        return (self.count + 1)*(k + self.first) - self.trace

    def second_floor(self, k):
        return (self.squares + self.bare(k)**2)*(arb(1)/(self.count + 1)) - self.second

    def second_ceiling(self, k):
        return self.second_floor(k) + 2*ceiling*self.bare(k)*(arb(1)/(self.count + 1))

    def third_edge(self, k, ell, site):
        mass = self.bare(k)
        base = (self.cubes + mass**3)*(arb(1)/(self.count + 1)) - self.third
        return base + 3*(ell - self.second_floor(k))*(mass + site)*arb("0.5")


def read_grid(g):
    before, after = (six["spectrum"](g[0], h, g[1]) for h in (35, 36))
    unit = (sum(v.log() for v in before[:9])/9).exp()
    old, new = ([v/unit for v in row] for row in (before, after))
    q, p = sum(v*v for v in new), sum(v**3 for v in new)
    matrix = local["normalized"](g[0], 36, g[1])/unit
    assert 0 < min(new) and max(new) < ceiling
    return Endpoint(len(new), sum(new), q, p,
                    sum(v*v.log() for v in new) - sum(v*v.log() for v in old),
                    q - sum(v*v for v in old), (p - sum(v**3 for v in old))/2,
                    matrix[9, 9].real, matrix.inv()[9, 9].real)


def exclude_single(a, b):
    # 某端没有新增模时，它独自固定 k 与 ell。
    ka, kb = a.trace/a.count - a.first, b.trace/b.count - b.first
    assert ka > kb and a.bare(kb) < 0
    assert b.second_floor(ka) > a.squares/a.count - a.second

    # 低 k 段只需比较二阶矩。
    assert a.bare(arb(94391)) < 0
    k = arb_poly([0, 1])
    low = b.second_floor(k) - a.second_ceiling(k)
    assert low.degree() == 2 and low[2] < 0 and low(94391) > 0 and low(140000) > 0

    # 两端的三阶矩差对 ell 仿射，只需小壳整个二阶可行区间的两个端点。
    for ell in (a.second_floor(k), a.second_ceiling(k)):
        gap = a.third_edge(k, ell, 0) - b.third_edge(k, ell, ceiling)
        shifted = gap(k + 140000)
        assert shifted[0] > 10**16 and all(v > 0 for v in shifted.coeffs())


def construct_two(g):
    d = g.count + 2
    k, ell, target = 10**6, 22311000000000, 6078*10**17
    total = d*(k + g.first) - g.trace
    squares = d*(ell + g.second) - g.squares
    stop = 100000*total
    assert total > 0 and 0 < g.green < 1/arb(216000)
    assert squares < total**2 and 2*squares - 4*stop > total**2

    def residual(strength):
        span = (2*squares - 4*strength - total**2).sqrt()
        hi, lo = (total + span)/2, (total - span)/2
        assert lo > 0 and hi > strength*g.green
        cube = g.cubes + hi**3 + lo**3 + 3*strength*(hi + g.site)
        return cube/d - g.third - target

    assert residual(0) > 0 and residual(stop) < 0


def verify():
    local["native"]["refresh_geometry"]()
    small = [read_grid(g) for g in six["grids"](37257, (632, 804))]
    large = [read_grid(g) for g in six["grids"](78597, (632, 724, 804))]
    for a, b in product(small, large):
        exclude_single(a, b)
    for g in small + large:
        construct_two(g)
    print("任意单模接触的三矩排除，逐对验证", len(small)*len(large))
    print("同一重站、两个额外模的三矩构造，独立端点", len(small + large))


if __name__ == "__main__":
    verify()
