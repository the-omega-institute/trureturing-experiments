"""所有四维有限周期格上的二阶动量界，及二点格上完整九维轻空间的有限耦合界。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

previous = run_path(str(Path(__file__).with_name("ch39-shell-four-dimensional-momentum.py")))


def schur_insertion(g, c):
    return acb_mat([[abs(c[i, j])**2*g[i, j] for j in range(g.ncols())] for i in range(g.nrows())])


def low_energy_bound(j, a, multiplier):
    b = j+multiplier*a
    for i in range(a.nrows()):
        b[i, i] -= 16*multiplier
    roots = b.eig(multiple=True)
    assert all(z.imag.contains(0) for z in roots)
    return min(z.real.lower() for z in roots)


def coefficients(scale, zero, far):
    a, propagators, g, c = previous["free_blocks"](scale, zero, far)
    mass = sum(propagators[0][i, i].real*propagators[1][i, i].real for i in range(a.nrows()))
    assert mass < arb(".324")
    single_hop = schur_insertion(propagators[2]**2, propagators[3]**2)
    volume_bound = low_energy_bound(single_hop, a, arb("1e-12"))
    insertions = [schur_insertion(gr, cr) for gr, cr in zip(g, c)]
    block_bounds = []
    for k in range(1, 5):
        delta = 2*sum((insertions[r.bit_count()] for r in range(16)
                       if (r & ((1 << k)-1)).bit_count()%2), acb_mat(a.nrows(), a.nrows()))
        block_bounds.append(low_energy_bound(delta, a, arb("1e-10")))
    return volume_bound, block_bounds


def verify():
    options = previous["prior"]["options"]
    values = [coefficients(scale, zero, far) for scale, grids in zip((37257, 78597), options)
              for far, zero in product(grids, range(35, 44))]
    uniform = min(value for value, _ in values)/2
    assert uniform > arb("1.57e-8")
    u = arb(".1")
    generic = (18+28+84*u+24*(1+3*u+14*u*u)+6)/(1-2*u)
    assert generic < 120
    print("任意周期四维格上除以格点平方动量的二阶共同下界", uniform.str(12))
    remainder = previous["remainder_bound"]()
    for k, vals in enumerate(zip(*(block for _, block in values)), 1):
        floor = min(vals)
        upper_coupling = floor/((32+4*k)*remainder)
        print("二点格的平方动量、全轻空间二阶下界与正耦合上限下界",
              4*k, floor.str(9), upper_coupling.str(9))
        assert upper_coupling > arb("3.7e-9")


if __name__ == "__main__":
    verify()
