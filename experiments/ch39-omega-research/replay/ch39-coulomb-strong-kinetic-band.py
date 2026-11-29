"""连续高度带上的三色动能分离及库仑试探能量上界。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-coulomb-matter-kinetic.py")))
native = model["native"]
shell = native["shell"]


def fixed_edges(charge):
    matrix = acb_mat(19, 19)
    for i, j, length, phase in shell["geo"]["edges"]:
        spoke = shell["soft"]["pole"] in (i,j)
        if not spoke and length in (724,804):
            continue
        transport = acb(1) if spoke else phase**charge
        for k in (i,j):
            matrix[k,k] += 1
        matrix[i,j] -= transport
        matrix[j,i] -= transport.conjugate()
    return matrix*arb(99)/100


def verify_green_bounds(first):
    assert first > 10**6 and shell["soft"]["point"]["study"]["offset"] > 0
    assert arb(23)/25*arb(2)**-20/first**2 < arb(1)/100
    assert set(shell["geo"]["phases"](first)) == {724,804}
    neutral = fixed_edges(0)
    for i in range(19):
        for j in range(19):
            neutral[i,j] += 1 - 6*int(i == j)
    for size in range(1,20):
        assert acb_mat([[neutral[i,j] for j in range(size)] for i in range(size)]).det().real > 0
    limits = {1:179, 13:152, 14:159}
    charges = model["coulomb"]["charges"]
    assert {abs(a-b) for a,b in combinations(charges,2)} == set(limits)
    for charge, bound in limits.items():
        lap = fixed_edges(charge)
        # 每条边的贡献半正定，正行列式排除了零模。
        assert lap.det().real > 0
        inverse = lap.inv()
        assert all(inverse[i,i].real < arb(bound)/1000 for i in range(19))
    assert 500 + 2*sum(limits.values()) == 1480


def verify():
    ctx.prec = 160
    first, last = (acb.zeta_zero(n).imag for n in (2346312,2346344))
    verify_green_bounds(first)
    z = acb(-arb(1)/2, arb(3).sqrt()/2)
    basis = acb_mat([[z**(i*k) for k in range(3)] for i in range(3)])
    samples = 0

    def cover(index, panels):
        nonlocal samples
        center = first + (last-first)*(2*index+1)/(2*panels)
        radius = (last-first)/(2*panels)
        height = center + arb(0,radius.upper())
        try:
            energies = model["kinetic_diagonals"](height, basis)
            base = energies[0][0]
            separated = all(x > base+3 for block in energies[1:] for x in block)
        except (ValueError, ZeroDivisionError):
            separated = False
        if separated:
            samples += 1
            return
        assert panels < 2**18, (index, panels)
        cover(2*index, 2*panels)
        cover(2*index+1, 2*panels)

    assert model["sectors"][0][0] == (0,0,0)
    for index in range(1024):
        cover(index, 1024)
    print("连续高度带的动能差严格超过 3，已覆盖子区间", samples)
    print("t ≥ 1/2 的全谱基态唯一，属于字符 0，第一谱隙严格大于 3t−37/25。")


if __name__ == "__main__":
    verify()
