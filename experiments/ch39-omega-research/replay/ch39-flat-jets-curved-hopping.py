"""用原图三角环比较相同弱场标定在弯曲背景上的两种物质动能。"""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

kinetic = run_path(str(Path(__file__).with_name("ch39-coulomb-matter-kinetic.py")))
shell = kinetic["native"]["shell"]
charges = kinetic["coulomb"]["charges"]


def static_face_bound(height):
    pole = shell["soft"]["pole"]
    clock_lengths = set(shell["geo"]["phases"](height))
    edges = {(i,j): (length, phase) for i,j,length,phase in shell["geo"]["edges"]}
    assert all(i < j for i,j in edges) and clock_lengths == {724,804}
    vertices = range(len(shell["geo"]["sites"]))
    assert max(sum(v in edge for edge in edges) for v in vertices) <= 18
    raw_deficits = [arb(0) for _ in vertices]
    fixed_faces = 0
    for i,j,k in combinations(vertices, 3):
        face = [(i,j),(j,k),(i,k)]
        if not all(edge in edges for edge in face):
            continue
        if any(pole not in edge and edges[edge][0] in clock_lengths for edge in face):
            continue
        a,b,c = [acb(1) if pole in edge else edges[edge][1] for edge in face]
        loop = a*b*c.conjugate()
        deficit = 1-sum((loop**q).real for q in charges)/3
        for v in (i,j,k):
            raw_deficits[v] += deficit
        fixed_faces += 1
    assert fixed_faces == 433 and all(x > arb(289)/100 for x in raw_deficits)
    print("无钟三角形", fixed_faces, "每站关联的未归半亏量总和大于 2.89")


def verify():
    ctx.prec = 160
    height = acb.zeta_zero(2346312).imag
    static_face_bound(height)
    # 在非平凡背景，B_i ≤ 1/(1+sum b) < 1/2。
    assert 1 / (1+Q(289,200)) < Q(1,2)
    # 任意 r≥1 有 r/2^r ≤ 1/2；相邻项之比为 (r+1)/(2r) ≤ 1。
    tolerance = Q(999,1000)*108/2048
    assert 3-Q(37,25)-tolerance > Q(146,100)
    assert Q(999,1000)*3-tolerance > Q(294,100)

    root = acb(-arb(1)/2, arb(3).sqrt()/2)
    basis = acb_mat([[root**(i*k) for k in range(3)] for i in range(3)])
    diagonal = kinetic["kinetic_diagonals"](height,basis)
    coulomb = kinetic["coulomb"]["full_blocks"](height,basis)
    i = kinetic["sectors"][1].index((1,0,0))
    j = kinetic["sectors"][0].index((0,0,0))
    intercept = coulomb[1][i,i].real-coulomb[0][j,j].real
    slope = diagonal[1][i]-diagonal[0][j]
    assert arb(".00060006") < intercept < arb(".00060008")
    assert arb("13.28446") < slope < arb("13.28448")
    assert arb(".01388") < intercept+slope/1000 < arb(".01389")
    error = arb(tolerance.numerator)/tolerance.denominator
    assert intercept+slope-error > arb("13.23")
    print("首枚零点的一对积态能差，弱作用在 (0.01388,0.01389)，曲率作用大于 13.23。")


if __name__ == "__main__":
    verify()
