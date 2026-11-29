"""三边界静色源最低通量空间中，Wilson 磁项的精确一阶矩阵与有限谱隙。"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

import sympy as sp

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify():
    boundary = shell["boundary_sites"]()
    edges = {(i,j) for i,j,_,_ in shell["geo"]["edges"]}
    triangles = [t for t in combinations(range(19),3) if all(e in edges for e in combinations(t,2))]
    assert tuple(sorted(boundary)) in triangles
    assert len(triangles) == 529
    # 在单位范数三色 epsilon 张量中，约化到一个源的密度为 I/3。
    epsilon = {p:(-1)**sum(p[i]>p[j] for i,j in combinations(range(3),2))
               for p in permutations(range(3))}
    marginal = sp.Matrix(3,3,lambda i,j:sum(epsilon.get((i,a,b),0)*epsilon.get((j,a,b),0)
                                            for a in range(3) for b in range(3))/sp.Integer(6))
    assert marginal == sp.eye(3)/3
    # Haar 正交性使 <tr U, tr U>=1；两个同向迹的平均由中心荷给零。
    off = -sp.Rational(1,2)*marginal[0,0]/3
    magnetic = sp.ones(3)*off-sp.eye(3)*off
    assert magnetic.eigenvals() == {-sp.Rational(1,9):1,sp.Rational(1,18):2}
    gap = Q(4,3)
    assert Q(1,6)-Q(1,12)/(gap-2*Q(1,12)) == Q(2,21)
    # 基本表示三重张量的不变部分为一个 epsilon；积分 (Re tr U)^2 tr U = 1/4。
    second = sp.eye(3)/18+(sp.ones(3)-sp.eye(3))/108
    outside = second-magnetic**2
    assert outside.eigenvals() == {sp.Rational(5,81):1,sp.Rational(7,162):2}
    leakage = Q(528,18)+Q(7,162)
    assert Q(1,6)-leakage/(600*gap-529-Q(1,18)) > Q(1,18)
    assert Q(1,6)-Q(7,162)/(gap-1-Q(1,18)) == Q(1,90)
    print("529 面同权且 0<λ≤J_E/600，第一谱隙大于 λ/18；只保留边界面可放宽至 λ≤J_E。")
    print("边界面的去常数磁矩阵，无量纲本征值 −1/9, 1/18, 1/18。")
    print("仅此面、0<λ≤J_E/12 时，完整物理谱第一隙至少 2λ/21。")


if __name__ == "__main__":
    verify()
