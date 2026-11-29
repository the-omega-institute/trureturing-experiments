"""强电能区间内，三条原边的复合态跃迁怎样将六站带分成两个三态带。"""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("ch39-moving-local-gauss-baryon.py")))


def verify():
    shell = base["shell"]
    edges = {(i,j) for i,j,_,_ in shell["geo"]["edges"]}
    sites = shell["geo"]["sites"]
    rotation = [sites.index((y,z,x)) for x,y,z in sites]
    pairs = sorted((i,j) for i,j in edges if j<6)
    assert set(pairs) == {(0,2),(1,3),(4,5)}
    assert {tuple(sorted((rotation[i],rotation[j]))) for i,j in pairs} == set(pairs)
    eps = Q(1,10**6)
    inverse_gap = Q(3,4)
    remainder = 54*inverse_gap**3*139**2*eps/(1-inverse_gap*139*eps)
    assert remainder < Q(441,1000)
    hopping = Q(27,8)
    assert 18*hopping < 61
    outside = Q(62**2,10)*eps**2
    metric = 1+54*inverse_gap**2*eps**2
    assert remainder+outside + Q(57,20)*metric < hopping
    # 在 |z|≤31τ 区域内的两个已展开对角修正之和。
    diagonal = 54*inverse_gap*eps + 54*inverse_gap**2*139*eps**2
    assert diagonal < Q(1,1000)
    print("0<τ/J_E≤10⁻⁶ 时，第四与第三能级之差严格大于 5.7 τ³/J_E²。")


if __name__ == "__main__":
    verify()
