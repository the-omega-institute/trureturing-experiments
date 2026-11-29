"""不对路径混合做保模修正时，真实零点在百万步内的闭环排除。"""
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx

directory = Path(__file__).parent


def nearest_distance(x):
    n = (x+arb(1)/2).floor().unique_fmpz()
    assert n is not None
    return abs(x-n)


def verify():
    voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
    geo = run_path(str(directory/"ch39-arc-relative-determinant.py"))
    ctx.prec = 640
    edges = list(voronoi["conductances"](17,geo["sites"]))
    two_pi = 2*arb.pi()
    angles = [geo["unit"](i,j).arg()/two_pi for i,j,_ in edges]
    native = {(i,j):d for i,j,d,_ in geo["edges"]}
    assert all(native[i,j]!=200 for i,j,_ in edges)
    assert [native[i,j] for i,j in ((0,7),(2,7),(2,8),(0,8))]==[724,804,724,804]
    # Re-evaluate the two reference angles at the working precision.
    difference = (1-arb(724)/1734).acos()-(1-arb(804)/1734).acos()
    zeros = (1,19,35,11430,11431,11432,964890,27804036)
    targets = [difference*acb.zeta_zero(n).imag/arb.pi() for n in zeros]
    cases = [
        (30,(158068401161629,240276960486830,343021726837516,143664090273162),
         arb("2e-16"),arb("1.99e-32")),
        (10**6,(83962651153702754616072787613767116276450371,
                97011693000753979271898302044524441455140967),
         arb("2.8e-45"),arb("3.91e-90")),
    ]
    for length,denominators,angular_floor,loss_floor in cases:
        defects = [max(nearest_distance(h*x).upper() for x in angles) for h in denominators]
        for n,target in zip(zeros,targets,strict=True):
            bounds = [two_pi*(nearest_distance(h*target)-4*length*defect)/(4*h)
                      for h,defect in zip(denominators,defects,strict=True)]
            assert max(bounds)>angular_floor
        assert 1-angular_floor.cos()>loss_floor
        print("每边最大步数、八枚零点共同单路径角误差下界、复振幅误差下界",
              length,angular_floor.str(6),loss_floor.str(6))


if __name__=="__main__":
    verify()
