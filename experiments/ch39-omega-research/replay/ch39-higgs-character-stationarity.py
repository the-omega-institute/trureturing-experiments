"""十九站荷三局域四次作用在整个双钟环面上的对称凝聚区间。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

folder = Path(__file__).parent
shell = run_path(str(folder/"ch39-three-ray-chiral-boundary.py"))
pump = run_path(str(folder/"ch39-native-light-projector-pump.py"))
adjoint = pump["adjoint"]


def verify():
    ctx.prec = 160
    grid = 12
    roots = [acb(0, 2*arb.pi()*j/grid).exp() for j in range(grid)]
    base, links = pump["clock_matrices"](shell,3)
    # 每类钟的块各有六个外端，内端两条一组，单钟块范数等于 sqrt(2)。
    # 三条软辐边的拉普拉斯扰动范数至多为 6 delta。
    first = acb.zeta_zero(1).imag
    offset = shell["soft"]["point"]["study"]["offset"]
    delta = (arb(23)/25)*arb(2)**-20/(first**2+offset)
    change = 4*arb(2).sqrt()*(arb.pi()/(2*grid)).sin()+6*delta
    for k, basis in enumerate(pump["rotation_bases"](shell)):
        block = adjoint(basis)*base*basis
        a,b = (adjoint(basis)*part*basis for part in links)
        lows = []
        for za in roots:
            for zb in roots:
                link = za*a + zb*b
                values = (block+link+adjoint(link)).eig(algorithm="rump")
                assert all(z.imag.contains(0) for z in values)
                lows.append(min(z.real for z in values))
        worst = max(x.upper() for x in lows)+change if k==0 else min(x.lower() for x in lows)-change
        if k==0:
            assert worst < 4
        else:
            assert worst > arb(13)/2
        print("轮换字符、基态能量的全域单侧界", k,worst.str(13))


if __name__ == "__main__":
    verify()
