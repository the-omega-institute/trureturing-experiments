"""在端点字符相同的两个相邻真零点之间，隔离一对反号的锥形交叉。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

cones = run_path(str(Path(__file__).with_name("ch39-nine-coulomb-cones.py")))
edge = cones["edge"]


def verify():
    ctx.prec = 160
    index = 2346342
    locations = [(index,"1310657.588363770725"),(index,"1310658.235170191358")]
    signs = cones["verify_crossings"](locations)
    assert signs == [-1,1]
    a,b = (acb.zeta_zero(n).imag for n in (index,index+1))
    for h,winner in ((a,2),((arb(locations[0][1])+arb(locations[1][1]))/2,1),(b,2)):
        matrices = edge["pub"]["full_blocks"](h,edge["F"])
        cut = arb(".35")
        selected = matrices[winner]
        assert edge["below"](selected,cut) == 1
        upper = edge["enclosure"](selected,edge["seed"](selected),cut)[0].upper()
        assert all(edge["below"](M,upper) == 0 for k,M in enumerate(matrices) if k != winner)
    print("该相邻零点区间的左端、两盒之间和右端，基态字符分别为 2、1、2。")


if __name__ == "__main__":
    verify()
