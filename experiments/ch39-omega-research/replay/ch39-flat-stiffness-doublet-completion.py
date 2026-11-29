"""比较弱双重态的两种规范迹补全，并以四次 Cartan 迹区分颜色表示。"""

from fractions import Fraction
from itertools import combinations_with_replacement

from flint import arb, ctx


def moments(weights):
    return tuple(sum(w**k for w in weights) for k in (2,4))


def check_center_quotient(counts):
    # q=6Y。相邻三个代表包含各同余类绝对值最小、次小的整数。
    multiplets = (("弱双重态", 2, 3), ("色三重态", 3, -2),
                  ("反三重态", 3, 2), ("全单态", 1, 0))
    increments = []
    for name, dimension, residue in multiplets:
        absolute = sorted({abs(residue + 6*k) for k in (-1, 0, 1)})
        first, second = absolute[:2]
        increments.append(dimension*(second**2 - first**2))
        print(name, "最小与次小绝对整数荷", first, second)
    assert increments == [144, 36, 36, 36]
    assert Fraction(min(increments), 60) == Fraction(3, 5)
    for count in counts:
        assert Fraction((2*3**2 + 3*2**2)*count, 60) == Fraction(count, 2)
    # C=diag(1,1,-2)。一对共轭三重态的三次迹符号相反。
    cubic = sum(h**3 for h in (1, 1, -2))
    fermions = counts[1]
    assert cubic == -6 and fermions % 2 == 1
    assert abs(cubic*(2*(fermions//2) - fermions)) == 6
    print("首个超荷二次迹偏差及单手征重层最小绝对色三次迹", Fraction(3, 5), abs(cubic))


def verify():
    doublet = (1,-1)
    fundamental = (1,-1,0)
    symmetric = tuple(a+b for a,b in combinations_with_replacement(fundamental,2))
    assert moments(doublet) == moments(fundamental) == (2,2)
    assert moments(symmetric) == (10,34)
    # 使用 q=6Y。三支指标顺序为 GUT 归一超荷、弱、色。
    d = (Fraction(2*3**2,60), Fraction(1,2), 0)
    t = (Fraction(3*2**2,60), 0, Fraction(1,2))
    assert tuple(a+b for a,b in zip(d,t)) == (Fraction(1,2),)*3
    # 五个基本色表示可以换成一个对称六维和一个荷六单态。
    assert 5*len(fundamental)*2**2 == len(symmetric)*2**2+6**2
    assert 5*moments(fundamental)[0] == moments(symmetric)[0]
    assert (2+2*2)%6 == 0 and (-2+2)%6 == 0
    counts = (92243,230889)
    excesses = []
    for count in counts:
        groups,left = divmod(count,5)
        cost = groups*(6+1)+left*3
        excess = groups*(moments(symmetric)[1]-5*moments(fundamental)[1])
        assert excess == 24*groups
        excesses.append(excess)
        print("双重态数、逐份补成基本表示的新增维数、另一二次补全的新增维数、色四次迹超额",
              count,3*count,cost,excess)
    assert 3*sum(counts) == 969396
    ctx.prec = 160
    mass_squared = (arb(".00000252018746129","1.1e-11"),arb(".51337302822341","1.1e-11"))
    light, heavy = [4/x+48/(x*x) for x in mass_squared]
    difference = -excesses[0]*light+excesses[1]*heavy
    assert difference < -3*10**18
    print("单胞闭合色探针的行列式四阶导数差",difference.str(12))
    # 色 Cartan 权为整数，正负谱成对。若出现 |h|≥2，至少多出 24。
    heavy_ceiling = (2*counts[1])**2
    light_excess_floor = 24*light-heavy_ceiling*heavy
    assert light_excess_floor > 10**14 and 24*heavy > 4500
    print("轻层有高权时最坏可辨差与仅重层有高权时的最小差",
          light_excess_floor.str(12),(24*heavy).str(12))
    check_center_quotient(counts)


if __name__ == "__main__":
    verify()
