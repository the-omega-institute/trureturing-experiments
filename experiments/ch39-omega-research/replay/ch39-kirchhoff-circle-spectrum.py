"""等导纳 Kirchhoff 结点、三条奇异值分支与十八圈的零点频率窗。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


def circle_modes():
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    ctx.prec = 192
    pi = arb.pi()
    sites = geo["sites"]
    edge = {}
    for i in range(6):
        for j in (6,7,8):
            d = sum((x-y)**2 for x,y in zip(sites[i],sites[j],strict=True))
            edge[i,j] = (d,geo["unit"](i,j))

    def modes(h):
        phases = {d:acb(0,h*geo["theta"](d)).exp() for d in (244,724,804)}
        short = {e:phases[d]*b for e,(d,b) in edge.items()}
        # 归一化邻接块的公共相位对奇异值消去，内站按原编号 6、7、8 排列。
        # 循环坐标置换保持极点规范，因而三阶 Gram 为循环矩阵。
        offdiag = sum(short[i,6].conjugate()*short[i,7] for i in range(6))/18
        cube = acb(0,2*pi/3).exp()
        singular = [(arb(1)/3 + 2*(offdiag*cube**k).real).sqrt() for k in range(3)]
        assert all(0 < value < 1 for value in singular)
        return short, singular

    return modes


def circle_spectrum():
    modes = circle_modes()
    pi = arb.pi()

    def state(h):
        short, singular = modes(h)
        phase = pi*(h+arb(".5"))
        angles = [(phase,9), (phase+pi,9), (phase+pi/2,3), (phase-pi/2,3)]
        for value in singular:
            for sign in (-1,1):
                theta = (sign*value).acos()
                angles.extend([(phase-theta,1),(phase+theta,1)])
        return short, angles

    def angle_sum(h):
        _,angles = state(h)
        total = arb(0)
        for angle,multiplicity in angles:
            turns = (angle/(2*pi)).floor().unique_fmpz()
            assert turns is not None
            total += multiplicity*(angle-2*pi*turns)
        return total

    def count(h,eps):
        quantity = 36*eps + (angle_sum(h-eps)-angle_sum(h+eps))/(2*pi)
        k = quantity.unique_fmpz()
        assert k is not None and k >= 0
        return int(k)

    return state, count


def propagation_matrix(short,h):
    pi = arb.pi()
    bonds = list(short) + [(j,i) for i,j in short]
    full = acb_mat(36,36)
    for col,(i,j) in enumerate(bonds):
        if (i,j) in short:
            phase = short[i,j]
        else:
            phase = -acb(0,2*pi*h).exp()*short[j,i].conjugate()
        degree = 6 if j >= 6 else 3
        for row,(k,l) in enumerate(bonds):
            if k == j:
                full[row,col] = (arb(2)/degree-int(i==l))*phase
    return bonds, full


def verify():
    state, count = circle_spectrum()
    pi = arb.pi()
    # 与直接构造的 36 阶传播矩阵独立核对整条特征多项式。
    for h in (arb(2)/7,acb.zeta_zero(11431).imag):
        short,angles = state(h)
        _,full = propagation_matrix(short,h)
        if h < 1:
            eigenangles = [acb(0,t).exp() for t,_ in angles]
            assert len(eigenangles) == 16
            assert all(abs(v-w) > arb("1e-8") for k,v in enumerate(eigenangles)
                       for w in eigenangles[:k])
        characteristic = full.charpoly()
        # 37 个不同探测值独立覆盖至多 36 次多项式。
        for k in range(37):
            test = acb(2,arb(k)/37)
            product = prod((test-acb(0,angle).exp())**n for angle,n in angles)
            assert characteristic(test).overlaps(product)

    eps = arb(".005")
    counts = [count(z.imag,eps) for z in acb.zeta_zeros(1,1024)]
    assert (sum(c>0 for c in counts),sum(counts)) == (72,175)
    print("前 1024 枚的非空频率窗、窗内模数合计",sum(c>0 for c in counts),sum(counts))
    windows = {1:(".05928",".05929"),19:(".08957",".08959"),35:(".05859",".05861"),
               11430:(".11752",".11754"),11431:(".01192",".01194"),11432:(".08840",".08843"),
               964890:(".03441",".03443"),27804036:(".04768",".04770")}
    for n,(left,right) in windows.items():
        h = acb.zeta_zero(n).imag
        low,high = arb(0),arb(".251")
        assert count(h,high)>0
        for _ in range(28):
            mid = (low+high)/2
            if count(h,mid):
                high = mid
            else:
                low = mid
        assert arb(left) < low < high < arb(right)
        print(n,"最近本征频率误差",low.union(high).str(9))


if __name__ == "__main__":
    verify()
