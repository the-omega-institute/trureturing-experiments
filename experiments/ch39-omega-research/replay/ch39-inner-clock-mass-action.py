"""三个内站的标记响应、相位共轭商与两圈物质质量所需的谱变化。"""
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat

equal = run_path(str(Path(__file__).with_name("ch39-equal-determinant-two-loop.py")))
q = equal["q"]


def sectors(schur, phase):
    g = schur(phase).inv()
    inner = acb_mat([[g[i,j] for j in (6,7,8)] for i in (6,7,8)]).inv()
    omega = acb(0,2*arb.pi()/3).exp()
    return [sum(inner[0,j]*omega**(j*k) for j in range(3)).real for k in range(3)]


def affine_clock(schur):
    signs = ((1,1),(1,-1),(-1,1),(-1,-1))
    corners = arb_mat([sectors(schur,{724:acb(z),804:acb(w)}) for z,w in signs])
    hadamard = arb_mat([[1,z,w,z*w] for z,w in signs])
    coefficients = hadamard.solve(corners)
    offset = arb_mat([[coefficients[0,i]] for i in range(3)])
    linear = arb_mat([[coefficients[j+1,i] for j in range(3)] for i in range(3)])
    assert q("-.040750") < linear.det() < q("-.040748")
    return offset, linear


def check_refined_symmetry(model, actual):
    six = equal["native"]["six"]
    finite = six["spectrum"].__globals__["finite"]
    reflection = [model["sites"].index((y,x,z)) for x,y,z in model["sites"]]
    reflected_phase = {d:v.conjugate() for d,v in actual.items()}
    for size, far in six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804)):
        matrix, mass = finite["pencil"](size,36,far,phases=actual)
        other, reverse_mass = finite["pencil"](size,36,far,phases=reflected_phase)
        relays = {}
        next_site = 19
        for i,j,d,_ in model["edges"]:
            n = len(finite["steps"](size,d,d in far))-1
            if n:
                relays[i,j] = tuple(range(next_site,next_site+n))
                next_site += n
        mapping = list(reflection)
        for i,j in relays:
            mapping.extend(relays[reflection[i],reflection[j]])
        assert sorted(mapping) == list(range(len(mass)))
        for i,ri in enumerate(mapping):
            assert (mass[i]-reverse_mass[ri]).contains(0)
            for j,rj in enumerate(mapping):
                assert (matrix[i,j].conjugate()-other[ri,rj]).contains(0)


def verify():
    model, schur, actual = equal["shell"]()
    check_refined_symmetry(model, actual)
    offset, linear = affine_clock(schur)
    values = {}
    for height in range(36,44):
        ph = model["phases"](acb.zeta_zero(height).imag)
        measured = sectors(schur, ph)
        values[height] = measured
        ordered = arb_mat([[v] for v in measured])
        expected = [ph[724].real, ph[804].real, (ph[724]*ph[804].conjugate()).real]
        restored = linear.solve(ordered-offset).entries()
        assert all((a-b).contains(0) for a,b in zip(restored,expected))
        for order in permutations(range(3)):
            if order == (0,1,2):
                continue
            x,y,z = linear.solve(arb_mat([[measured[j]] for j in order])-offset).entries()
            assert not (x*x+y*y+z*z-2*x*y*z-1).contains(0)
    print("三个带标记响应的系数矩阵行列式",linear.det().str(16))
    print("第36至43枚的全部错误谱排序均不在相位曲面上")

    # 仿射依赖权重的统一取向与物理根中 1+4w 的五个符号一致。
    heights = (36,38,39,41,43)
    rows = [[arb(1),*values[n]] for n in heights]
    minors = [(-1)**i * arb_mat(rows[:i]+rows[i+1:]).det() for i in range(5)]
    signs = (1,-1,1,-1,1)
    orientation = 1 if minors[0]>0 else -1
    assert all(c*orientation*sign>0 for c,sign in zip(minors,signs))
    print("五枚实际输入的仿射依赖权重",
          [(c/sum(abs(u) for u in minors)).str(10) for c in minors])
    # 即使允许各物种使用不同归一化探针，仍受同一谱幅比限制。
    spectrum = values[41]
    radius_ratio = max(x.upper() for x in spectrum)/min(x.lower() for x in spectrum)
    tables = equal["spectra"]((model["phases"](acb.zeta_zero(41).imag),))
    w = equal["root_boxes"](tables,center=("-.250118","24.21615"),iterations=5,
                             rw_text="1e-12",rl_text="3e-11")[0][0]
    eu = abs((1-5*w)/(1+5*w))
    dl = abs((1-w)/(1+4*w))
    print("第41枚全近大网格端：谱幅比、w、E/U、D/L", *(a.str(15) for a in (radius_ratio,w,eu,dl)))
    for ratio in (eu,dl):
        print("质量的最小对数斜率下界",(ratio.log()/radius_ratio.log()).lower().str(12))
    assert eu > radius_ratio**53 and dl > radius_ratio**192
    assert eu**2 > radius_ratio**107 and dl**2 > radius_ratio**384
    # 三个高度的正谱响应在对数凸条件下必线性无关。
    a, b, c = values[36], values[38], values[41]
    assert b[0] < b[1] and c[1] < c[2] < c[0]
    assert a[1] < c[1] < b[1] and b[1]*c[2]/c[1] > c[0]
    gain_x = (a[0]/c[0])**53
    gain_y = ((b[2]/b[1])/(c[2]/c[1]))**53
    assert gain_x > 3_800_000_000 and gain_y > q("1.268")
    assert (1-1/gain_x)*gain_y > 1
    print("三高度的 X 和 Y 放大下界", gain_x.lower().str(10), gain_y.lower().str(10))


if __name__ == "__main__":
    verify()
