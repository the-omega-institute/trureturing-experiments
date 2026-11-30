"""重放原十三格五链希格斯场的实际/平滑四个背景及全部基态逐键的雷吉读数。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
regge = run_path(str(ROOT / "ch39-regge-prime-clock-smooth-midpoints.py"))
N = 13


def links(height):
    identity = acb_mat([[1, 0], [0, 1]])
    tx = acb_mat([[0, 1], [1, 0]])
    ty = acb_mat([[0, -1j], [1j, 0]])
    axis = (arb(8741547)/12563572).sqrt()
    angles = [regge["native"][key]*height for key in ("a", "b")]
    u, v = [angle.cos()*identity+acb(0, angle.sin())*direction
            for angle, direction in zip(angles, (tx, axis*tx+(1-axis**2).sqrt()*ty))]
    def adj(z):
        return z.transpose().conjugate()
    matrices = (u, v, adj(u), adj(v), adj(u*v*adj(u)*adj(v)))
    words = []
    for m in matrices:
        words.append(((m[0, 0]+m[1, 1]).real/2,
                      ((m[1, 0]+m[0, 1]).imag/2, (m[0, 1]-m[1, 0]).real/2,
                       (m[0, 0]-m[1, 1]).imag/2)))
    return words, u


def evaluate(height):
    words, u = links(height)
    trig = [(2*arb.pi()*i/N).sin_cos() for i in range(N)]
    weighted = [[(a*c, tuple(x*s for x in v)) for s,c in trig] for a,v in words]
    def eigenscore(k):
        indices = (*k, -sum(k) % N)
        terms = [w[i] for w, i in zip(weighted, indices)]
        scalar = sum(a for a,_ in terms)
        vector = tuple(sum(v[i] for _,v in terms) for i in range(3))
        norm = sum(x*x for x in vector).nonnegative_part().sqrt()
        return scalar, vector, norm

    # T(-k)=T(k) 严格成立。只需求每对的一个代表，但比较覆盖全部 13^4 个动量。
    records = []
    for k in product(range(N), repeat=4):
        if k > tuple(-j % N for j in k):
            continue
        scalar, _, norm = eigenscore(k)
        records.append((k, scalar+norm))
    assert len(records) == (N**4+1)//2
    winner, best = max(records, key=lambda record: float(record[1].mid()))
    second = max(v.upper() for k,v in records if k != winner)
    scalar, vector, norm = eigenscore(winner)
    assert best > second and norm > 0 and best > 4
    gap = 2*min(best-second, 2*norm)
    assert gap > arb("1e-6")

    a, v = words[0]
    sn, cs = trig[winner[0]]
    overlap = a*cs + sn*sum(x*y for x,y in zip(vector,v))/norm
    # 用两个波矢的本征投影直接检验两项对角实部，以及任意叠加的交叉系数。
    x, y, z = vector
    spin = acb_mat([[z, acb(x, -y)], [acb(x, y), -z]])/norm
    identity = acb_mat([[1, 0], [0, 1]])
    negative, positive = (identity-spin)/2, (identity+spin)/2
    adjoint = u.transpose().conjugate()
    for projection, phase in ((negative, acb(cs, sn)), (positive, acb(cs, -sn))):
        check = (phase*(projection*u).trace()).real-overlap
        assert check.contains(0) and abs(check) < arb("1e-24")
    cross = negative*(u+adjoint)*positive
    assert all(z.contains(0) and abs(z) < arb("1e-24") for row in cross.tolist() for z in row)
    p = (1+overlap)/2
    slope = regge["load_slope"](overlap)
    assert p > arb(".9")
    return winner, best, gap, p, slope, regge["load_slope"](a)


def verify():
    ctx.prec = 192
    expected = {10868: ((3,4,10,9), ("86.1151060","86.2236747")),
                11366: ((3,6,10,7), ("89.8297287","89.9201629"))}
    for n, (mode, slopes) in expected.items():
        zero = acb.zeta_zero(n)
        assert zero.real == arb(1)/2
        results = []
        for (name, t), benchmark in zip((("实际", zero.imag), ("平滑", regge["smooth"](n))), slopes):
            k, best, gap, p, slope, fixed = evaluate(t)
            assert k == mode and abs(slope-arb(benchmark)) < arb("1e-7")
            results.append((slope, fixed))
            print(n, name, "模13动量、T、隙下界、p、基态与齐次形状导数",
                  k, *(x.str(14) for x in (best, gap, p, slope, fixed)))
        assert results[0][0] > 0 and results[1][0] > 0
        assert (results[0][1]*results[1][1] < 0) == (n == 10868)
        assert not (results[0][0]-results[1][0]).contains(0)


if __name__ == "__main__":
    verify()
