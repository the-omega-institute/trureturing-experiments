"""用原四步环的五个混合实迹测量六个色频率的正负占据差。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat, nmod_mat

sharp = run_path(str(Path(__file__).with_name("ch39-weyl-sharp-physical-ranges.py")))
SUPPORT = (1, 2, 3, 4, 6, 7)
WINDINGS = (6, 12, 14, 17, 18)


def harmonics(windings):
    cosines = [fmpq(1), fmpq(299, 301)]
    for _ in range(2, max(windings)*(4+max(SUPPORT))+1):
        cosines.append(2*cosines[1]*cosines[-1]-cosines[-2])
    return cosines


def colored(c, n, k):
    return 2*c[abs(n*(1+k))]+c[abs(n*(-4-k))]+c[abs(n*(2-k))]


def transfer(windings):
    # 一代、未除维数的实迹。无色的轻子在共轭差中消去。
    c = harmonics(windings)
    return fmpq_mat([list(SUPPORT)]+[
        [(colored(c, n, k)-colored(c, n, -k))/2 for k in SUPPORT] for n in windings
    ])


def joint_readings(oriented):
    c = harmonics(WINDINGS)
    fixed = [[sum(abs(k) == j for k in r) for r in oriented] for j in SUPPORT]
    chars = {n: [2*c[3*n]+c[6*n]+sum(colored(c, n, k) for k in r) for r in oriented]
             for n in WINDINGS}
    pairs = ((6, 17), (6, 18), (14, 17), (14, 18), (18, 18))
    joint = [[a*b for a, b in zip(chars[n], chars[m])] for n, m in pairs]
    # 以同一制备抽样产生两个读数，先相乘再取平均。
    system = fmpq_mat(fixed+list(chars.values())+joint)
    prime = 1009
    def residue(x):
        return int(x.numerator)*pow(int(x.denominator), -1, prime) % prime
    reduced = nmod_mat([[residue(system[i, j]) for j in range(16)] for i in range(16)], prime)
    assert int(reduced.det()) == 358
    print("十次期望和六个绝对占据的系数行列式模", prime, int(reduced.det()))


def verify():
    ctx.prec = 320
    rows, vertices = sharp["admissible_vertices"]()
    # 四个顶点的平均值对八类都严格为正，可在对称制备附近独立扰动共轭比例。
    masses = [sum(v[i] for v in vertices)/len(vertices) for i in range(len(rows))]
    signed = fmpq_mat([[r.count(k)-r.count(-k) for k in SUPPORT] for r in rows])
    assert min(masses) > 0 and signed.rank() == 5
    assert not any((signed*fmpq_mat([[k] for k in SUPPORT])).entries())
    for windings, low, high in ((range(1, 6), 413509681, 413509683),
                                (WINDINGS, fmpq(1762933, 1000000), fmpq(1762934, 1000000))):
        matrix = transfer(windings)
        inverse = matrix.inv()
        gain = max(sum(abs(inverse[i, j]) for j in range(1, 6)) for i in range(6))
        assert low < gain < high
        print("绕数与有号占据最大误差放大率", tuple(windings), arb(gain).str(14))

    # 对每个谱型比较它和共轭的实迹半差；八行只用五行决定一个线性读数。
    full = signed*transfer(WINDINGS).transpose()
    measured = fmpq_mat([[full[i, j] for j in range(1, 6)] for i in range(len(rows))])
    for basis in combinations(range(len(rows)), 5):
        sub = fmpq_mat([[measured[i, j] for j in range(5)] for i in basis])
        if sub.det():
            break
    assert sub.det()
    profiles = [(r,) for r in rows]+[(tuple(-k for k in r),) for r in rows]
    joint_readings([p[0] for p in profiles])
    adjacent = sharp["adjacent"]
    numbers = tuple(n-1 for n in adjacent["three"]["NUMBERS"])
    raw = adjacent["forward"](numbers, profiles)
    for spec in (0, 1):
        em = [hyper[spec]+weak[spec] for _, hyper, weak in raw]
        delta = [(em[i]-em[i+len(rows)])/2 for i in range(len(rows))]
        beta = arb_mat(sub.inv())*arb_mat([[delta[i]] for i in basis])
        predicted = arb_mat(measured)*beta
        assert all((predicted[i, 0]-delta[i]).contains(0) for i in range(len(rows)))
        assert all(not beta[i, 0].contains(0) for i in range(5))
        gain = sum(abs(beta[i, 0]) for i in range(5))
        center = sum(arb(m)*(em[i]+em[i+len(rows)])/2 for i, m in enumerate(masses))
        assert center < 0 and gain > 0 and gain.rad() < arb("1e-12")
        print("左邻电磁、谱序、对称中心值、实迹误差放大率与中心保号误差",
              spec, center.str(13), gain.str(13), (abs(center)/gain).str(13))
        print("按绕数顺序的电磁系数", [beta[i, 0].str(11) for i in range(5)])


if __name__ == "__main__":
    verify()
