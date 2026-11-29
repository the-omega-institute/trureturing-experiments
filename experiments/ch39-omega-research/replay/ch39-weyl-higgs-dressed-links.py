"""检验希格斯诱导的 Cayley 输运在五条原链及其幂上的作用。"""

from pathlib import Path
from runpy import run_path

from flint import arb

base = run_path(str(Path(__file__).with_name("ch39-wilson-transverse-chern.py")))


def dressed(real, vector):
    denominator = 1 + real.nonnegative_part()
    y = [v/denominator for v in vector]
    norm2 = sum(v*v for v in y)
    return (1 - norm2)/(1 + norm2), [2*v/(1 + norm2) for v in y]


def distance(a, u, b, v):
    components = [a - b] + [x - y for x, y in zip(u, v)]
    squared = sum(x*x for x in components)
    return squared.nonnegative_part().sqrt()


def scalar_ground_state():
    cosine = (arb(8741547)/12563572).sqrt()
    bisector = ((1 + cosine)/2).sqrt()
    fifth_trace_floor = 2*cosine*cosine - 1
    periodic = 4*bisector*(arb.pi()/10).cos() + fifth_trace_floor - 4
    continuous = 4*bisector + fifth_trace_floor - 4
    actual = sum(word[3] for word in base["words"]) - 4
    assert periodic > arb(".03463809") > arb(1)/64
    assert continuous > arb(".22211846")
    assert actual > arb(".88598019")
    print("基态模长平方和各链半迹的下界（等边周期格、连续动量、第39枚）",
          periodic.lower().str(12), continuous.lower().str(12), actual.lower().str(12))


def aligned_action():
    a, b, _, _, q = (word[3] for word in base["words"])
    cosine_squared = arb(8741547)/12563572
    s, t = 1 - a*a, 1 - b*b
    kinetic_floor = s + t - ((s-t)**2 + 4*s*t*cosine_squared).sqrt()
    noncommuting_top = 5 - kinetic_floor/2
    # 至 51 点时，第五链离散动量的最佳相位是零。
    assert arb.pi()/51 > q.acos()
    # 52 点时两只钟各用第二个正动量；自 53 点用统一的就近取整界。
    phase = 4*arb.pi()/52
    aligned_52 = 1 + 2*((a.acos() - phase).cos() + (b.acos() - phase).cos())
    assert aligned_52 - noncommuting_top > 1 - q
    assert 1 + 4*(arb.pi()/53).cos() - noncommuting_top > 1 - q
    scalar_gap = (1 - q)*(4*a + 4*b + q - 7)
    commutator = (1 - q)/2
    gauge_gap = 8*commutator*(1 + 2*(s + t) - 4*commutator)
    assert arb(".00327376694") < scalar_gap < arb(".00327376695")
    assert arb(".01226181908") < scalar_gap + gauge_gap < arb(".01226181909")
    print("所有等边周期格的锐标量与单位规范联合每胞作用差",
          scalar_gap.str(13), (scalar_gap + gauge_gap).str(13))


def verify():
    words = base["words"]
    for word in words:
        u, a = word[:3], word[3]
        assert a > arb(".96")
        b, v = dressed(a, u)
        assert distance(a, u, b, v) < arb("1e-26")
    for word, (lo, hi) in zip(words[:2], [(".17772927", ".17772928"),
                                           (".01415484", ".01415485")]):
        alpha = word[3].acos()
        axis = [v / alpha.sin() for v in word[:3]]
        for n in range(1, 8):
            phase = n * alpha
            real = phase.cos()
            vector = [v * phase.sin() for v in axis]
            b, w = dressed(real, vector)
            error = distance(real, vector, b, w)
            if n <= 6:
                assert real > 0 and error < arb("1e-26")
            else:
                assert real < 0 and arb(lo) < error < arb(hi)
                print("七次原钟与合并链的算子范数差", error.str(12))
    b, v = dressed(arb(-1), [arb(0)]*3)
    assert b == 1 and all(x == 0 for x in v)
    scalar_ground_state()
    aligned_action()


if __name__ == "__main__":
    verify()
