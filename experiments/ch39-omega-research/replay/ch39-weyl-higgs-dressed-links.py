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


if __name__ == "__main__":
    verify()
