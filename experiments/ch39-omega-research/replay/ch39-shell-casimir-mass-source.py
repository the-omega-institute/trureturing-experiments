"""由有限阶原壳闭路的有理线性组合产生五个场的带号质量源。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import nmod_mat

paths = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))
# 2 cos(kπ/6) 的坐标，基底为 1,√3。
TRACE = ((2, 0), (0, 1), (1, 0), (0, 0), (-1, 0), (0, -1),
         (-2, 0), (0, -1), (-1, 0), (0, 0), (1, 0), (0, 1))
SOURCE = {1: Fraction(2, 9), 3: Fraction(1, 18), 4: Fraction(-1, 3),
          5: Fraction(2, 9), 6: Fraction(-1, 8)}


def minimum_five_twelfths():
    # 指数 5 要求 c≡−5 mod 12。全局逐边评分先给 L≥100。
    cols = paths["columns"]()
    pairing = paths["pairing"]
    scores = [paths[name] for name in ("GLOBAL", "FACE_ZERO", "FACE_ONE", "OTHER", "OTHER_TWO")]
    assert all(abs(pairing(s, col)) <= 1 for s in scores for col in cols)
    for length, expected in ((100, {(0, 2)}), (101, {(-1, 2), (0, 2), (0, 3), (1, 2)})):
        candidates = set()
        for a in range(-(length // 4), length // 4 + 1):
            for b in range(-length, length + 1):
                x = paths["basis"](a, b, -5)
                if sum(map(abs, x)) <= length and all(abs(pairing(s[:23], x)) <= length for s in scores):
                    candidates.add((a, b))
        assert candidates == expected
        for a, b in candidates:
            target = paths["basis"](a, b, -5) + [0] * 19
            excluded = False
            for score in scores:
                score = score if pairing(score, target) >= 0 else [-v for v in score]
                gap = length - pairing(score, target)
                if gap > 1:
                    continue
                tight = [col for col in cols if pairing(score, col) == 1]
                # 总缺额一恰有一条零分边；缺额零时所有边都在 tight 中。
                extras = [col for col in cols if pairing(score, col) == 0] if gap else [[0] * 42]
                rank = nmod_mat(tight, 2).rank()
                if all(nmod_mat(tight + [[u-v for u, v in zip(target, edge)]], 2).rank() > rank
                       for edge in extras):
                    excluded = True
                    break
            assert excluded


def verify():
    charges = (1, -4, 2, -3, 6)
    dimensions = (6, 3, 3, 2, 1)
    contrast = (3, -1, 1, -1, -2)
    for q, dim, c in zip(charges, dimensions, contrast):
        real = sum(a * (2 - TRACE[(q * k) % 12][0]) for k, a in SOURCE.items())
        radical = -sum(a * TRACE[(q * k) % 12][1] for k, a in SOURCE.items())
        assert radical == 0 and real == Fraction(-c, dim)
        casimir = Fraction(4, 3) if q % 3 else Fraction(0)
        assert real == Fraction(q*q, 18) - Fraction(5, 12) * casimir
    # 低阶循环群的偶函数不能将六个不同目标值分开（包括中性场的零值）。
    def classes(order):
        return {min(q % order, -q % order) for q in (0, *charges)}
    assert all(len(classes(n)) < 6 for n in range(1, 11))
    assert len(classes(11)) == len(classes(12)) == 6
    # 等概率走正反向。下列数是整对方向的总概率；k=0,6 各只有一个方向。
    forward = {1: Fraction(4, 9), 3: Fraction(1, 9), 5: Fraction(4, 9)}
    reference = {0: Fraction(1, 12), 4: Fraction(2, 3), 6: Fraction(1, 4)}
    assert sum(forward.values()) == sum(reference.values()) == 1
    for k in range(1, 7):
        assert forward.get(k, 0) - reference.get(k, 0) == 2 * SOURCE.get(k, 0)
    assert all(TRACE[(6 * k) % 12] == (-2, 0) for k in forward)
    assert all(TRACE[(6 * k) % 12] == (2, 0) for k in reference)
    # 取 v=3/2 的实代数最优核，以下有符号类权以 1,√3 为基。
    alternative = [(Fraction(-1, 3), 0), (Fraction(4, 9), Fraction(1, 4)),
                   (Fraction(-1, 4), 0), (Fraction(1, 9), 0),
                   (Fraction(-5, 12), 0), (Fraction(4, 9), Fraction(-1, 4)), (0, 0)]
    assert Fraction(4, 9)**2 > Fraction(3, 16)
    for q, dim, c in zip(charges, dimensions, contrast):
        real = radical = Fraction(0)
        for k, (u, v) in enumerate(alternative):
            a, b = TRACE[(k*q) % 12]
            real -= (u*a + 3*v*b) * Fraction(1, 2)
            radical -= (u*b + v*a) * Fraction(1, 2)
        assert real == Fraction(-c, dim) and radical == 0
    first = tuple(paths["SHORT"])
    third = tuple(paths["THIRD"])
    prefix, suffix = paths["split_sixty_degree_loops"]()
    sixty = prefix[1] + suffix[1][1:]
    loops = {1: first, 3: sixty + first[1:], 4: third,
             5: third + first[1:], 6: sixty + sixty[1:] + sixty[1:]}
    expected = {1: (3, 1), 3: (0, 1), 4: (-1, 1), 5: (-3, 1), 6: (-1, 0)}
    for k, loop in loops.items():
        assert loop[0] == loop[-1] == paths["POLE"]
        assert paths["path_phase"](loop) == expected[k]
        for station in range(19):
            based = loop if station == paths["POLE"] else (station,) + loop + (station,)
            assert paths["path_phase"](based) == expected[k] and len(based)-1 <= 122
    assert max(map(len, loops.values())) - 1 == 120
    minimum_five_twelfths()
    assert len(loops[5])-1 == 102
    # 共用原闭路的整数长度对偶及标号核：半圈的 c≡6 (mod 12)，故长至少 120。
    score, pairing = paths["GLOBAL"], paths["pairing"]
    assert all(pairing(score, col) <= 1 for col in paths["columns"]())
    unit_vectors = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    assert [pairing(score[:23], paths["basis"](*u)) for u in unit_vectors] == [0, 0, 20]
    print("纯有理质量源", [str(Fraction(-c, d)) for c, d in zip(contrast, dimensions)])
    print("五条极点闭路长度", [len(loops[k])-1 for k in sorted(loops)])


if __name__ == "__main__":
    verify()
