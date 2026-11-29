"""十九站中心提升的固定实闭路探针，以及两个实际高度的恢复核算。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb

geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
pole = geo["sites"].index((17, 17, 17))
chords = {(i, j): (length, spin) for i, j, length, spin in geo["edges"]
          if pole not in (i, j)}
anchor = (0, 2)
clock_lengths = (724, 804)


def character_values(amplitude, roots):
    return [(amplitude*root).real for root in roots]


def separation(values):
    return min(abs(a-b).lower() for a, b in combinations(values, 2))


def verify():
    assert len(geo["sites"]) == 19 and len(geo["edges"]) == 135
    assert pole == 14 and len(chords) == 117 and chords[anchor][0] == 32
    classes = {length: [edge for edge, (ell, _) in chords.items() if ell == length]
               for length in clock_lengths}
    assert [len(group) for group in classes.values()] == [6, 6]
    pivots = {length: min(group) for length, group in classes.items()}
    shift = chords[anchor][1]**6
    angle = abs(shift.arg())
    assert arb(".24763") < angle < arb.pi()/12
    clocks = {n: geo["phases"](acb.zeta_zero(n).imag) for n in (2346312, 2346344)}

    for d in (1, 2, 3):
        m = 6//d
        roots = [acb(0, 2*arb.pi()*k/m).exp() for k in range(m)]
        bound = 2*(arb.pi()/m).sin()*(angle/2).sin()
        assert bound > arb(".1235")
        # 每个词依次是正向基本三角、可选的反向参考三角、静态三角的绕数。
        fixed_paths = []
        for edge, (length, spin) in chords.items():
            pivot = pivots.get(length)
            if edge == pivot:
                fixed_paths.extend([(edge, None, 0), (edge, None, m)])
                continue
            static = spin if pivot is None else spin/chords[pivot][1]
            plain = separation(character_values(static**d, roots))
            turns = 0 if plain > arb(".1235") else m
            assert separation(character_values(static**d*shift**(turns//m), roots)) > arb(".1235")
            fixed_paths.append((edge, pivot, turns))
        assert len(fixed_paths) == 119

        for n, phases in clocks.items():
            amplitudes = {edge: (spin*phases.get(length, 1))**d
                          for edge, (length, spin) in chords.items()}
            twists = {edge: (7*i+3)%m for i, edge in enumerate(chords)}
            observed = {edge: amp*roots[twists[edge]] for edge, amp in amplitudes.items()}
            digits = {}
            for edge, pivot, turns in fixed_paths:
                amp = amplitudes[edge]*amplitudes[anchor]**turns
                measured = observed[edge]*observed[anchor]**turns
                if pivot is not None:
                    amp /= amplitudes[pivot]
                    measured /= observed[pivot]
                values = character_values(amp, roots)
                if separation(values) <= arb(".1235"):
                    continue
                matches = [k for k, value in enumerate(values) if value.overlaps(measured.real)]
                assert len(matches) == 1
                digits[edge] = matches[0]
            assert digits.keys() == chords.keys()
            recovered = dict(digits)
            for length, group in classes.items():
                pivot = pivots[length]
                for edge in group:
                    if edge != pivot:
                        recovered[edge] = (digits[edge]+digits[pivot])%m
            assert recovered == twists
            print("零点、中心子群阶数、固定路径数、恢复的中心坐标", n, d, len(fixed_paths), len(digits))
        print("两钟全相位的最小分辨间隔下界", d, bound.str(12))


if __name__ == "__main__":
    verify()
