"""用有限整数和有理数核验第257至320项最小公倍数跳比。"""
from bisect import bisect_right
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, factorial, isqrt, lcm
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
COUNT, HEIGHT = 57940, 46080
GRID, S = 2**24, 2**48
ORDER, WIDTH = 24, Q(1, 640)
D_INV = 15360
PINS = {
    "ch39-prime-two-zero-heights.u96be": "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef",
    "ch39-rational-lcm-jump-receiver.py": "f41b528a86281ee1d16f563444db546262d09fc8c46fc1ecc88298dec9389de6",
    "ch39-integer-wilson-prime-bands.py": "4339a70bf667fc38eca20bacc4a81aea019161fd7ed4a63798410070c6b63708",
}


def rounded_heights():
    data = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    words = [int.from_bytes(data[i:i + 12], "big") for i in range(0, 12*(COUNT+1), 12)]
    assert len(words) == COUNT+1 and all(a < b for a, b in zip(words, words[1:]))
    cell = (1 << 80) // GRID
    rounded = [(value + cell//2)//cell for value in words]
    assert all(2*abs(value-mid*cell)+1 <= cell for value, mid in zip(words, rounded))
    assert rounded[-2]+1 < HEIGHT*GRID < rounded[-1]-1
    return rounded[:-1]


def weights(codes):
    # sinc(x) on [0,3] through x^24/25!. Each fixed-point term errs by <2 ticks.
    assert HEIGHT == 3*D_INV and S*3**26 < factorial(27)
    den2 = (GRID*D_INV)**2
    values = []
    for t in codes:
        t2 = t*t
        term = total = S
        for k in range(1, 13):
            term = term*t2 // (den2*(2*k)*(2*k+1))
            total += (-1)**k * term
        clipped = max(0, min(S, total))
        values.append(clipped**ORDER // S**(ORDER-1))
    return values


def decode():
    for name, expected in PINS.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == expected
    methods = run_path(str(ROOT/"ch39-rational-lcm-jump-receiver.py"))
    assert methods["S"] == S
    pi = methods["pi_interval"]()
    table = methods["cosine_table"](pi)
    cosine = methods["cosine"]
    periods = methods["PERIOD"]
    log_bounds = methods["log_bounds"]
    codes = rounded_heights()
    amplitudes = weights(codes)
    density = Q(D_INV*sum((-1)**j * comb(ORDER, j) * (ORDER//2-j)**(ORDER-1)
                          for j in range(ORDER//2)), 2*factorial(ORDER-1))
    boundaries = [log_bounds(Q(2*j+1, 2)) for j in range(322)]
    left_bounds = [lo for lo, _ in boundaries]

    # 检查连接第一个、最后一个真实高度的等距谱也属于对照斜率窗。
    step = Q(1, GRID*(COUNT-1))
    mean_spacing = (codes[-1]-codes[0])*step
    assert Q(3, 4) < mean_spacing-step and mean_spacing+step < Q(4, 5)
    assert pi[1] < Q(3, 4)*log_bounds(Q(257))[0]
    assert Q(4, 5)*log_bounds(Q(320))[1] < 3*pi[0]/2

    # Rounding of all heights is independent, with |W'| <= WIDTH.
    weight_error = Q(ORDER*25+1, S) + WIDTH/(2*GRID)
    interpolation = (2*pi[1]/periods)**2/8 + Q(4, S)
    # Two-sided RH tail from the published xi reciprocal-square sum.
    tail = Q(2*HEIGHT**2, 3**ORDER)
    decisions = []
    margins = []
    affine_bounds = []
    for n in range(257, 321):
        log_lo, log_hi = log_bounds(Q(n))
        freq_lo, freq_hi = log_lo/(2*pi[1]), log_hi/(2*pi[0])
        freq = round(S*(freq_lo+freq_hi)/2)
        assert max(abs(Q(freq, S)-v) for v in (freq_lo, freq_hi)) <= Q(1, S)
        cos_error = interpolation + 2*pi[1]*Q(HEIGHT+1, S) + log_hi/(2*GRID)
        sum_ticks = sum(w*cosine(t*freq//GRID, table) for t, w in zip(codes, amplitudes))
        value = Q(-2*sum_ticks, S*S)
        sq = isqrt(n*S*S)
        sqrt_lo, sqrt_hi = Q(sq, S), Q(sq+1, S)
        lo, hi = sorted((value*sqrt_lo, value*sqrt_hi))
        err = sqrt_hi*(2*COUNT*(cos_error+weight_error) + tail)
        # W(i/2) lies in [1,cosh(B/2)]; the normalized archimedean sum
        # before division by density is at most 6/(n^2-4), since exp(B)<2.
        lo = (lo+n-Q(6, n*n-4)-err)/density
        hi = (hi+Q(n)/(1-(WIDTH/2)**2)+err)/density
        # 整个仿射族的带权相位和由 Abel 求和限制在 [-3/2,3/2]。
        # 下式额外放宽到同一有限实现、独立舍入和同一数值尾裕量。
        affine_lo = (n-Q(6, n*n-4)-3*sqrt_hi-err)/density
        affine_hi = (Q(n)/(1-(WIDTH/2)**2)+3*sqrt_hi+err)/density
        assert boundaries[0][1] < affine_lo and affine_hi < boundaries[1][0]
        affine_bounds.append((affine_lo, affine_hi))
        candidate = bisect_right(left_bounds, lo)
        assert 0 < candidate < len(boundaries), n
        guard = min(lo-boundaries[candidate-1][1], boundaries[candidate][0]-hi)
        assert guard > 0, n
        decisions.append(candidate)
        margins.append(guard)
    # All 64 receivers have been decoded before computing the integer comparison.
    return decisions, margins, min(b[0] for b in affine_bounds), max(b[1] for b in affine_bounds)


if __name__ == "__main__":
    jumps, margins, affine_lo, affine_hi = decode()
    seal = sha256(json.dumps(jumps, separators=(",", ":")).encode("ascii")).hexdigest()
    print(json.dumps(dict(jumps=jumps, sha256=seal), separators=(",", ":")), flush=True)
    previous = lcm(*range(1, 257))
    for n, recovered in enumerate(jumps, 257):
        current = lcm(previous, n)
        assert current == previous*recovered
        previous = current
    bound = min(margins)
    print(json.dumps(dict(verified=len(jumps), minimum_channel=257+margins.index(bound),
                          strict_guard_e12=(bound*10**12).__floor__(),
                          affine_log_enclosure_e12=[(affine_lo*10**12).__floor__(),
                                                    (affine_hi*10**12).__ceil__()],
                          affine_all_one=True,
                          nontrivial=sum(jump != 1 for jump in jumps)),
                     separators=(",", ":")))
