"""以整数和有理数，从已认证的有限零点表恢复 2 至 256 的最小公倍数跳比。"""
from bisect import bisect_right
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import factorial, isqrt, lcm
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
interval = run_path(str(ROOT/"ch39-integer-wilson-prime-bands.py"))
S = 2**48
GRID = 2**20
PERIOD = 4096
HEIGHT = 8000
COUNT = 7830


def atan_inverse(n):
    value = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(18))
    return value, value+Q(1, 37*n**37)


def pi_interval():
    return interval["plus"](interval["times"](16, atan_inverse(5)),
                            interval["times"](-4, atan_inverse(239)))


@cache
def log_bounds(x):
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if Q(2)**k > x:
        k -= 1
    return interval["plus"](interval["times"](k, interval["log_unit"](Q(2))),
                            interval["log_unit"](x/Q(2)**k))


def cosine_table(pi):
    # 一象限上的 20 次 Taylor 多项式。相位、余项和最后取整各不超过 1/S。
    quarter = PERIOD//4
    first = []
    for j in range(quarter+1):
        low, high = interval["times"](Q(2*j, PERIOD), pi)
        x = Q(round(S*(low+high)/2), S)
        assert max(abs(x-low), abs(x-high)) <= Q(1, S)
        assert abs(x)**22/factorial(22) < Q(1, S)
        approx = sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(11))
        first.append(max(-S, min(S, round(S*approx))))
    first[-1] = 0
    half = first + [-x for x in first[-2::-1]]
    return half + half[-2::-1]


def cosine(cycles, table):
    index, fraction = divmod(cycles % S, S//PERIOD)
    return table[index] + (table[index+1]-table[index])*fraction//(S//PERIOD)


def height_codes():
    data = (ROOT/"ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(data).hexdigest() == "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
    shift = 2**60
    codes = []
    for i in range(COUNT+1):
        word = int.from_bytes(data[12*i:12*i+12], "big")
        code = (word+shift//2)//shift
        assert 2*abs(word-code*shift)+1 <= shift
        codes.append(code)
    assert codes[-2]+1 < HEIGHT*GRID < codes[-1]-1
    return codes[:-1]


def recover():
    pi = pi_interval()
    table = cosine_table(pi)
    heights = height_codes()
    weights = [S-cosine(t*S//(HEIGHT*GRID), table) for t in heights]
    # 二阶插值误差、表值和插值舍入；相位取整及高度舍入另计。
    interpolation = (2*pi[1]/PERIOD)**2/8 + Q(4, S)
    weight_error = (interpolation + 2*pi[1]*(Q(1, S)+Q(1, 2*GRID*HEIGHT)))/2
    boundaries = [log_bounds(Q(2*i+1, 2)) for i in range(257)]
    lower_boundaries = [lo for lo, _ in boundaries]
    result = []
    worst = Q(1)
    for n in range(2, 257):
        log_lo, log_hi = log_bounds(Q(n))
        lo, hi = log_lo/(2*pi[1]), log_hi/(2*pi[0])
        freq = round(S*(lo+hi)/2)
        assert max(abs(Q(freq, S)-lo), abs(Q(freq, S)-hi)) <= Q(1, S)
        phase_error = 2*pi[1]*Q(HEIGHT+1, S)+log_hi/(2*GRID)
        unit_error = interpolation + phase_error + weight_error
        total = sum(w*cosine(t*freq//GRID, table) for w, t in zip(weights, heights))
        scaled = Q(-total, 2*S*S)
        root = isqrt(n*S*S)
        scale = (4*pi[0]*root/(HEIGHT*S), 4*pi[1]*(root+1)/(HEIGHT*S))
        lo, hi = interval["times"](scaled, scale)
        error = scale[1]*COUNT*unit_error
        lo, hi = lo-error, hi+error
        candidate = bisect_right(lower_boundaries, lo)
        assert 0 < candidate < len(boundaries)
        margin = min(lo-boundaries[candidate-1][1], boundaries[candidate][0]-hi)
        assert margin > 0, n
        worst = min(worst, margin)
        result.append(candidate)
    return result, worst


if __name__ == "__main__":
    jumps, margin = recover()
    current = 1
    for n, factor in enumerate(jumps, 2):
        target = lcm(current, n)
        assert current*factor == target
        current = target
    assert len(jumps) == 255 and sum(factor>1 for factor in jumps) == 70
    print("整段 255 个跳比一致。对数取整边界的最小余量向下取百万分数",
          margin.numerator*10**6//margin.denominator)
