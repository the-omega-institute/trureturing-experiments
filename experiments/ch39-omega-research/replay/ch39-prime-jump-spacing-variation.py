"""用有限有理界从第317通道的读数限制零点间距的加权偏差。"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json


ROOT = Path(__file__).resolve().parent
N = 317
LEFT, RIGHT = Q(3, 4), Q(4, 5)
SCALE = 10**12


def fixed_source(name, expected):
    path = ROOT / name
    assert sha256(path.read_bytes()).hexdigest() == expected
    return run_path(str(path))


def outward(value, error):
    return [((value-error)*SCALE).__floor__(), ((value+error)*SCALE).__ceil__()]


def main():
    receiver = fixed_source("ch39-rational-lcm-257-320.py",
                            "dad8b40eaecab59279a86a9483ac98b44be87c233e5e9d9cb4ad6b5a84fab9d8")
    for name, expected in receiver["PINS"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == expected
    trig = run_path(str(ROOT/"ch39-rational-lcm-jump-receiver.py"))
    grid, unit = receiver["GRID"], receiver["S"]
    codes = receiver["rounded_heights"]()
    weights = receiver["weights"](codes)
    log_lo, log_hi = trig["log_bounds"](Q(N))
    pi_lo, pi_hi = trig["pi_interval"]()
    assert pi_hi < LEFT*log_lo and RIGHT*log_hi < 3*pi_lo/2
    turns_lo, turns_hi = log_lo/(2*pi_hi), log_hi/(2*pi_lo)
    freq = round(unit*(turns_lo+turns_hi)/2)
    assert max(abs(Q(freq,unit)-x) for x in (turns_lo, turns_hi)) <= Q(1,unit)
    table = trig["cosine_table"]((pi_lo, pi_hi))
    total = sum(w*trig["cosine"](c*freq//grid, table) for c,w in zip(codes, weights))
    real_sum = Q(total, unit**2)
    cos_error = ((2*pi_hi/trig["PERIOD"])**2/8 + Q(4,unit)
                 + 2*pi_hi*Q(receiver["HEIGHT"]+1,unit) + log_hi/(2*grid))
    weight_error = Q(601, unit) + receiver["WIDTH"]/(2*grid)
    sum_error = len(codes)*(weight_error + cos_error)
    assert real_sum + sum_error < 0
    # sqrt(2) > 1414213562373 / 10^12 by integer squaring.
    chord = Q(1414213562373, SCALE)
    assert chord**2 < 2
    forced = (chord*(-real_sum-sum_error)-2)/log_hi

    gaps = [b-a for a,b in zip(codes, codes[1:])]
    weighted = sorted(zip(gaps, weights[:-1]))
    half = (sum(weights[:-1])+1)//2
    partial = 0
    for gap, weight in weighted:
        partial += weight
        if partial >= half:
            median = min(max(Q(gap,grid), LEFT), RIGHT)
            break
    num, den = median.as_integer_ratio()
    value = Q(sum(w*abs(g*den-num*grid) for g,w in weighted), unit*grid*den)
    slack_ticks = sum(max(abs(g-(LEFT*grid).__floor__()), abs(g-(RIGHT*grid).__ceil__())) for g in gaps)
    minimum_error = Q(len(gaps),grid) + weight_error*slack_ticks/grid
    assert value-minimum_error >= forced > 0
    print(json.dumps(dict(channel=N, count=len(codes), scale=SCALE,
                          real_part_e12=outward(real_sum, sum_error),
                          necessary_weighted_deviation_lower_e12=(forced*SCALE).__floor__(),
                          measured_minimum_e12=outward(value, minimum_error),
                          rounded_input_minimizer=[num,den]),
                     sort_keys=True,separators=(",", ":")))


if __name__ == "__main__":
    main()
