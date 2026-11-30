"""原壳全部无序点对的两项线性移频读数，含有限零点重放与统一尾界。"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ORDER = 12
HEIGHT = 56000
B = arb(1) / 32  # 精确二进有理数。
PAIR_COUNT = comb(19, 2)


def count_zeros(height):
    return int(arb(height).zeta_nzeros().unique_fmpz())


def tail_bound():
    end = 3 * HEIGHT
    sigma = arb(end) + arb(1) / 2
    log_deriv = 1/sigma + 1/(sigma-1) - arb.pi().log()/2 + (sigma/2).digamma()/2
    bound = 2*end*log_deriv/(end*B/ORDER)**ORDER
    previous = count_zeros(HEIGHT)
    for left in range(HEIGHT, end, 100):
        current = count_zeros(left + 100)
        interval = arb(left + 50, 50)
        sine_max = min(arb(1), abs((interval*B/ORDER).sin()).upper())
        bound += 2*(current-previous)*(sine_max/(left*B/ORDER))**ORDER
        previous = current
    return bound.upper()


def hyperbolic_window(t):
    x = t*B/ORDER
    return (x.sinh()/x)**ORDER


def nonprime(freq):
    total = (freq/2).exp()*hyperbolic_window(arb(1)/2)
    for j in range(192):
        t = arb(5)/2 + 2*j
        total -= (-t*freq).exp()*hyperbolic_window(t)
    t = arb(5)/2 + 2*192
    tail = (-t*(freq-B)).exp()/(1-(-2*(freq-B)).exp())
    return total + arb(0, tail.upper())


def edge_weight(angle, s):
    """只用于支撑之外或第一片多项式内的三个比较角。"""
    x = (ORDER//2)*(1-angle/s)
    if x < 0:
        return arb(0)
    assert 0 < x < 1
    density = x**(ORDER-1) / ((2*B/ORDER)*factorial(ORDER-1))
    return arb(2).log()/arb(2).sqrt()*density


def configure_worker(rows):
    global worker_rows
    ctx.prec = 160
    worker_rows = [[(arb(f), m) for f, m in row] for row in rows]


def zero_block(block):
    start, count = block
    totals = [arb(0), arb(0)]
    for zero in acb.zeta_zeros(start, count):
        t = zero.imag
        assert 0 < t < HEIGHT
        w = 2*(t*B/ORDER).sinc()**ORDER
        for i, row in enumerate(worker_rows):
            pair_sum = sum(m*(f*t).cos() for f, m in row)
            totals[i] += w*pair_sum
    return [v.str(55, more=True) for v in totals]


def verify(workers):
    ctx.prec = 192
    model = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    sites, radius_squared = model["sites"], model["R"]
    distances = Counter(sum((x-y)**2 for x, y in zip(a, b))
                        for a, b in combinations(sites, 2))
    assert len(sites) == 19 and len(distances) == 30 and sum(distances.values()) == PAIR_COUNT
    assert sorted(distances)[:2] == [12, 32] and distances[12] == 3
    angles = [((1-arb(d)/(2*radius_squared)).acos(), m) for d, m in sorted(distances.items())]
    s_low, s_high = arb(7)/60, arb(19)/160
    assert arb(2).log()-B*arb.pi()/2/s_low > B and arb(2).log()+B < arb(3).log()
    assert s_low < angles[0][0] < s_high < angles[1][0]
    rows = [[(arb(2).log()-B*angle/s, m) for angle, m in angles] for s in (s_low, s_high)]
    shifts = [sum(nonprime(f)*m for f, m in row)/PAIR_COUNT for row in rows]
    # 用原壳最小角的两个离散邻值及八分球覆盖证明另外两类的统一间隙。
    small = (1-arb(4)/675).acos()
    large = (1-arb(36)/5043).acos()
    assert small < s_low and s_high < large
    assert arb(2).sqrt()*arb.pi()/48 < arb(1)/10
    low_small = edge_weight(small, s_low)/comb(1152, 2)
    low_crowded = edge_weight(arb(1)/10, s_low)/1152
    assert low_crowded > low_small > arb("1.427e-16")
    expected = [arb(0), 3*edge_weight(angles[0][0], s_high)/PAIR_COUNT]
    error = tail_bound()
    assert error < arb("5.236e-23")
    low_threshold, high_threshold = arb("7e-17"), arb("1.6e-22")
    assert error < low_threshold < low_small-error
    assert error < high_threshold < expected[1]-error
    # 高窗素数权逐角大于等于低窗素数权，原统一小角壳下界也适用。
    margin = error + arb("4.7e-23")
    assert margin < arb("1e-22") < expected[1]-margin
    assert expected[1]+margin < arb("1e-16") < low_small-margin
    count = count_zeros(HEIGHT)
    assert count == 72152
    print("正零点", count, "截止", HEIGHT, "两项统一尾界", error.str(14), flush=True)
    print("小角壳低窗下界", low_small.str(14), low_crowded.str(14),
          "十九点壳高窗素数侧", expected[1].str(16), flush=True)
    blocks = [(start, min(256, count+1-start)) for start in range(1, count+1, 256)]
    portable = [[(f.str(60, more=True), m) for f, m in row] for row in rows]
    sums = [arb(0), arb(0)]
    with ProcessPoolExecutor(workers, initializer=configure_worker, initargs=(portable,)) as pool:
        for block in pool.map(zero_block, blocks):
            for i, value in enumerate(block):
                sums[i] += arb(value)
    readouts = [v-w/PAIR_COUNT for v,w in zip(shifts, sums)]
    for name, finite, prime in zip(("低窗", "高窗"), readouts, expected):
        assert abs(finite-prime) < error and finite.rad() < arb("1e-30")
        print(name, "有限零点读数", finite.str(16), flush=True)
    assert readouts[0] < low_threshold and readouts[1] > high_threshold


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    verify(parser.parse_args().workers)
