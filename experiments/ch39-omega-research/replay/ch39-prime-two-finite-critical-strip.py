"""由有限临界线认证和整个临界带的尾界，重放完整对角壳的素数 2 单窗判定。"""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
window = run_path(str(ROOT / "ch39-all-pairs-finite-zero-window.py"))
HEIGHT = window["HEIGHT"]
END = 3 * HEIGHT


def strip_tail():
    sigma = arb(END + 1)
    log_derivative = 1/sigma + 1/(sigma-1) - arb.pi().log()/2 + (sigma/2).digamma()/2
    phase_factor = (arb(2).log()/2).cosh()
    imaginary_sine = (arb(1)/768).sinh()
    # t>D 时用正 Poisson 项控制 t^-2，其余十次以 D 代入；已包含两个半平面。
    comparison = 1 + (1 + arb(1)/END)**2
    remote = (phase_factor * (1 + imaginary_sine**2)**6 * comparison * END
              * log_derivative / (arb(END)/384)**12)

    middle = arb(0)
    previous = window["count_zeros"](HEIGHT)
    for left in range(HEIGHT, END, 50):
        current = window["count_zeros"](left + 50)
        t = arb(left + 25, 25)
        real_sine = min(arb(1), abs((t/384).sin()).upper())
        middle += (2*(current-previous) * phase_factor * (real_sine**2 + imaginary_sine**2)**6
                   / (arb(left)/384)**12)
        previous = current
    assert middle < arb("4.81030e-23") and remote < arb("3.6940e-26")
    return middle.upper(), remote.upper()


def configure(frequencies):
    global worker_frequencies
    ctx.prec = 160
    worker_frequencies = [(arb(f), m) for f, m in frequencies]


def certified_block(block):
    start, count = block
    zeros = acb.zeta_zeros(start, count)
    assert len(zeros) == count and all(z.real == arb(1)/2 for z in zeros)
    assert all(a.imag < b.imag for a, b in zip(zeros, zeros[1:]))
    assert 0 < zeros[0].imag and zeros[-1].imag < HEIGHT
    total = arb(0)
    for zero in zeros:
        t = zero.imag
        total += 2*(t/384).sinc()**12 * sum(m*(f*t).cos() for f, m in worker_frequencies)
    return tuple(x.str(55, more=True) for x in (zeros[0].imag, zeros[-1].imag, total))


def verify(workers):
    ctx.prec = 192
    middle, remote = strip_tail()
    error = (middle + remote).upper()
    assert error < arb("4.8140e-23")
    count = window["count_zeros"](HEIGHT)
    assert count == 72152
    print("中段与远段误差上界", middle.str(15), remote.str(15), flush=True)
    print("临界带尾界、截断高度、截断内正零点计数", error.str(15), HEIGHT, count, flush=True)

    model = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    s_low, s_high = arb(7)/60, arb(19)/160
    B = window["B"]
    assert arb(2).log()-B*arb.pi()/2/s_low > B and arb(2).log()+B < arb(3).log()
    distances = Counter(sum((a-b)**2 for a, b in zip(p, q))
                        for p, q in combinations(model["sites"], 2))
    assert sorted(distances)[:2] == [12, 32] and distances[12] == 3
    angles = [((1-arb(d)/1734).acos(), m) for d, m in sorted(distances.items())]
    assert s_low < angles[0][0] < s_high < angles[1][0]
    rows = [(arb(2).log()-B*theta/s_high, m) for theta, m in angles]
    pairs = sum(distances.values())
    assert pairs == 171
    expected = 3*window["edge_weight"](angles[0][0], s_high)/pairs
    small = (1-arb(4)/675).acos()
    large = (1-arb(36)/5043).acos()
    assert small < s_low < s_high < large and arb(2).sqrt()*arb.pi()/48 < arb(1)/10
    low_small = window["edge_weight"](small, s_low)/comb(1152, 2)
    crowded = window["edge_weight"](arb(1)/10, s_low)/1152
    assert crowded > low_small > arb("1.427e-16")
    margin = error + arb("4.7e-23")
    assert margin < arb("1e-22") < expected-margin
    assert expected+margin < arb("1e-16") < low_small-margin

    shifts = sum(window["nonprime"](f)*m for f, m in rows)/pairs
    fractions = [(f.str(60, more=True), m) for f, m in rows]
    blocks = [(i, min(256, count+1-i)) for i in range(1, count+1, 256)]
    previous = arb(0)
    total = arb(0)
    with ProcessPoolExecutor(workers, initializer=configure, initargs=(fractions,)) as pool:
        for first, last, partial in pool.map(certified_block, blocks):
            assert previous < arb(first)
            previous = arb(last)
            total += arb(partial)

    readout = shifts-total/pairs
    assert abs(readout-expected) < error and readout.rad() < arb("1e-37")
    assert arb("1e-22") < readout < arb("1e-16")
    print("有限正零点逐批验证完成，高窗读数", readout.str(18, more=True), flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    verify(parser.parse_args().workers)
