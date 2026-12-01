"""从 24 位黎曼零点纵坐标封存 64 个接收区间，再从整数最小公倍数单独计分。"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
HEIGHTS_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
HEIGHT, COUNT, BITS, ORDER = 46080, 57940, 24, 24
FIRST, LAST, SCALE = 257, 320, 10**12
D_DENOM = 640 * ORDER


def height_codes():
    raw = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert len(raw) == 72152 * 12 and sha256(raw).hexdigest() == HEIGHTS_SHA
    assert arb(HEIGHT).zeta_nzeros().unique_fmpz() == COUNT
    all_codes = [int.from_bytes(raw[i:i + 12], "big") for i in range(0, len(raw), 12)]
    assert all(a < b for a, b in zip(all_codes, all_codes[1:]))
    assert 2 * all_codes[COUNT - 1] + 1 < HEIGHT * 2**81 < 2 * all_codes[COUNT] - 1
    # 整个 80 位半码区间必须落在同一 24 位取整格内。
    ratio = 1 << (80 - BITS)
    rounded = []
    for code in all_codes[:COUNT]:
        tick = (code + ratio // 2) // ratio
        assert 2 * abs(tick * ratio - code) + 1 < ratio
        rounded.append(tick)
    return rounded


def central_density():
    half = ORDER // 2
    numerator = sum((-1)**j * comb(ORDER, j) * (half - j)**(ORDER - 1)
                    for j in range(half))
    return Fraction(D_DENOM * numerator, 2 * factorial(ORDER - 1))


def correction(u, d, bandwidth):
    def hyper(y):
        return ((d * y).sinh() / (d * y))**ORDER

    half = arb(1) / 2
    total = (u / 2).exp() * hyper(half)
    for j in range(3):
        r = arb(5) / 2 + 2 * j
        total -= (-r * u).exp() * hyper(r)
    tail = (-(arb(17) / 2) * (u - bandwidth)).exp() / (1 - (-2 * (u - bandwidth)).exp())
    return total + arb(0, tail.upper())


def lower_ticks(value):
    return int((value * SCALE).lower().floor().unique_fmpz())


def upper_ticks(value):
    return int((value * SCALE).upper().ceil().unique_fmpz())


def seal():
    ctx.prec, ctx.threads = 160, 1
    d, bandwidth = arb(1) / D_DENOM, arb(1) / 640
    density_q = central_density()
    density = arb(density_q.numerator) / density_q.denominator
    codes = height_codes()
    heights = [arb(code) / 2**BITS for code in codes]
    weights = [2 * (d * t).sinc()**ORDER for t in heights]
    mass = 2 + arb.const_euler() - (4 * arb.pi()).log()
    assert 0 < mass < arb(1) / 20 and HEIGHT == 3 * D_DENOM
    strip_bound = (HEIGHT**2 + 1) * (d / 2).cosh()**ORDER / (20 * 3**ORDER)
    rows = []
    for n in range(FIRST, LAST + 1):
        u = arb(n).log()
        normal = arb(n).sqrt() / density
        spectral = correction(u, d, bandwidth) - sum(w * (t * u).cos() for w, t in zip(weights, heights))
        quant = normal * COUNT * (u + bandwidth) / 2**BITS
        tail = (n + 1) * strip_bound / (2 * density)
        log_reading = normal * spectral + arb(0, (quant + tail).upper())
        value = log_reading.exp()
        q = (value + arb(1) / 2).floor().unique_fmpz()
        assert q is not None and q > 0, (n, value)
        q = int(q)
        lo, hi = lower_ticks(value), upper_ticks(value)
        margin = min(lo - (2 * q - 1) * (SCALE // 2), (2 * q + 1) * (SCALE // 2) - hi)
        log_margin = min(lower_ticks(log_reading - (arb(q) - arb(1) / 2).log()),
                         lower_ticks((arb(q) + arb(1) / 2).log() - log_reading))
        assert min(margin, log_margin) > 0
        rows.append([n, q, lo, hi, margin, log_margin])
    worst_quant = arb(LAST).sqrt() / density * COUNT * (arb(LAST).log() + bandwidth) / 2**BITS
    worst_tail = (LAST + 1) * strip_bound / (2 * density)
    data = dict(height=HEIGHT, count=COUNT, bits=BITS, order=ORDER, bandwidth="1/640",
                scale=SCALE, density=[density_q.numerator, density_q.denominator],
                input_u96be_sha256=HEIGHTS_SHA,
                rounded_u64be_sha256=sha256(b"".join(q.to_bytes(8, "big") for q in codes)).hexdigest(),
                quant_bound_e12=upper_ticks(worst_quant), strip_tail_bound_e12=upper_ticks(worst_tail),
                columns=["n", "q", "value_lo_e12", "value_hi_e12", "margin_e12", "log_margin_e12"],
                rows=rows)
    print(json.dumps(data, sort_keys=True, separators=(",", ":")))


def score(path):
    from math import lcm

    raw = path.read_bytes()
    data = json.loads(raw)
    rows = data["rows"]
    assert [r[0] for r in rows] == list(range(FIRST, LAST + 1)) and data["scale"] == SCALE
    assert data["input_u96be_sha256"] == HEIGHTS_SHA
    running, expected = 1, []
    for n in range(1, LAST + 1):
        updated = lcm(running, n)
        if n >= FIRST:
            expected.append(updated // running)
        running = updated
    for (n, q, lo, hi, margin, log_margin), truth in zip(rows, expected, strict=True):
        assert lo <= hi and q == truth, (n, q, truth)
        assert margin == min(lo - (2*q - 1)*(SCALE//2), (2*q + 1)*(SCALE//2) - hi)
        assert margin > 0 and log_margin > 0
    print(json.dumps(dict(matches=len(rows), jumps=[[r[0], r[1]] for r in rows if r[1] != 1],
                          min_margin_e12=min(r[4] for r in rows),
                          min_log_margin_e12=min(r[5] for r in rows),
                          seal_sha256=sha256(raw).hexdigest()), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请在启用 assert 的 Python 中运行")
    parser = ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--seal", action="store_true")
    choice.add_argument("--score", type=Path, metavar="SEALED_JSON")
    args = parser.parse_args()
    if args.seal:
        seal()
    else:
        score(args.score)
