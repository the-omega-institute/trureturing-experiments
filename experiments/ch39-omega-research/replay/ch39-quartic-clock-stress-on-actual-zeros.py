"""Fixed quartic flavor kinetic ansatz on 260 designated actual zero ordinates."""

from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
BASE = "74e4e30da23bff786ff160f495e13a66706b6b98"
TRUTH = "ch39-raw-mirror-forward-256-reveal-truth.json"
SOURCE_HASHES = {
    TRUTH: "9e7fa2c3ad93326802a5194d247ce17abb26ebb6ec3195896657e5945cde7bbf",
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-native-five-link-coupled-seven-weight-obstruction.py":
        "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
    "ch39-native-five-link-coupled-seven-weight-obstruction.md":
        "53de0f70bddc53495ad04f3a92fec5326ffb211e5450a0adc300cbe10895af66",
    "ch39-raw-mirror-amplitude-gauge-meetings.md":
        "bf1aaac02f6cadbda2c5f845872f9ec1e0d9b995d214d88420266be659049a0d",
    "ch39-raw-mirror-gauge-density-at-99596.md":
        "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "ch39-4194321-actual-joint-continuation.md":
        "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
    "ch39-first-phase-hit-actual-gauge-observables.md":
        "eaff8fa1a5fdb96a5b7d3378fdefdc79ef662e2dc3b936975fa8de0fff591c16",
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
}
SCALE = 2**40
OUTPUT_SCALE = 10**12
NAMED = (132, 99596, 4194321, 191716669)
BLOCK = range(131073, 131329)
# Older published cuts, in units of 2^-24, for the three larger named inputs.
PUBLIC_HEIGHT_CUTS = {
    99596: 1252427438599,
    4194321: 37524902927578,
    191716669: 1317364515354079,
}
PUBLIC_PHASE_BOXES = {
    99596: ((4243904, 4243907), (12523108, 12523111)),
    4194321: ((4174889, 4174890), (12469298, 12469299)),
}


def outward(value):
    scaled = value * OUTPUT_SCALE
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def hardy_sign(t):
    theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    value = acb(arb(1)/2, t).zeta() * acb(0, theta).exp()
    assert value.imag.contains(0) and not value.real.contains(0)
    return 1 if value.real > 0 else -1


def named_word(n):
    zero = acb.zeta_zero(n)
    assert zero.real == arb(1)/2
    return int((zero.imag*SCALE + arb(1)/2).floor().unique_fmpz())


def verify_word(n, word):
    left, right = (arb(2*word+d)/(2*SCALE) for d in (-1, 1))
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (left, right)]
    signs = [hardy_sign(t) for t in (left, right)]
    assert counts == [n-1, n] and signs[0]*signs[1] == -1
    if n in PUBLIC_HEIGHT_CUTS:
        lower = arb(PUBLIC_HEIGHT_CUTS[n])/2**24
        upper = lower + arb(1)/2**24
        assert lower < left < right < upper
    return left.union(right), counts, signs


def clock_frequencies():
    # Two independent formulas for the positive arc angles.
    chords = (244, 724, 804)
    acos = [(1-arb(d)/1734).acos() for d in chords]
    atan = [(arb(d)/(3468-d)).sqrt().atan()*2 for d in chords]
    assert all(a.overlaps(b) for a, b in zip(acos, atan, strict=True))
    return tuple([(angles[i]-angles[0])/(2*arb.pi()) for i in (1, 2)]
                 for angles in (acos, atan))


def phases(height, frequencies):
    lifts = [s*height for s in frequencies]
    windings = [int(t.floor().unique_fmpz()) for t in lifts]
    raw = [t-k for t, k in zip(lifts, windings, strict=True)]
    assert all(0 < t < 1 for t in raw)
    return raw, windings


def weight(t):
    return 16*(arb.pi()*t).sin()**4


def residual(x, y):
    # The first flavor is exp(-2*pi*i*(x+y)); its weight is even.
    w1, w2, w3 = [weight(t) for t in (-x-y, x, y)]
    k11, k22 = w1+w3, w2+w3
    denominator = k11+5*k22
    assert denominator > 0
    return (k11-5*k22)/denominator


def evaluate(n, word, frequencies):
    height, counts, signs = verify_word(n, word)
    (x, y), windings = phases(height, frequencies[0])
    (xx, yy), check_windings = phases(height, frequencies[1])
    assert windings == check_windings and x.overlaps(xx) and y.overlaps(yy)
    if n in PUBLIC_PHASE_BOXES:
        for angle, (lo, hi) in zip((x, y), PUBLIC_PHASE_BOXES[n], strict=True):
            assert arb(lo)/2**24 < angle < arb(hi)/2**24
    value = residual(x, y)
    # Independently propagate the same raw phases through the cosine formula.
    w1, w2, w3 = [(2-2*(2*arb.pi()*t).cos())**2 for t in (-xx-yy, xx, yy)]
    check = (w1-5*w2-4*w3)/(w1+5*w2+6*w3)
    assert value.overlaps(check)
    assert not value.contains(0)
    return value, {
        "n": n, "height_word_2^-40": word,
        "cut_ticks_2^-41": [2*word-1, 2*word+1],
        "counts": counts, "hardy_z_signs": signs, "windings": windings,
        "x_e12": outward(x), "y_e12": outward(y), "E_e12": outward(value),
    }


def local_density():
    a = arb(1)/6
    x = a+arb(0, arb(1)/1000)
    y = a+arb(0, arb(1)/10000)

    def derivative(t):
        angle = arb.pi()*t
        return 64*arb.pi()*angle.sin()**3*angle.cos()

    wx, wy, wxy = weight(x), weight(y), weight(x+y)
    dx, dy, dxy = derivative(x), derivative(y), derivative(x+y)
    numerator = wxy-5*wx-4*wy
    denominator = wxy+5*wx+6*wy
    assert denominator > 0 and residual(a, a).contains(0)
    ex = (dxy-5*dx)/denominator - numerator*(dxy+5*dx)/denominator**2
    ey = (dxy-4*dy)/denominator - numerator*(dxy+6*dy)/denominator**2
    assert -3 < ex < -1 and -2 < ey < 2
    # From the exact central zero, the two x faces have opposite signs
    # and magnitude >= 1/1000 - 2/10000 > 1/2000.
    assert arb(1)/1000 - arb(2)/10000 > arb(1)/2000
    return {
        "center": ["1/6", "1/6"], "half_widths": ["1/1000", "1/10000"],
        "denominator_e12": outward(denominator),
        "dE_dx_e12": outward(ex), "dE_dy_e12": outward(ey),
        "epsilon_max": "1/2000", "area_lower_bound_per_epsilon": "1/7500",
    }


def summarize(values):
    positives = sum(value > 0 for value in values.values())
    negatives = sum(value < 0 for value in values.values())
    assert positives+negatives == len(values)
    return {"positive": positives, "negative": negatives, "exact_hits": 0,
            "unresolved": 0}


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec, ctx.threads = 192, 1
    for file, expected in SOURCE_HASHES.items():
        assert sha256((ROOT/file).read_bytes()).hexdigest() == expected, file
    truth = json.loads((ROOT/TRUTH).read_text())
    assert truth["format"] == "ch39-raw-mirror-forward-256/truth-v1"
    assert truth["fraction_bits"] == 40
    assert [row[0] for row in truth["rows"]] == list(BLOCK)
    assert sha256(b"".join(row[1].to_bytes(8, "big") for row in truth["rows"])).hexdigest() == (
        "03621f06308b1d79228873f57357091328ecd63a57988095b34c8d5d2ec0afcb")
    words = {n: named_word(n) for n in NAMED}
    words.update((row[0], row[1]) for row in truth["rows"])
    frequencies = clock_frequencies()
    values, rows = {}, []
    for n, word in words.items():
        values[n], row = evaluate(n, word, frequencies)
        rows.append(row)

    block = {n: values[n] for n in BLOCK}
    smallest = min(block, key=lambda n: abs(block[n]).mid())
    minimum = abs(block[smallest])
    # The midpoint only nominates a candidate. Every comparison is strict
    # on the full certified intervals, so no tie is silently broken.
    competitors = {n: abs(v) for n, v in block.items() if n != smallest}
    assert all(minimum < value for value in competitors.values())
    runner_up = min(competitors, key=lambda n: competitors[n].mid())
    assert all(competitors[runner_up] < value
               for n, value in competitors.items() if n != runner_up)
    ordered = sorted(block, key=lambda n: abs(block[n]).mid())
    overlapping_pairs = [[a, b] for a, b in zip(ordered, ordered[1:])
                         if not abs(block[a]) < abs(block[b])]
    result = {
        "model": BASE,  "source_sha256": SOURCE_HASHES,
        "interval_denominator": OUTPUT_SCALE,
        "named_summary": summarize({n: values[n] for n in NAMED}),
        "block_summary": summarize(block),
        "block_abs_overlap_pairs": overlapping_pairs,
        "minimum": {"n": smallest, "E_e12": outward(block[smallest]),
                    "abs_E_e12": outward(minimum), "tie_count": 1,
                    "next_n": runner_up, "next_abs_E_e12": outward(competitors[runner_up])},
        "density": local_density(), "rows": rows,
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
