"""Arb-to-dyadic input for the original shell at positive zeta zero #2852211511."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import ModuleType

from flint import __FLINT_VERSION__, __version__, arb, ctx

PIN = "3837bd7401d3c9c4262b35a31ae67034f001dae8"
MODEL = "ch39-native-local-top-overlap.py"
MODEL_SHA = "4df735861e49197403db04f0f6a52c785a52c5b61bbdafbfffd8541b00e57a07"
BITS = 112


def model(base):
    path = base / MODEL
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == MODEL_SHA
    original = ModuleType("original")
    original.__file__ = str(path)
    exec(compile(raw, str(path), "exec"), original.__dict__)
    original.ARITHMETIC = base / original.ARITHMETIC.name
    original.TARGET = base / original.TARGET.name
    return original


def dyadic(value):
    mantissa, exponent = map(int, value.man_exp())
    return Fraction(mantissa) * Fraction(2)**exponent


def ticks(ball):
    lo = dyadic(ball.lower()) * (1 << BITS)
    hi = dyadic(ball.upper()) * (1 << BITS)
    lower = lo.numerator // lo.denominator
    upper = -((-hi.numerator) // hi.denominator)
    assert arb(lower) * arb(2)**-BITS <= ball.lower()
    assert ball.upper() <= arb(upper) * arb(2)**-BITS
    return [lower, upper]


def enclose(base):
    assert __debug__, "Run with assertions enabled."
    assert (__version__, __FLINT_VERSION__) == ("0.9.0", "3.6.0")
    ctx.prec = 512
    original = model(base)
    height, _, _, proof = original.arithmetic()
    original.target_band()
    sites, edges = original.graph(height)
    delta = (arb(23)/25)*arb(2)**-20/(height**2+arb(1)/4+30+arb(2)/15)
    return (json.dumps({
        "model_commit": PIN,
        "model_sha256": MODEL_SHA,
        "ordinal": original.ORDINAL,
        "height_dyadics": proof["height_dyadics"],
        "outer_height_endpoints": ["1001884150.15625", "1001884150.1875"],
        "strip_counts": proof["strip_counts"],
        "inner_hardy_signs": proof["inner_hardy_signs"],
        "reference_top": ["0.862106278470", "0.862106278474"],
        "denominator_bits": BITS,
        "sites": sites,
        "charges": {
            str(q): [
                [[*ticks(m[i, j].real), *ticks(m[i, j].imag)] for j in range(i, 19)]
                for i in range(19)
            ]
            for q in (1, -4)
            for m in [original.laplacian(edges, q, delta)]
        },
    }, indent=2) + "\n").encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.stdout.buffer.write(enclose(Path(__file__).resolve().parent))
