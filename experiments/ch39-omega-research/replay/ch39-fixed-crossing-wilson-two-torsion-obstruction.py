"""复算五步环面全部二阶平移的势差下界。"""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import subprocess
import sys

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCE = "ch39-fixed-crossing-wilson-vacuum-energy-competitor"
SOURCE_HASHES = {
    ".md": "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    ".py": "cb0bbc60712f61389b0b8f211ad877a6c36c71bac1f217d9f2fa10929cf67b44",
}


def check_source(directory):
    for suffix, digest in SOURCE_HASHES.items():
        if sha256((directory / (SOURCE + suffix)).read_bytes()).hexdigest() != digest:
            raise ValueError(f"source digest mismatch: {SOURCE}{suffix}")
    replay = subprocess.run(
        [sys.executable, "-B", str(directory / (SOURCE + ".py"))],
        cwd=directory, check=True, capture_output=True,
    )
    expected = "f615ff60de3e4e14432aeed72fa9964c86c51530d62ddd548b77fc149c4a843f"
    if sha256(replay.stdout).hexdigest() != expected:
        raise ValueError("source replay output differs from its published certificate")


def check_characters():
    # A fifth step closes the cycle, so its parity equals the XOR of the first four.
    characters = {word for word in range(32) if word.bit_count() % 2 == 0}
    edges = {(1 << i) ^ (1 << ((i + 1) % 5)) for i in range(5)}
    sums = {x ^ y for x, y in combinations(edges, 2)}
    assert len(edges) == 5 and len(sums) == 10 and {0} | edges | sums == characters
    # Quotient winding lattice: choose representatives (w1,w2,w3,w4,0) modulo 2.
    for word in characters - {0}:
        terms = (word,) if word in edges else next(
            (x, y) for x, y in combinations(edges, 2) if x ^ y == word
        )
        for winding in range(16):
            odd = (winding & word).bit_count() % 2
            odd_hits = sum((winding & edge).bit_count() % 2 for edge in terms)
            assert odd <= odd_hits
    weights = [word.bit_count() for word in characters - {0}]
    assert weights.count(2) == 10 and weights.count(4) == 5


def check_energy():
    ctx.prec = 160
    # Both signs of one shortest primitive winding, with q_*=4/5.
    q = arb(4) / 5
    pair = 96 / (arb(5).sqrt() * arb.pi()**8 * q**4)
    assert 4 * pair > arb("0.04418626") > arb("0.03933577")
    flat_lower = Fraction("0.03933577")
    loss_upper = 2 * Fraction("0.00007023")
    assert flat_lower - loss_upper == Fraction("0.03919531")
    assert Fraction(31, 32) * flat_lower - loss_upper == Fraction("0.0379660671875")
    print("nonzero two-torsion shifts: 10 of weight 2, 5 of weight 4")
    print("fermion gap / M_KK^4 > 0.03919531")
    print("with one periodic nonnegative-mass complex Higgs doublet: > 0.0379660671875")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    check_source(HERE)
    check_characters()
    check_energy()
