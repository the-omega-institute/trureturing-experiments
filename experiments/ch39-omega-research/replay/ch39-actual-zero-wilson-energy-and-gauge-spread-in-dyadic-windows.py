"""Replay the original certificates and independently enclose the zero-angle spread."""

from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
# Each row records the public commit and the hashes of its note, script and
# published standard output. The file hashes also work outside a Git checkout.
CERTIFICATES = (
    (
        "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test",
        "4a0fd49b801d95db84805d4a145287d4cba1ca04",
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
        "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
        "02335ceeebb74a9325ea695e7c558220087abcfcd8c63a6d1e5172c802d34566",
    ),
    (
        "ch39-fixed-crossing-wilson-vacuum-energy-competitor",
        "dd3e074e209411ea78d3fe8aa7c4527cc207f6a8",
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
        "cb0bbc60712f61389b0b8f211ad877a6c36c71bac1f217d9f2fa10929cf67b44",
        "f615ff60de3e4e14432aeed72fa9964c86c51530d62ddd548b77fc149c4a843f",
    ),
    (
        "ch39-fixed-crossing-wilson-hessian-on-flat-holonomy-torus",
        "c2846db9ef876133ae403d3df9fa9fdcabfc6ab9",
        "65429882ec6faa4517b71b59186138f0e46561d4f76486d0c86bb3139ed6ac46",
        "b9ace567691c065bb28d5283cddabc4341d25004bdc81708d94b86201da85bf9",
        "ad175775f6a0dce0b9385af08810431c3038014399cf13129d25fe812b20cd02",
    ),
    (
        "ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale",
        "f454a4630a07f7b64acc4226d0e6ccaba0e42f7c",
        "00b29d31b7596e9427c1d4fd21dbe6e297ae45d90a11f5140b0252a104c2dda8",
        "7b2aea2dd24045e45417864ec80ef7b72ad4239ad4e004ed67e83986e83a7f25",
        "498ce94223a489c2e89388ab8db91648cd8f2634b901c77772c6d07b995c94f0",
    ),
)
SPECTRUM = "ch39-instantonic-collision-twist-spectrum.py"
FIELD_SOURCE = "ch39-three-chiral-vectorlike-resonance-extension.py"


def verify_file(name, expected):
    actual = sha256((HERE / name).read_bytes()).hexdigest()
    assert actual == expected, (name, actual, expected)


def replay_certificates():
    for stem, commit, note_hash, script_hash, output_hash in CERTIFICATES:
        verify_file(stem + ".md", note_hash)
        verify_file(stem + ".py", script_hash)
        stdout, stderr = StringIO(), StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            run_path(str(HERE / (stem + ".py")))["main"]()
        actual = sha256(stdout.getvalue().encode("utf-8")).hexdigest()
        assert not stderr.getvalue(), (stem, stderr.getvalue())
        assert actual == output_hash, (stem, actual, stdout.getvalue())
        print(f"{commit} {stem}: source and replay verified, stdout SHA-256 {actual}")


def check_gauge_spread():
    from flint import arb, ctx

    ctx.prec = 256
    ctx.threads = 1

    verify_file(SPECTRUM, "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739")
    verify_file(FIELD_SOURCE, "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7")
    original_fields = run_path(str(HERE / SPECTRUM))["source_fields"]()
    fields = tuple((name, charge) for name, charge, _ in original_fields if charge)
    assert fields == (("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6))

    dimensions = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
    odd = [Fraction(0)] * 3
    even = [Fraction(0)] * 3
    for (_, charge), (color, weak) in zip(fields, dimensions, strict=True):
        indices = (
            Fraction(color * weak * charge**2, 60),
            Fraction(color, 2) if weak == 2 else 0,
            Fraction(weak, 2) if color == 3 else 0,
        )
        group = odd if charge % 2 else even
        for i, index in enumerate(indices):
            group[i] += Fraction(4, 3) * index

    assert tuple(odd) == (Fraction(8, 15), Fraction(8, 3), Fraction(4, 3))
    assert tuple(even) == (Fraction(32, 15), 0, Fraction(4, 3))
    assert tuple(a + b for a, b in zip(odd, even, strict=True)) == (Fraction(8, 3),) * 3
    spread_factor = max(odd) - min(odd)
    assert spread_factor == Fraction(32, 15)

    def ball(value):
        rational = Fraction(value)
        return arb(rational.numerator) / rational.denominator

    def enclose(label, value, lower, upper):
        assert ball(lower) < value < ball(upper), (label, value)
        print(f"{label} in ({lower}, {upper})")

    two_pi = 2 * arb.pi()
    inverse = tuple(2 * two_pi / ball(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    beta = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    beta12, beta23 = beta[0] - beta[1], beta[1] - beta[2]
    odd12, odd23 = odd[0] - odd[1], odd[1] - odd[2]
    projection = beta23 * odd12 - beta12 * odd23
    assert projection == Fraction(-268, 15)
    inverse12, inverse23 = inverse[0] - inverse[1], inverse[1] - inverse[2]
    projected_inverse = ball(beta23) * inverse12 - ball(beta12) * inverse23
    required = two_pi * projected_inverse / ball(projection)
    log_scale = (two_pi * inverse23 - ball(odd23) * required) / ball(beta23)
    print("B_odd =", tuple(map(str, odd)))
    print("B_even =", tuple(map(str, even)))
    print("B_total = ('8/3', '8/3', '8/3')")
    enclose("W_star", required, "14.27147026", "14.27147028")
    enclose("mu_star [GeV]", 1000 * log_scale.exp(), "669943233730000", "669943233750000")

    sm_inverse = tuple(value - ball(slope) * log_scale / two_pi
                       for value, slope in zip(inverse, beta, strict=True))
    assert sm_inverse[0] < sm_inverse[2] < sm_inverse[1]
    from_weights = ball(spread_factor) * required / two_pi
    from_couplings = sm_inverse[1] - sm_inverse[0]
    assert from_weights.overlaps(from_couplings)
    for label, spread in (("Delta_0 from weights", from_weights),
                          ("Delta_0 from SM running", from_couplings)):
        enclose(label, spread, "4.84560008372453978", "4.84560008372453980")


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions (omit -O and PYTHONOPTIMIZE)")
    replay_certificates()
    check_gauge_spread()


if __name__ == "__main__":
    main()
