"""Replay the signed locking determinant scale force on the round four-sphere."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, arb, ctx
from sympy import Poly, expand, fraction, symbols

REPOSITORY = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
ROOT = "experiments/ch39-omega-research"
PIN = "8a5804de60e7dc26277c3913c9654073b1be9847"
SOURCE_PATH = f"{ROOT}/standalone/ch39-locking-gravity-supertrace/replay.py"
SOURCE_HASH = "524f415fde236f9973337ce1032ff84154dcc0fd79b9deb2489d1bce1dca26ff"
MASS_CAP = Fraction(1, 8_000_000)


def read_pin(commit, path):
    with urlopen(f"{REPOSITORY}/{commit}/{path}", timeout=25) as source:
        return source.read()


def load_source(directory, offline):
    source = directory / "locking-replay.py"
    if not offline:
        source.write_bytes(read_pin(PIN, SOURCE_PATH))
    if sha256(source.read_bytes()).hexdigest() != SOURCE_HASH:
        raise ValueError("The locking spectrum replay differs from the pinned source")
    baseline = run_path(str(source))
    if not offline:
        for name in baseline["SOURCES"]:
            file_name = f"ch39-{name}.py"
            data = read_pin(baseline["PINS"][0], f"{ROOT}/replay/{file_name}")
            (directory / file_name).write_bytes(data)
    baseline["verify_inputs"](directory, offline=True)
    baseline["verify"](directory)
    return baseline


def modes(n):
    """Positive modes only. Multiplicities of Dirac squares include both signs."""
    return {
        "scalar": (n * (n + 3), (n + 1) * (n + 2) * (2 * n + 3) // 6),
        "coexact": ((n + 1) * (n + 2), n * (n + 3) * (2 * n + 3) // 2),
        "Dirac": ((n + 1) ** 2, 4 * n * (n + 1) * (n + 2) // 3),
    }


def verify_comparison():
    r = MASS_CAP
    n, k, d = symbols("n k d")
    scalar = (n + 1) * (n + 2) * (2 * n + 3) / 6
    coexact = n * (n + 3) * (2 * n + 3) / 2
    spin = 4 * n * (n + 1) * (n + 2) / 3
    comparison = 3 * (120 * coexact + 280 * scalar).subs(n, k - 2)
    comparison -= 3 * 63 * spin.subs(n, k - 1)
    assert Poly(expand(comparison.subs(k, d + 4)), d).all_coeffs() == [
        388, 3696, 10796, 9240,
    ]
    assert 101 * 5 > 63 * 8
    assert 179 * 5 + 120 * 10 > 63 * 32
    assert 12 + 111 * (1 - 5 * r) > 120
    assert 294 * (1 - 5 * r) - 7 > 280

    for difference in (
        6 * (2 * n * n * (n + 3) - scalar),
        2 * (5 * n * (n + 1) * (n + 2) / 2 - coexact),
        scalar - n**3 / 3,
        5 * n**3 - scalar,
        10 * n**3 - coexact,
        8 * n**3 - spin,
    ):
        assert all(c >= 0 for c in Poly(expand(difference.subs(n, d + 1)), d).all_coeffs())
    assert 111 * Fraction(5, 2) + 294 * 2 < 866
    assert (Fraction(1, 6) - 2 * r) * Fraction(287, 768) - 866 * r > Fraction(1, 20)
    assert ((299 + 12) * 5 + 123 * 10 + (Fraction(45, 2) + 30) * 8) == 3205

    cutoff_low = Fraction("1.280270") ** 2
    cutoff_high = Fraction("1.280272") ** 2
    formal_low = 4 * Fraction("47.67631") / cutoff_high
    formal_high = 4 * Fraction("47.67633") / cutoff_low
    assert Fraction("116.3477") < formal_low < formal_high < Fraction("116.3483")
    assert Fraction("9.6956") < formal_low / 12 < formal_high / 12 < Fraction("9.6957")
    assert Fraction("2e-7") / cutoff_low < r
    assert 4 * Fraction("1e-122") / cutoff_low < Fraction("2.45e-122")
    print("Exact comparison polynomials, mass bounds and curvature/cutoff bounds verified.")


def sphere_rows(rows, baseline):
    terms = []
    zero_modes = 0
    for kind, count, z in rows:
        if kind == baseline["SCALAR"]:
            terms.append(("scalar", count, z))
            if z.is_zero():
                zero_modes += count
        elif kind == baseline["GAUGE"]:
            assert z.is_zero()
            terms.extend([("coexact", count, z), ("scalar", -count, z)])
            zero_modes -= 2 * count
        elif kind == baseline["PROCA"]:
            assert z > 0
            terms.append(("coexact", count, z))
        elif kind == baseline["WEYL"]:
            assert z.is_zero()
            terms.append(("Dirac", -Fraction(count, 2), z))
        elif kind == baseline["DIRAC"]:
            terms.append(("Dirac", -count, z))
        else:
            raise ValueError(f"Unknown locking spectrum row {kind}")
    assert zero_modes == -19
    totals = {}
    for family, count, z in terms:
        key = (family, z.is_zero())
        totals[key] = totals.get(key, 0) + count
    assert totals == {
        ("coexact", True): 12, ("coexact", False): 111,
        ("scalar", True): -7, ("scalar", False): 294,
        ("Dirac", True): -Fraction(45, 2), ("Dirac", False): -30,
    }
    return terms


def scale_force(terms, x, w, a):
    """Enclose minus the derivative of the primed action with respect to log radius."""
    n_max = 120
    result = arb(0)
    weights = [(family, a(count), z / x, (-z / x).exp()) for family, count, z in terms]
    for n in range(1, n_max + 1):
        spectrum = modes(n)
        for family, count, ratio, exp_mass in weights:
            eigenvalue, multiplicity = spectrum[family]
            result += (count * multiplicity * (-w * eigenvalue).exp() * exp_mass
                       * eigenvalue / (eigenvalue + ratio / w))

    n_first = n_max + 1
    geometric_ratio = (1 + 1 / arb(n_first)) ** 3 * (-w * (2 * n_first + 1)).exp()
    assert geometric_ratio < a("1/2")
    tail = 6410 * n_first**3 * (-w * n_first**2).exp()
    return result + (-tail).union(tail)


def verify_spectra(directory, baseline):
    def load(name):
        return run_path(str(directory / f"ch39-{name}.py"))

    ctx.prec = 180
    graph = load("weighted-arc-zero-phase")
    a, _, fit = load("shell-zero-mass-hierarchy")["parameters"]()
    factors, _ = load("locking-scalar-spectrum")["spectrum"]()
    scalar_rows = [(arb(-f[-1]), n) for f, n in factors.items() if len(f) == 2 and f[-1]]
    scalar_rows.extend((5 + sign * arb(13).sqrt(), factors[1, -10, 12]) for sign in (-1, 1))
    numerator, denominator = fraction(graph["response"](3))
    mp = a("1.22089e19")
    times = ("1/256", "1/16", "1", "10")
    intervals = {}
    for j in range(11485, 11491):
        zero = acb.zeta_zero(j)
        assert zero.real == a("1/2")
        phase = 1 - 1 / (2 * (zero.imag**2 + a("1/4")))
        epsilon = graph["evaluated"](numerator, phase) / graph["evaluated"](denominator, phase)
        _, v, log_x, g5, g10 = fit(epsilon, a(1))
        rows = baseline["heat_rows"](v, g5, g10, log_x.exp(), epsilon * log_x.exp(),
                                     mp, scalar_rows, True)
        x, q, sr, s0, c = baseline["solve"](rows, a)
        assert a("1.280270") < q < a("1.280272")
        assert a("-47.67633") < c < a("-47.67631")
        assert a("74.333331") < s0 / 3 < a("74.333332")
        assert a("7.66665") < 2 * sr < a("7.66666")
        assert all(z.is_zero() or (a(1000) / mp)**2 < z < a(MASS_CAP) * x for _, _, z in rows)
        terms = sphere_rows(rows, baseline)
        for key in times:
            w = a(key)
            result = w**2 * scale_force(terms, x, w, a)
            assert result > 0
            intervals[key] = intervals[key].union(result) if key in intervals else result
    print("All six cutoffs and actual mass rows satisfy the all-radius comparison.")
    for key, result in intervals.items():
        print(f"w={key}: normalized negative scale derivative {result.str(16)}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the replay checks execute")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="use local hash-verified pinned files")
    args = parser.parse_args()
    verify_comparison()
    if args.pins:
        verify_spectra(args.pins, load_source(args.pins, offline=True))
    else:
        with TemporaryDirectory(prefix="ch39-locking-s4-") as tmp:
            directory = Path(tmp)
            verify_spectra(directory, load_source(directory, offline=False))


if __name__ == "__main__":
    main()
