"""Check the fixed scalar Hessian, vector counts and directed cutoff bounds."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from urllib.request import urlopen

from flint import arb, ctx


SCALAR_PIN = (
    "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/"
    "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/"
    "replay/ch39-locking-scalar-spectrum.py"
)
SCALAR_DIGEST = "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"


def scalar_census(path):
    if path is None:
        with urlopen(SCALAR_PIN, timeout=20) as response:
            data = response.read()
    else:
        data = path.read_bytes()
    if sha256(data).hexdigest() != SCALAR_DIGEST:
        raise ValueError("SHA-256 mismatch for the pinned locking scalar calculation")
    source = {"__name__": "pinned_locking_scalar_spectrum"}
    exec(compile(data, SCALAR_PIN, "exec"), source)
    counts, indices = source["spectrum"]()
    assert counts == {
        (1, 0): 112,
        (1, -2): 66,
        (1, -4): 49,
        (1, -6): 96,
        (1, -10): 14,
        (1, -12): 14,
        (1, -48): 1,
        (1, -10, 12): 24,
    }
    counts = {factor: int(count) for factor, count in counts.items()}
    linear_rows = sorted(
        (-factor[-1], count)
        for factor, count in counts.items()
        if len(factor) == 2 and factor[-1] != 0
    )
    # The nullity leaves one scalar after the 111 Goldstones are removed.
    # The fundamental Higgs contributes four massless and six unit-mass reals.
    rows = [(0, counts[(1, 0)] - 111 + 4), (1, 6), *linear_rows]
    quadratic = (1, -10, 12)
    pair_count = counts[quadratic]
    trace = sum(mass_squared * count for mass_squared, count in rows)
    trace += -quadratic[1] * pair_count
    degrees = sum(count for _, count in rows) + 2 * pair_count
    assert (degrees, trace) == (299, 1506)
    assert indices[(1, -12)] == [10, 0, 4]
    assert indices[(1, -48)] == [0, 0, 0]
    assert 5 + arb(13).sqrt() < 12
    pair = (5 - arb(13).sqrt(), 5 + arb(13).sqrt())
    print(f"scalar degrees {degrees}, mass-squared trace {trace} v^2, charged maximum sqrt(12) v")
    return degrees, trace, rows + [(mass_squared, pair_count) for mass_squared in pair]


def vector_census():
    fundamental = (-2, -2, -2, 3, 3)
    exterior = tuple(a + b for a, b in combinations(fundamental, 2))
    assert Counter(exterior) == {-4: 3, 1: 6, 6: 1}
    roots = tuple(
        sum(a != b for a in weights for b in weights)
        for weights in (fundamental, exterior)
    )
    assert roots == (12, 54)
    # The hypercharge centralizer has one independent traceless block identity
    # per block beyond the first. Each block is irreducible for the full group.
    centralizers = tuple(len(set(weights)) - 1 for weights in (fundamental, exterior))
    parent_dimension = sum(len(weights)**2 - 1 for weights in (fundamental, exterior))
    unbroken_dimension = (3**2 - 1) + (2**2 - 1) + 1
    broken_dimension = parent_dimension - unbroken_dimension
    massive_singlets = sum(centralizers) - 1
    assert (unbroken_dimension, broken_dimension, massive_singlets) == (12, 111, 2)
    assert broken_dimension - massive_singlets == 109
    print("vectors 12 massless, 111 massive, 66 hypercharged, 109 charged under H")
    return unbroken_dimension, broken_dimension, sum(roots), broken_dimension - massive_singlets


def e3(x):
    return arb(1) / 2 if x == 0 else arb(x).expint(3)


def certify(degrees, trace, rows, vectors):
    unbroken, broken, hypercharged, charged_under_h = vectors
    negative = 2 * (3 * (5 + 10)) + 4 * (3 * 10)
    positive = degrees + 2 * unbroken + 3 * broken
    assert (positive, negative) == (656, 210)
    print(f"signed ultraviolet census +{positive}, -{negative}")
    print(f"E3(1) = {e3(1)}")

    def offset(charged):
        return unbroken + 3 * charged * e3(1) - negative // 2

    def jensen(trace_cap, charged):
        return degrees * e3(arb(trace_cap) / (degrees * 12)) + offset(charged)

    fixed_scalar = sum(count * e3(arb(mass_squared) / 12) for mass_squared, count in rows)
    for label, charged, lower, upper, spectrum_lower, spectrum_upper, cap in (
        ("hypercharge", hypercharged, "3.39063414961815", "3.39063414961817",
         "10.63597322153072", "10.63597322153073", 1617),
        ("all H charges", charged_under_h, "17.54089791812921", "17.54089791812922",
         "24.78623699004177", "24.78623699004179", 2159),
    ):
        bound = jensen(trace, charged)
        fixed_bound = fixed_scalar + offset(charged)
        assert arb(lower) < bound < arb(upper)
        assert arb(spectrum_lower) < fixed_bound < arb(spectrum_upper)
        assert jensen(cap, charged) > 0 > jensen(cap + 1, charged)
        print(f"{label} Jensen bound in ({lower}, {upper})")
        print(f"{label} fixed-spectrum bound in ({spectrum_lower}, {spectrum_upper})")
        print(f"{label} Jensen trace sign transition in ({cap}, {cap + 1}) v^2")

    # All positive-mass scalar and vector modes sit at Q in this spectral
    # diagnostic. Keep the five scalar zero modes and all fermions massless.
    scalar_zeros = next(count for mass_squared, count in rows if mass_squared == 0)
    changed_scalars = (
        (degrees - scalar_zeros + 3 * broken) * e3(1)
        + arb(scalar_zeros) / 2 + unbroken - negative // 2
    )
    assert changed_scalars < -21
    print("arbitrary-scalar-mass diagnostic has F < -21 at full mass resolution")


def main():
    if not __debug__:
        raise RuntimeError("Run this certificate without -O or PYTHONOPTIMIZE")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scalar-source", type=Path, help="use the exact pinned source locally")
    args = parser.parse_args()
    ctx.dps = 55
    certify(*scalar_census(args.scalar_source), vector_census())
    print("certificate passed")


if __name__ == "__main__":
    main()
