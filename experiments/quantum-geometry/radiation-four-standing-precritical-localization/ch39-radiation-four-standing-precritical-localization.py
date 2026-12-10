"""Verify quantitative quartic lower bounds used in precritical localization."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

PINS = {
    "drift": ("radiation-four-standing-positive-drift", "eb68bb3d0002bd85cad015ed0b50cbdf33d5d2209fa4b7be6d47b4781a0fdf08"),
    "critical": ("radiation-three-standing-critical-geometry", "b8fa32882b910738b162d6117015fb958e1ce12abdfbe4317d33d554ef00e2a0"),
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "threshold": ("radiation-four-standing-threshold", "4304504eaa910c854f00a43270a05dcdf1affd38f259d38a707739eddb479925"),
}
DATA = {
    "root_seed": ("radiation-four-standing-threshold", "root-seed.json", "0939f08b81c173e1b941a05aefcac226ae9e781f43a30937889d4ea3de96645a"),
    "gram_seed": ("radiation-four-standing-threshold", "gram-seed.json", "3b9727bf0ea8edf8ea24fcb3fc4a26625724595087706bc1e4fe5295878d7ac9"),
    "drift_seeds": ("radiation-four-standing-positive-drift", "drift-seeds.json", "4cd777bf63063adc390996664577692da601e86a4295cb13795933a7521a6931"),
}


def check_lower_bound(matrix, margin, ldl):
    """Prove that the input Gram exceeds margin times the identity."""
    shifted = [row[:] for row in matrix]
    for i in range(len(shifted)):
        shifted[i][i] -= margin
    return ldl(shifted)


def localize(rules, data):
    two, threshold, critical, drift = (rules[key] for key in
                                       ("two", "threshold", "critical", "drift"))
    iv, ldl = critical["Interval"], critical["interval_ldl"]
    _, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    polynomial = threshold["scaled_polynomial"](quartic)
    s, *tail = threshold["root_enclosure"](polynomial, data["root_seed"], critical)
    ray = [iv(1), *tail]
    matrix_data = data["gram_seed"]
    critical_rows = threshold["change_coordinates"](
        threshold["at_parameter"](polynomial, s),
        ray, Q(matrix_data["axis_scale"]), iv,
    )
    monomials, groups = threshold["quadratic_products"](True)
    critical_gram = threshold["gram"](critical_rows, monomials, groups,
                                       matrix_data["critical_gram"], matrix_data["denominator"], iv)
    margin = Q(1, 10**6)
    critical_pivot = check_lower_bound(critical_gram, margin, ldl)
    # The sum of squares of the retained monomials contains every
    # x^2 zeta_j^2 in each ray chart, plus every normal fourth power.
    for axis in (0, 7):
        for j in range(8):
            if j == axis:
                continue
            mixed = tuple(int(index == axis)+int(index == j) for index in range(8))
            assert mixed in monomials
    print("critical Gram minus 10^-6 I, minimum lower pivot", float(critical_pivot))

    drift_data = data["drift_seeds"]
    low, high, scale = (Q(drift_data[k]) for k in ("low", "high", "configuration_scale"))
    assert low < s.low**4 <= s.high**4 < high
    controls = drift["bernstein_controls"](
        drift["drift"](quartic, drift_data["discount"]), low, high, scale)
    ray = list(map(iv, map(Q, drift_data["ray"])))
    monomials, groups = threshold["quadratic_products"](False)
    for i, (control, seed) in enumerate(zip(controls, drift_data["seeds"], strict=True)):
        coefficients = threshold["change_coordinates"](
            {m: iv(c) for m, c in control.items()}, ray, Q(2, 5), iv,
        )
        full_gram = threshold["gram"](coefficients, monomials, groups, seed,
                                      drift_data["denominator"], iv)
        pivot = check_lower_bound(full_gram, margin, ldl)
        print("drift control", i, "minus 10^-6 I, minimum lower pivot", float(pivot))

    # A four-oscillator coherent-state probability in one product level
    # factors into independent Gamma variables with shape n_j+1.
    for occupation in product(range(5), repeat=4):
        shape = [n+1 for n in occupation]
        gamma_first = shape
        gamma_second = [n*(n+1) for n in shape]
        moment = sum(gamma_second)+2*sum(gamma_first[i]*gamma_first[j]
                                         for i in range(4) for j in range(i+1, 4))
        N = sum(occupation)
        assert 4*moment == 4*(N+4)*(N+5)
    print("625 four-oscillator radial moments")



def logarithmic_power_checks():
    # Upper radius x<=h^(-u), with u=C_0*nu. Each inverse x factor
    # comes from replacing eta and U by p/x and V/x.
    u = Q(1, 100)
    from math import comb
    checks = 0
    for degree in range(1, 5):
        for longitudinal in range(degree):
            for transverse in range(1, degree-longitudinal+1):
                eta = degree-longitudinal-transverse
                radius_power = longitudinal-eta-transverse
                if degree == 4:
                    if longitudinal == 0 or longitudinal == 1:
                        coefficient_power = Q(0)
                    elif longitudinal == 2 and transverse == 2:
                        # Remove the exact critical B_0 term.
                        coefficient_power = Q(1)
                    else:
                        # Critical x^3 U and x^2 eta U vanish.
                        coefficient_power = Q(1)
                else:
                    coefficient_power = Q(4-degree, 2)
                assert coefficient_power-u*max(0, radius_power+2) >= 0
                checks += comb(transverse+5, 5)
    assert 4*u < 1 and 3*u < Q(1, 2)
    print(checks, "weighted transverse monomial checks through degree four")


def main():
    parser = ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parent.parent
    for key, (name, _) in PINS.items():
        parser.add_argument("--"+key, type=Path, default=root/name/f"ch39-{name}.py")
    for key, (name, filename, _) in DATA.items():
        parser.add_argument("--"+key.replace("_", "-"), type=Path,
                            default=root/name/filename)
    args = parser.parse_args()
    rules = {}
    for key, (_, digest) in PINS.items():
        script = getattr(args, key)
        assert sha256(script.read_bytes()).hexdigest() == digest
        rules[key] = run_path(str(script))
    data = {}
    for key, (_, _, digest) in DATA.items():
        raw = getattr(args, key).read_bytes()
        assert sha256(raw).hexdigest() == digest
        data[key] = loads(raw)
    localize(rules, data)
    logarithmic_power_checks()


if __name__ == "__main__":
    main()
