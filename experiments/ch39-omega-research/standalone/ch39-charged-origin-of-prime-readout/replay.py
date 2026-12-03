"""Reconstruct the grounded prime-19 return from the census hopping matrix."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

from flint import __FLINT_VERSION__, __version__, acb, acb_mat, arb, ctx, fmpz_mat


PINS = {
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "ch39-shell-zero-alias-height-300b.json": "84b1ac1e71c9ef23f7c9660b78392ae3acd81a6136af8c2de6929a02e2b20ee3",
    "ch39-raw-moment-zero-id.json": "eccc659b233277047e0b0f2dc09338b0de87f0160615094dc6a7149ed3ed6254",
    "ch39-grounded-site-return.json": "2dd7231e55acf81edd49f28dd4557b1f90660c1834dbe97e175c549d70f1e90e",
    "ch39-first-clock-power.py": "035e3628ca58af63bb8839d21a50c365c4ce56514bf5db54761d27a26bca8403",
}
RAW_SITES = (0, 6, 9, 11, 14)
REFERENCE, ALIAS = 2_852_211_511, 766_838_725_799
TOLERANCE = "0.08965818802599"
THRESHOLD = "0.89211681059267"
DIGITS = 32


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def integer(value):
    result = value.unique_fmpz()
    require(result is not None, f"unresolved integer in {value}")
    return int(result)


def enclosure(value):
    scaled = value * 10**DIGITS
    return [integer(scaled.lower().floor()), integer(scaled.upper().ceil())]


def raw_hopping(native, height):
    phases = native["phases"](height)
    n = len(native["sites"])
    hopping = acb_mat(n, n)
    # Exactly the construction in the fixed census's matrix_readings.
    for i, j, chord, berry in native["edges"]:
        hopping[i, j] = berry * phases.get(chord, 1)
        hopping[j, i] = hopping[i, j].conjugate()
    return hopping


def commutator_laplacian(hopping):
    n = hopping.nrows()
    result = acb_mat(n, n)
    for j in range(n):
        projector = acb_mat(n, n)
        projector[j, j] = 1
        inner = hopping * projector - projector * hopping
        outer = hopping * inner - inner * hopping
        for i in range(n):
            result[i, j] = outer[i, i] / 2
    return result


def population_jet(hopping):
    # Expand |I - itH - t²H²/2|² entrywise. Return the t² coefficient.
    square = hopping * hopping
    return acb_mat([
        [abs(hopping[i, j])**2 - (square[i, i].real if i == j else 0)
         for j in range(hopping.ncols())]
        for i in range(hopping.nrows())
    ])


def principal(matrix, indices, matrix_type):
    return matrix_type([[matrix[i, j] for j in indices] for i in indices])


def raw_laplacian(hopping):
    measured = commutator_laplacian(hopping)
    # Unit phases in the raw builder make each entry integral analytically.
    n = hopping.nrows()
    exact = fmpz_mat([
        [integer(measured[i, j].real) for j in range(n)] for i in range(n)
    ])
    require(measured.contains(acb_mat(exact)), "raw double commutator")
    require((-population_jet(hopping)).contains(acb_mat(exact)), "raw population sign or factor")
    require(exact == exact.transpose(), "raw symmetry")
    for i in range(n):
        require(sum(exact[i, j] for j in range(n)) == 0, "full row sum")
        for j in range(n):
            if i != j:
                require(exact[i, j] in (-1, 0), "unexpected raw conductance")
    return exact


def site_weights(grounded, detector):
    n = grounded.nrows()
    ones = fmpz_mat([[1] for _ in range(n)])
    site = fmpz_mat([[int(i == detector)] for i in range(n)])
    residual = n * site - ones
    require(grounded * ones == ones and grounded * residual == 19 * residual,
            "exact site spectral support")
    return (Fraction(int((ones.transpose() * ones)[0, 0]), n*n),
            Fraction(int((residual.transpose() * residual)[0, 0]), n*n))


def exact_soft_weights(source, terms, charge, raw, pole):
    # Exactly square |H_ij| as a Laurent polynomial in the two unit phases
    # and delta, using the source's rational Q(sqrt(-3)) coefficient routines.
    for i in range(raw.nrows()):
        for j in range(raw.ncols()):
            if i == j:
                continue
            hopping = terms.get((i, j), {})
            squared = defaultdict(lambda: (0, 0))
            for (a, b, k), left in hopping.items():
                for (c, d, l), right in hopping.items():
                    key = a-c, b-d, k+l
                    product = source["multiply"](left, source["conjugate"](right))
                    squared[key] = source["add"](squared[key], product)
            observed = {key: value for key, value in squared.items() if value != (0, 0)}
            expected = {(0, 0, 0): (1, 0)} if raw[i, j] == -1 else {}
            if source["softened"](i, j):
                require(pole in (i, j) and raw[i, j] == -1, "softened non-spoke")
                expected.update({(0, 0, 1): (-2, 0), (0, 0, 2): (1, 0)})
            require(observed == expected, f"charge {charge} squared conductance at {(i, j)}")


def soft_hopping(terms, charge, phases, deficit, n):
    hopping = acb_mat(n, n)
    root3 = arb(3).sqrt()
    x, y = (phases[d]**charge for d in (724, 804))
    for (i, j), polynomial in terms.items():
        hopping[i, j] = sum(
            acb(ball(real), root3 * ball(imag)) * x**a * y**b * deficit**k
            for (a, b, k), (real, imag) in polynomial.items()
        )
    return hopping


def zero_height(witness):
    lo, hi, exponent = witness["dyadic_height"]
    ordinal = witness["ordinal"]
    require(hi == lo + 1 and exponent == -52, "zero bracket format")
    ends = [arb(tick) / 2**52 for tick in (lo, hi)]
    counts = [integer(end.zeta_nzeros()) for end in ends]
    require(counts == witness["height_endpoint_counts"] == [ordinal-1, ordinal],
            f"zero count at ordinal {ordinal}")
    return ends[0].union(ends[1]), counts


def replay(inputs):
    require((__version__, __FLINT_VERSION__) == ("0.9.0", "3.6.0"), "use the pinned FLINT versions")
    require(__debug__, "run with input-source assertions enabled")
    ctx.threads = 1
    for name, digest in PINS.items():
        require(sha256((inputs / name).read_bytes()).hexdigest() == digest, f"pin mismatch for {name}")
    native = run_path(str(inputs / "ch39-arc-relative-determinant.py"))
    soft = run_path(str(inputs / "ch39-first-clock-power.py"))
    ctx.prec = 256
    census = json.loads((inputs / "ch39-shell-zero-alias-height-300b.json").read_bytes())
    prefix = json.loads((inputs / "ch39-raw-moment-zero-id.json").read_bytes())
    prior = json.loads((inputs / "ch39-grounded-site-return.json").read_bytes())
    ref = census["reference_self_match"]
    alias, = census["independently_replayed_hit_witnesses"]
    require([ref["ordinal"], alias["ordinal"]] == [REFERENCE, ALIAS], "finite census witnesses")
    require(prefix["ordinal"] == REFERENCE and arb(prefix["critical_error_lower"]) > ball("1e-5"),
            "lower-height exclusion at the raw tolerance")
    require(census["assembly"]["height"] == [prefix["height_upper"], 300_000_000_000]
            and census["assembly"]["strip_count"] == 1196
            and [row["ordinal"] for row in census["assembly"]["hits"]] == [ALIAS]
            and census["endpoints"][-1]["counts_with_multiplicity_by_precision_bits"]["192"][1]
            == 1_126_299_962_135, "published extension scope")
    sites = native["sites"]
    pole = sites.index((17, 17, 17))
    site = sites.index((13, 13, 23))
    interior = [i for i in range(len(sites)) if i != pole]
    require(len(sites) == 19 and pole == soft["POLE"] == 14 and site == 6, "native basis")
    soft_sites, edges = soft["shell_edges"]()
    affected = [i for i in interior if soft["softened"](i, pole)]
    require(soft_sites == sites and affected == [0, 3, 4], "softened pole sites")
    charges = soft["CHARGES"]
    require(charges == (-4, 2), "softened charge conventions")
    terms = {q: soft["laplacian"](edges, q) for q in charges}
    a, b = (ball(soft[key]) for key in ("DEFICIT_NUMERATOR", "DEFICIT_OFFSET"))
    require(soft["DEFICIT_NUMERATOR"] == Fraction(23, 25 * 2**20)
            and soft["DEFICIT_OFFSET"] == Fraction(1823, 60), "softening law")
    worst_min = (1-a/b)**2
    uniform = 2*a / (b.sqrt() * worst_min)
    require(uniform < ball("3.2e-7"), "uniform probability bound")

    rows, cubics, returns, errors = [], [], [], []
    raw = None
    for witness, grounded_witness in zip((ref, alias), prior["witnesses"], strict=True):
        height, counts = zero_height(witness)
        charged = raw_hopping(native, height)
        reconstructed = raw_laplacian(charged)
        require(all(reconstructed[i, pole] == -1 for i in interior), "full pole loads")
        require(sum(reconstructed[i, i] for i in range(len(sites))) == 270, "full edge count")
        if raw is None:
            raw = reconstructed
            for q in charges:
                exact_soft_weights(soft, terms[q], q, raw, pole)
        require(reconstructed == raw, "raw curvature depends on height")
        grounded = principal(raw, interior, fmpz_mat)
        weights = site_weights(grounded, interior.index(site))
        require(weights == (Fraction(1, 18), Fraction(17, 18)), "site weights")
        prematurely_clamped = commutator_laplacian(principal(charged, interior, acb_mat))
        identity = fmpz_mat([[int(i == j) for j in interior] for i in interior])
        require(prematurely_clamped.contains(acb_mat(grounded - identity)),
                "early clamping loses the pole contribution")

        cube = charged * charged * charged
        readings = [cube[i, i].real for i in RAW_SITES]
        require(all(cube[i, i].imag.contains(0) for i in RAW_SITES), "Hermitian cubic reality")
        require(all(x.overlaps(arb(y)) for x, y in zip(
            readings, witness["direct_19x19"]["readings"], strict=True)), "published raw readings")
        cubics.append(readings)
        phase = height * arb(19).log()
        baseline, upper = map(ball, weights)
        amplitude_probability = abs(baseline + upper * acb(0, phase).exp())**2
        probability = (145 + 17*phase.cos())/162
        require(probability.overlaps(amplitude_probability), "prime-19 formula")
        prior_lo, prior_hi = [
            arb(x) * arb(prior["interval_unit"]) for x in grounded_witness["site_return"]
        ]
        require(grounded_witness["ordinal"] == witness["ordinal"]
                and probability.overlaps(prior_lo.union(prior_hi)), "published grounded return")
        returns.append(probability)

        deficit = a / (height**2 + b)
        decrement = 2*deficit - deficit**2
        expected = acb_mat(grounded)
        for index in (interior.index(i) for i in affected):
            expected[index, index] -= decrement
        phases = native["phases"](height)
        for q in charges:
            h = soft_hopping(terms[q], q, phases, deficit, len(sites))
            for reconstructed_soft in (commutator_laplacian(h), -population_jet(h)):
                actual = principal(reconstructed_soft, interior, acb_mat)
                require(actual.contains(expected), "soft curvature and grounded pole loads")
                for i in affected:
                    # A spoke carries no arc phase. Its tight off-diagonal
                    # enclosure resolves the decrement that loads row i.
                    change = 1 + reconstructed_soft[i, pole].real
                    require(change > 0 and change.overlaps(decrement), "resolved soft pole decrement")
        error = 2 * height * decrement / (1-decrement)
        errors.append(error)
        rows.append({
            "ordinal": witness["ordinal"], "height_dyadic": witness["dyadic_height"],
            "zero_counts": counts, "raw_cubics": list(map(enclosure, readings)),
            "raw_probability": enclosure(probability), "soft_deficit": deficit.str(12),
            "grounded_soft_decrement": decrement.str(12),
            "soft_operator_norm_bound_expression": enclosure(error/2),
            "soft_probability_error_bound_expression": enclosure(error),
        })

    distances = [abs(x-y) for x, y in zip(*cubics, strict=True)]
    distance = max(distances, key=lambda x: x.upper())
    require(all(distance > other for other in distances if other is not distance)
            and distance < ball("2e-5"), "closed raw error boxes intersect")
    low, high = returns
    ref_error, alias_error = errors
    gap = high-low
    guaranteed_soft_gap = gap-ref_error-alias_error
    tol, threshold = ball(TOLERANCE), ball(THRESHOLD)
    require(low+ref_error+tol < threshold < high-alias_error-tol, "certified sixth threshold")
    return {
        "schema": "ch39-charged-origin-of-prime-readout/v1",
        "interval_unit": f"1e-{DIGITS}",
        "inputs_sha256": PINS,
        "native_pole": pole,
        "native_detector": site,
        "softened_pole_neighbors": affected,
        "softened_charges": charges,
        "site_weights_by_eigenvalue": {"1": str(weights[0]), "19": str(weights[1])},
        "witnesses": rows,
        "raw_cubic_sites": RAW_SITES,
        "raw_sup_distance": enclosure(distance),
        "raw_gap": enclosure(gap),
        "raw_sharp_common_radius": enclosure(gap/2),
        "soft_gap_lower_bound_expression": enclosure(guaranteed_soft_gap),
        "soft_common_radius_lower_bound_expression": enclosure(guaranteed_soft_gap/2),
        "soft_residual_gap_at_certified_radius_lower_bound_expression": enclosure(guaranteed_soft_gap-2*tol),
        "uniform_soft_probability_error_upper_bound": "3.2e-7",
        "certified_common_sixth_radius": TOLERANCE,
        "certified_decision_threshold": THRESHOLD,
        "census_max_height": census["endpoints"][-1]["height"],
        "census_count_with_multiplicity": 1_126_299_962_135,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True,
                        help="directory containing the five SHA-256-pinned inputs")
    print(json.dumps(replay(parser.parse_args().inputs), indent=2))
