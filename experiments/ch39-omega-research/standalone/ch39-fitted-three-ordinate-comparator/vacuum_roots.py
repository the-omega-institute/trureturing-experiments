"""Directed certificate for exact matching in the split three-ordinate model."""
from hashlib import sha256
import json
from pathlib import Path
from types import ModuleType
from urllib.request import urlopen
from argparse import ArgumentParser
import sys

from flint import acb, arb, arb_mat, ctx
import numpy as np

SOURCE = None
PINS = None
UPSTREAM = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates"
SOURCE_HASHES = {
    "zeros.py": "aa3a04f88e0d4fe3212be35898480a8f5e8283f8643ec038e92104faaac6546f",
    "replay.py": "067d7ea025d15ca8307b6987367032dd4fbd1178ebe4b2911a5480d2b7e1e6af",
}
ORDINALS = (1063, 46302, 22999)
DIRAC_DIMENSIONS = (3, 1, 6)
MP = 12_208_900_000_000_000_000
BAND = "1e-6"
CUTOFF_MAX = "5e-8"


def reference():
    for name, digest in SOURCE_HASHES.items():
        if SOURCE is None:
            with urlopen(f"{UPSTREAM}/{name}", timeout=40) as response:
                data = response.read()
        else:
            data = (SOURCE / name).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"Unexpected input: {name}")
        mod = ModuleType("_reference_" + name[:-3])
        mod.__file__ = name
        if name == "zeros.py":
            sys.modules["zeros"] = mod
        exec(compile(data, name, "exec"), mod.__dict__)
    return mod


def between(lo, hi):
    return arb(lo).union(arb(hi))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def column(items):
    return arb_mat([[item] for item in items])


def entries(vector):
    return [vector[i, 0] for i in range(vector.nrows())]


def large_eigenvalues(inertia, matrix):
    proposal = np.linalg.eigvalsh(np.array([[complex(matrix[i, j]) for j in range(6)]
                                            for i in range(6)]))
    boxes = []
    for height, guess in zip((1, 0), proposal[4:], strict=True):
        center = arb(str(guess))
        low, high = center * arb("0.999999"), center * arb("1.000001")
        assert inertia(matrix, low) == height + 1
        assert inertia(matrix, high) == height
        boxes.append(low.union(high))
    return boxes


def atoms():
    assert __debug__
    ref = reference()
    ANCHOR, CHARGES, REGGE, SHIFT = ref.ANCHOR, ref.CHARGES, ref.REGGE, ref.SHIFT
    ball, full_det, load = ref.ball, ref.full_det, ref.load
    dyadics = {}
    for ordinal in ORDINALS:
        z, = acb.zeta_zeros(ordinal, 1)
        assert z.real == arb(1) / 2
        left, right = sys.modules["zeros"].ticks(z.imag)
        gamma = ref.height_box(left, right)
        assert gamma.contains(z.imag)
        pad = arb(1) / 1024
        assert (arb(left) / 2**44 - pad).zeta_nzeros() == ordinal - 1
        assert (arb(right) / 2**44 + pad).zeta_nzeros() == ordinal
        dyadics[ordinal] = (left, right)
    height_box = ref.height_box

    anchor = load(ANCHOR, PINS)
    selector = load(anchor["SELECTOR"], PINS)
    joint = load(anchor["JOINT"], PINS)
    sources = {key: load(pin, PINS) for key, pin in joint["PINS"].items()}
    gauge = joint["Gauge"](sources)
    shell = joint["Cubic"](sources).shell
    operators, quadratic, linear = anchor["fixed_cubic"](selector, sources["graph"], shell)
    assert tuple(operators) == CHARGES == (-4, 6, 1)
    regge = load(REGGE, PINS)
    assert arb(regge["MP"]) == MP
    epsilon, _ = regge["verify_response"](sources["chords"])
    scalar_pattern = regge["scalar_masses"](sources["scalars"]["spectrum"]()[0])
    inertia = sources["shell"]["inertia_shift"]
    inv = (4 * arb_mat(gauge.indices).transpose()).inv()
    theta = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    frequencies = [angle - theta[0] for angle in theta[1:]]
    result = []

    for ordinal in ORDINALS:
        gamma = height_box(*dyadics[ordinal])
        eps = epsilon(1 - 2 / (4 * gamma**2 + 1))
        v, low, offset, _, _, _ = gauge.matching(eps)
        bare = 4 * arb.pi() / (3 * arb(5).sqrt()) * (v / (MP * low))**2 * (gamma**2 + ball(SHIFT))
        targets = [item + (v / 1000).log() for item in entries(inv * column(offset))]
        logs, spectra = [], []
        for charge in CHARGES:
            phases = [acb(0, charge * gamma * f).exp() for f in frequencies]
            a, b = selector["matrices"](operators[charge], *phases)
            a2, b2 = a * a, b * b
            d = a2 * a - b2 * b + quadratic * (a2 - b2) + linear * (a - b)
            determinant = abs(full_det(selector, operators[charge], *phases))
            assert determinant > 0 and (d.det().real + determinant**2).contains(0)
            middle, high = large_eigenvalues(inertia, d)
            small = determinant / (middle * high)
            assert 0 < small < middle < high
            logs.append(determinant.log() / 3)
            spectra.append((small, middle, high))
        offsets = [target - ell for target, ell in zip(targets, logs, strict=True)]
        v2 = (v / MP)**2
        scalars = [(z * v2, n, 1, 1) for z, n in scalar_pattern]
        scalars.append((v2, 6, 1, 1))
        g_high2 = (2 * low)**2
        vectors = [(factor * g_high2 * v2, n, 3, -3) for factor, n in
                   ((arb(4), 12), (2 - arb(2).sqrt(), 12),
                    (2 + arb(2).sqrt(), 12), (arb(1), 75))]
        result.append({
            "ordinal": ordinal, "ordinate_dyadics_2^-44": dyadics[ordinal],
            "gamma": gamma, "v": v, "g_low": low, "b": bare,
            "offsets": offsets, "spectra": spectra, "bosons": scalars + vectors,
        })
    return result


def log_units(weights, rows):
    return [dot(weights, [row["offsets"][sector] for row in rows]) for sector in (0, 1)]


def massive_rows(row, units):
    masses = [[units[0 if sector == 0 else 1] * lam for lam in spectrum]
              for sector, spectrum in enumerate(row["spectra"])]
    fermions = [((m / MP)**2, n, -4, 2) for group, n in zip(masses, DIRAC_DIMENSIONS, strict=True)
                for m in group]
    return masses, row["bosons"] + fermions


def expint_range(y, order):
    # E_j is decreasing. Evaluate the endpoints to avoid interval cancellation.
    return y.upper().expint(order).union(y.lower().expint(order))


def heat(rows, x):
    a, b, g = arb(1) / 3, -arb(61) / 2, arb(-61)
    for z, n, volume, six_einstein in rows:
        y = z / x
        a += (n * six_einstein * expint_range(y, 2)) / 6
        b += n * volume * expint_range(y, 3)
        g += n * volume * (-y).exp()
    return a, b, g


def certify():
    ctx.prec = 192
    ctx.threads = 1
    rows = atoms()
    bvals = [row["b"] for row in rows]
    difference = [row["offsets"][2] - row["offsets"][1] for row in rows]
    matrix = arb_mat([[1, 1, 1], difference, bvals])
    determinant = matrix.det()
    assert not determinant.contains(0)
    inverse = matrix.inv()
    base = entries(inverse * column([1, 0, 1]))
    tangent = entries(inverse * column([0, 0, 1]))
    band = arb(0, BAND)
    weights = [w + band * n for w, n in zip(base, tangent, strict=True)]
    assert all(0 < w < 1 for w in weights)
    units = [(u.exp()) * 1000 for u in log_units(weights, rows)]
    base_logs = log_units(base, rows)
    slopes = log_units(tangent, rows)
    base_units = [1000 * entry.exp() for entry in base_logs]
    assert sum(abs(n) for n in tangent) < arb(1) / 5
    assert all(abs(s) < 2 for s in slopes)

    mass_report = []
    all_massive = []
    trace_cap = arb("8.973e-6")
    for row, split in zip(rows, difference, strict=True):
        masses, massive = massive_rows(row, units)
        all_massive.append(massive)
        assert sum(n * g * z for z, n, g, _ in row["bosons"]) < trace_cap
        assert all(arb("1e-33") < z < arb("2e-7") for z, _, _, _ in massive)
        lo = arb("1e99")
        hi = arb("1e99")
        for group in masses:
            for m in group:
                lower = (m / 1000).log()
                upper = ((4 * arb.pi()).sqrt() * row["v"] / m).log()
                assert lower > arb("0.44") and upper > arb("0.44")
                lo, hi = min(lo, lower.lower()), min(hi, upper.lower())
        assert sum(n for _, n, _, _ in massive) == 435
        assert sum(n * volume for _, n, volume, _ in massive) == 507
        assert sum(n * six for _, n, _, six in massive) == 21
        assert sum(n * abs(volume) for _, n, volume, _ in massive) == 747
        assert sum(n * abs(six) for _, n, _, six in massive) == 687
        mass_report.append({
            "ordinal": row["ordinal"], "ordinate_dyadics_2^-44": row["ordinate_dyadics_2^-44"],
            "height": row["gamma"].str(17), "v_GeV": row["v"].str(15),
            "g_low": row["g_low"].str(15), "b": row["b"].str(15),
            "d_C_minus_E": split.str(15),
            "masses_X_E_C_GeV": [[m.str(10) for m in group] for group in masses],
            "minimum_log_lower_window_bound": lo.str(12),
            "minimum_log_upper_window_bound": hi.str(12),
        })

    # A=x sum alpha*E2, B=x^2 sum g*E3, I=A/(2*pi).
    # The analytic constants below use the exact census and y*E_j(y)<=1 for j>=1.
    pi = arb.pi()
    x_max = arb(CUTOFF_MAX)
    assert trace_cap / 223 < x_max
    assert (arb(381) / 6) * (trace_cap / 223) / (2 * pi) < arb("4.1e-7")
    assert (arb(404) / 6) / (2 * pi) < 11
    assert 11 * x_max < arb(BAND)
    assert (arb(404) / 6 / 5 + 4 * 10) / (2 * pi) < 9
    assert arb(785) / 6 / (2 * pi) < 21
    assert arb(21) / (1 - 9 * x_max) < 22
    assert 433 * arb(1) / 5 + 4 * 120 < 567

    small = between("6.418e-62", "6.420e-62")
    suppression = arb("1e-61") / arb("1e-33")
    assert 747 * suppression < arb(1) / 100
    assert arb(687) / 6 * suppression < arb(1) / 1000
    s0 = -arb(61) / 2
    error = 747 * suppression
    xleft, xright = arb("6.418e-62"), arb("6.420e-62")
    c = arb("1e-122")
    assert (s0 - error) * xleft**2 + 4 * pi * c > 0
    assert (s0 + error) * xright**2 + 4 * pi * c < 0
    assert -61 + error + 567 * 22 * arb("1e-61") < 0

    # At the small root t=b_mean-1=-x*S_R/(2*pi).
    st = -small * (arb(1) / 3 + arb(0, (arb(687) / 6 * suppression).upper())) / (2 * pi)
    assert arb("-3.407e-63") < st < arb("-3.404e-63")

    # The full interval of weights and masses is used in the finite-cutoff signs.
    finite_left, finite_right = arb("1.065e-8"), arb("1.066e-8")

    def averaged_moments(x):
        moments = [heat(fields, x) for fields in all_massive]
        return [dot(weights, component) for component in zip(*moments, strict=True)]

    b_left = finite_left**2 * averaged_moments(finite_left)[1]
    b_right = finite_right**2 * averaged_moments(finite_right)[1]
    assert b_left + 4 * pi * c < 0 < b_right
    finite = finite_left.union(finite_right)
    sr, _, gexp = averaged_moments(finite)
    assert 70 < gexp - 567 * 22 * finite and gexp + 567 * 22 * finite < 76
    ft = -finite * sr / (2 * pi)
    assert arb("3e-10") < ft < arb("4.1e-10"), ft
    assert arb("1.5e-115") < 4 * pi * c / (76 * finite_right)
    assert 4 * pi * c / (70 * finite_left) < arb("1.7e-115")

    report = {
        "source_sha256": SOURCE_HASHES,
        "affine_weight_matrix_determinant": determinant.str(16),
        "weights_at_b_mean_1": [w.str(17) for w in base],
        "dweights_d_b_mean": [n.str(17) for n in tangent],
        "units_at_b_mean_1_GeV": [u.str(17) for u in base_units],
        "dlog_units_d_b_mean": [s.str(17) for s in slopes],
        "weights_on_full_b_mean_band": [w.str(17) for w in weights],
        "common_units_X_EC_GeV_on_full_b_mean_band": [u.str(17) for u in units],
        "common_unit_ratio_X_over_EC_on_full_b_mean_band": (units[0] / units[1]).str(12),
        "atoms_on_full_b_mean_band": mass_report,
        "small_root": {
            "x": ["6.418e-62", "6.420e-62"],
            "Q_GeV": (small.sqrt() * MP).str(9),
            "b_mean_minus_1": ["-3.407e-63", "-3.404e-63"],
            "max_massive_z": "2e-7",
            "min_massive_z": "1e-33",
        },
        "finite_cutoff_root": {
            "x": ["1.065e-8", "1.066e-8"],
            "Q_GeV": (finite.sqrt() * MP).str(9),
            "b_mean_minus_1": ["3e-10", "4.1e-10"],
            "B_left": b_left.str(12),
            "B_right": b_right.str(12),
            "B_derivative_divided_by_x": ["70", "76"],
            "x_at_zero_vacuum_minus_x_at_target": ["1.5e-115", "1.7e-115"],
        },
    }
    return report


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The interval checks require assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--pins", type=Path)
    args = parser.parse_args()
    SOURCE, PINS = args.source, args.pins
    print(json.dumps(certify(), indent=2))
