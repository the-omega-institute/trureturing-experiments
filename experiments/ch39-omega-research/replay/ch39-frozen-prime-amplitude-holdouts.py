#!/usr/bin/env python3
"""Certify one positive two-clock calibration and three untouched amplitude holdouts."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


TRAIN = 8533062591
HOLDOUTS = (11261467729, 17407131733, 9246927185)
CENTER = ("0.00274262366", "-0.13374397195")
HALF_WIDTH = "0.000002"
SOURCES = (
    ("ch39-two-prime-schur-ckm.py",
     "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9"),
    ("ch39-two-clocks-prime-phases.py",
     "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab"),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def source(name, digest):
    path = Path(__file__).with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest for {name}")
    return run_path(str(path))


def ordinate(record, denominator, hardy_sign, zero_height):
    branch, scale, ordinal, _, numerators, _, gauge_cap = record
    outer = tuple(arb(n) / denominator for n in numerators)
    lo, hi = outer
    sign = hardy_sign(lo)
    require(sign in (-1, 1) and hardy_sign(hi) == -sign, f"outer Hardy signs for {ordinal}")
    for _ in range(48):
        midpoint = (lo + hi) / 2
        require(midpoint.is_exact(), f"dyadic midpoint at {ordinal}")
        if hardy_sign(midpoint) == sign:
            lo = midpoint
        else:
            hi = midpoint
    height = zero_height(ordinal, outer, (lo, hi), hardy_sign)
    print(f"  outer={numerators}/2^44, inner={lo.man_exp()}, {hi.man_exp()} (mantissa, exponent)")
    print(f"  original gauge band: {branch}, t={scale}, published cap {gauge_cap}")
    return height


def relative_phase(height):
    direct = acb(0, height * (arb(3) / 2).log()).exp()
    z2, z3 = (acb(0, height * arb(p).log()).exp() for p in (2, 3))
    require(direct.overlaps(z3 * z2.conjugate()), "positive relative phase agrees with z3/z2")
    return direct


def polynomial_data(x, y):
    return tuple((b * a.conjugate(), (a * a.conjugate() - b * b.conjugate()).real,
                  -a * b.conjugate()) for a, b in zip(x, y, strict=True))


def phase_equations(point, coefficients, eta):
    z = acb(*point)
    q = tuple(a + z * (b + z * c) for a, b, c in coefficients)
    derivative = tuple(b + 2 * z * c for _, b, c in coefficients)
    phase = eta.conjugate()
    channels, jacobian = [], []
    for i in (1, 2):
        factor = phase**i
        channels.append(q[i] * q[0].conjugate() * factor)
        left = derivative[i] * q[0].conjugate()
        right = q[i] * derivative[0].conjugate()
        jacobian.append((((left + right) * factor).imag, ((left - right) * factor).real))
    return channels, jacobian


def image(box, point, inverse, equations):
    values, _ = equations(point)
    _, derivative = equations(box)
    defect = tuple(tuple(int(i == j) - sum(inverse[i][k] * derivative[k][j] for k in range(2))
                         for j in range(2)) for i in range(2))
    displacement = tuple(box[i] - point[i] for i in range(2))
    result = tuple(point[i] - sum(inverse[i][k] * values[k].imag for k in range(2))
                   + sum(defect[i][k] * displacement[k] for k in range(2))
                   for i in range(2))
    return result, max(sum(abs(entry).upper() for entry in row) for row in defect)


def isolate_calibration(x, y, eta):
    center = tuple(map(arb, CENTER))
    point = tuple(entry.mid() for entry in center)
    width = arb(HALF_WIDTH)
    box = tuple((entry - width).union(entry + width) for entry in center)
    coefficients = polynomial_data(x, y)

    def equations(p):
        return phase_equations(p, coefficients, eta)

    _, ((a, b), (c, d)) = equations(point)
    determinant = a * d - b * c
    require(determinant > 0 or determinant < 0, "nonsingular midpoint Jacobian")
    inverse = tuple(tuple((entry / determinant).mid() for entry in row)
                    for row in ((d, -b), (-c, a)))
    ((a, b), (c, d)) = inverse
    require(not (a * d - b * c).contains(0), "invertible point inverse")

    enclosed, contraction = image(box, point, inverse, equations)
    radii = tuple(abs(entry - target).upper() for entry, target in zip(enclosed, center, strict=True))
    require(radii[0] < arb("4.48e-9") and radii[1] < arb("8.63e-9") < width,
            "Krawczyk image strictly inside original box")
    require(contraction < arb("2.284e-5"), "contraction throughout the original outward box")
    print(f"  Krawczyk row-sum bound {contraction.str(10)}, displacements "
          f"{tuple(r.str(10) for r in radii)}")
    for _ in range(3):
        enclosed, _ = image(enclosed, tuple(entry.mid() for entry in enclosed), inverse, equations)

    channels, _ = equations(enclosed)
    require(all(channel.real > 0 and channel.imag.contains(0) for channel in channels),
            "both real channel ratios positive at the certified root")
    print(f"  z={acb(*enclosed).str(25)}")
    print(f"  positive unnormalized channels {tuple(channel.real.str(14) for channel in channels)}")
    return acb(*enclosed)


def amplitudes(x, y, z):
    denominator = (1 + (z * z.conjugate()).real).sqrt()
    a = tuple((p - z.conjugate() * q) / denominator for p, q in zip(x, y, strict=True))
    b = tuple((q + z * p) / denominator for p, q in zip(x, y, strict=True))
    return a, b, tuple(map(abs, a)), tuple(map(abs, b))


def gram(A, B, eta):
    return tuple(tuple(A[i] * A[j] + B[i] * B[j] * eta**i * (eta.conjugate())**j
                       for j in range(3)) for i in range(3))


def observables(A, B, eta):
    overlap = sum(A[j] * B[j] * eta**j for j in range(3))
    norm_a, norm_b = (sum(value**2 for value in column) for column in (A, B))
    trace = norm_a + norm_b
    product = norm_a * norm_b - (overlap * overlap.conjugate()).real
    gap = ((norm_a - norm_b)**2 + 4 * (overlap * overlap.conjugate()).real).sqrt()
    require(product > 0 and gap > 0, "simple down-type spectrum")
    high = (trace + gap) / 2
    h = gram(A, B, eta)
    minors = sum(h[i][i].real * h[j][j].real - abs(h[i][j])**2
                 for i in range(3) for j in range(i))
    require(minors.overlaps(product), "Gram determinant agrees with principal minors")
    return product / high**2, (h[0][1] * h[1][2] * h[2][0]).imag / (product * gap)


def j_box(ckm):
    # Each positive factor is increasing in its own reference angle interval.
    # For theta13, d(sin(t) cos(t)^2)/dt = cos(t) (1 - 3 sin(t)^2).
    axes = [ckm["axis_endpoints"](j, 1) for j in range(4)]
    require(all(0 < lo < hi < arb.pi() / 4 for lo, hi in axes[:2]), "s12*c12 and s23*c23 monotonicity")
    require(0 < axes[2][0] < axes[2][1] < (1 / arb(3).sqrt()).asin(), "s13*c13^2 monotonicity")
    require(0 < axes[3][0] < axes[3][1] < arb.pi() / 2, "sin(delta) monotonicity")
    values = []
    for t12, t23, t13, delta in zip(*axes, strict=True):
        s12, c12 = t12.sin_cos()
        s23, c23 = t23.sin_cos()
        s13, c13 = t13.sin_cos()
        values.append(s12 * c12 * s23 * c23 * s13 * c13**2 * delta.sin())
    return tuple(values)


def main():
    ctx.prec, ctx.threads = 192, 1
    ckm, phase = (source(*record) for record in SOURCES)
    outer, inner = (phase["load_source"](*record) for record in phase["SOURCES"])
    records = {record[2]: record for record in inner["WITNESSES"]}
    denominator = inner["DYADIC_DENOMINATOR"]
    require(denominator == 2**44, "published dyadic denominator")

    def phase_for(n):
        height = ordinate(records[n], denominator, outer["hardy_sign"], phase["zero_height"])
        return relative_phase(height)

    eta = phase_for(TRAIN)
    rho_target = arb(1) / 2500
    center = tuple(map(ckm["exact_decimal"], ckm["CENTRAL"]))
    require(ckm["CENTRAL"] == ("0.22704", "0.04275", "0.00377", "1.139", "0.0004"),
            "fixed central CKM and mass inputs")
    v, _, target = ckm["matrix"]((*center[:4], rho_target))
    x = tuple(acb(row[1]) / 50 for row in v)
    y = tuple(acb(row[2]) for row in v)
    z = isolate_calibration(x, y, eta)
    a, b, A, B = amplitudes(x, y, z)
    require(all(value > 0 for value in (*A, *B)), "six strictly positive amplitudes")
    require(A[0] * B[1] > A[1] * B[0], "different component modulus ratios imply rank two for every eta")
    require(sum(value**2 for value in B) > sum(value**2 for value in A),
            "different column norms imply a positive upper spectral gap for every eta")
    row = tuple(value / magnitude for value, magnitude in zip(a, A, strict=True))
    beta = b[0] / (row[0] * B[0])
    require(all(abs(b[i] - beta * row[i] * B[i] * eta**i) < arb("1e-16") for i in range(3)),
            "direct reconstruction of the original second column, including sign")
    h = gram(A, B, eta)
    require(all(abs(row[i] * h[i][j] * row[j].conjugate() - target[i][j]) < arb("1e-16")
                for i in range(3) for j in range(3)), "direct central CKM Gram reconstruction")
    print(f"  A={tuple(value.str(19) for value in A)}")
    print(f"  B={tuple(value.str(19) for value in B)}")
    c0, c1, c2 = (a_i * b_i for a_i, b_i in zip(A, B, strict=True))
    lower = 2 * c1 * (c0 + c2) - 8 * c0 * c2
    require(lower > arb("0.0002049854875456"), "uniform strict cosine derivative")
    print(f"  uniform cosine derivative lower bound {lower.str(18)}")

    rho, j = observables(A, B, eta)
    j_target = (acb(v[0][0]) * acb(v[1][1]) * acb(v[0][1]).conjugate()
                * acb(v[1][0]).conjugate()).imag
    reflected_rho, reflected_j = observables(A, B, eta.conjugate())
    require(rho.overlaps(rho_target) and j.overlaps(j_target) and j > 0, "central mass and signed J")
    require(reflected_rho.overlaps(rho) and reflected_j.overlaps(-j) and reflected_j < 0,
            "conjugation preserves mass and reverses nonzero signed J")
    print(f"  eta={eta.str(19)}, rho={rho.str(19)}, J={j.str(19)}")
    j_lower, j_upper = j_box(ckm)
    require(j_lower < j < j_upper, "central J in the reference box")
    print(f"  reference J endpoints: {j_lower.str(18)}, {j_upper.str(18)}")

    mass_lo, mass_hi = 99 * rho_target / 100, 101 * rho_target / 100
    expected = (
        ("0.0006566", "0.0006568", "-0.00000458", "-0.00000454"),
        ("0.0002475", "0.0002477", "-0.0000189", "-0.0000187"),
        ("0.0003429", "0.0003431", "0.00002998", "0.00003002"),
    )
    for n, limits, sign in zip(HOLDOUTS, expected, (-1, -1, 1), strict=True):
        phase_n = phase_for(n)
        rho, j = observables(A, B, phase_n)
        lo_rho, hi_rho, lo_j, hi_j = map(arb, limits)
        require(lo_rho < rho < hi_rho and lo_j < j < hi_j, f"reported enclosures for {n}")
        require(rho < mass_lo or rho > mass_hi, f"one-percent mass exclusion for {n}")
        require(sign * j > 0 and j < j_lower, f"signed CP check for {n}")
        print(f"  eta={phase_n.str(19)}, rho={rho.str(19)}, J={j.str(19)}, "
              f"relative mass error={abs(rho / rho_target - 1).str(16)}")


if __name__ == "__main__":
    main()
