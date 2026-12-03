"""Arb replay of the ordered torus heat trace and a static real source."""

from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-prime-cubic-flux-selector.md": "70734fd9fcf81e3dd3f8f9f3eb4f8667a7b7e17c43cb1ef6d6b8fc14952752f5",
    "ch39-prime-cubic-flux-selector.json": "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
    "ch39-vortex-flux-selection.md": "cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
    "ch39-prime-holonomy-vortex-zero-mode-splitting.md": "bfdc4a49b0579cf1376223cfc79524b87be03f83b134bc2fec899b91a68fe011",
}
SIGNS = tuple(product((-1, 1), repeat=3))


def cis(x):
    return acb(0, x).exp()


def coth(x):
    return x.cosh() / x.sinh()


def bounds(x, digits=12):
    unit = 10**digits
    return [int((x*unit).lower().floor().fmpz()), int((x*unit).upper().ceil().fmpz())]


def covariance_factor(time, total):
    return (total/2-time).cosh() / (total/2).sinh()


def attenuation(kappa, signs, c0, cyclic):
    pairs = (signs[0]*signs[1], signs[1]*signs[2], signs[2]*signs[0])
    return (-kappa * (3*c0 + 2*sum(p*c for p, c in zip(pairs, cyclic)))).exp()


def mehler_inverse(gaps):
    # Assemble the precision directly from the three Mehler kernels.
    precision = arb_mat(3, 3)
    for index, gap in enumerate(gaps):
        neighbor = (index+1) % 3
        precision[index, index] += coth(gap)
        precision[neighbor, neighbor] += coth(gap)
        precision[index, neighbor] = precision[neighbor, index] = -1/gap.sinh()
    return precision.inv()


def direct_sector_trace(flux, signs, theta, oscillator):
    return oscillator * sum(
        cis(sum(signs)*(2*arb.pi()*j-theta)/flux) for j in range(flux)
    ) / flux


def closed_sector_trace(flux, signs, theta, oscillator):
    charge = sum(signs)
    if charge % flux:
        return acb(0)
    return oscillator * cis(-charge*theta/flux)


def verify_ordered(flux, theta, phase):
    total = arb(2)
    kappa = arb.pi()/(2*flux)
    c0 = coth(total/2)
    same_lower = (-9*kappa*c0).exp()
    same_upper = (-kappa*(3*c0+6*covariance_factor(total/3, total))).exp()
    mixed_lower = (-kappa*(5*c0-4*covariance_factor(total/2, total))).exp()
    mixed_upper = (-kappa*c0).exp()
    dimensionless_permutations = tuple(permutations((1, 2, 4)))
    for weights in dimensionless_permutations:
        gaps = [total*w/7 for w in weights]
        covariance = mehler_inverse(gaps)
        cyclic = [covariance_factor(t, total) for t in gaps]
        real_sum = acb(0)
        for signs in SIGNS:
            vector = arb_mat([[s] for s in signs])
            quadratic = (vector.transpose()*covariance*vector)[0, 0]
            direct = direct_sector_trace(flux, signs, theta, (-2*kappa*quadratic).exp())
            damp = attenuation(kappa, signs, c0, cyclic)
            predicted = closed_sector_trace(flux, signs, theta, damp)
            assert (direct-predicted).contains(0)
            assert abs(direct-predicted) < arb("1e-48")
            if abs(sum(signs)) == 3:
                assert same_lower < damp < same_upper
            else:
                assert mixed_lower < damp < mixed_upper
            real_sum += cis(sum(signs)*phase)*direct/8
        same = attenuation(kappa, (1, 1, 1), c0, cyclic)
        mixed = sum(
            attenuation(kappa, signs, c0, cyclic)
            for signs in ((1, 1, -1), (1, -1, 1), (-1, 1, 1))
        )
        delta = phase-theta/flux
        regrouped = (3*delta).cos()*same/4 if 3 % flux == 0 else arb(0)
        if flux == 1:
            regrouped += delta.cos()*mixed/4
        assert (real_sum-regrouped).contains(0)

    # Evaluate the boundary and equal-gap configurations by the closed formula.
    extrema = (
        ((1, 1, 1), (total, 0, 0), same_lower),
        ((1, 1, 1), (total/3,)*3, same_upper),
        ((1, 1, -1), (0, total/2, total/2), mixed_lower),
        ((1, 1, -1), (total/3, 0, 2*total/3), mixed_upper),
        ((1, 1, -1), (total/3, 2*total/3, 0), mixed_upper),
    )
    for signs, gaps, expected in extrema:
        cyclic = [covariance_factor(t, total) for t in gaps]
        assert (attenuation(kappa, signs, c0, cyclic)-expected).contains(0)

    # Compare one-factor scalar heat and shifted Pauli conventions.
    area = arb(flux).sqrt()
    magnetic_field = 2*arb.pi()*flux/area
    omega = 2*magnetic_field
    time = total/omega
    mass = arb(7)/5
    scalar_z = flux*(-time*(mass**2+magnetic_field)).exp()/(1-(-total).exp())
    pauli_z = flux*(-time*mass**2).exp()/(1-(-total).exp())
    assert (scalar_z/pauli_z-(-total/2).exp()).contains(0)
    assert (omega-4*arb.pi()*area).contains(0)
    gaps = [total*w/7 for w in (1, 2, 4)]
    damp = attenuation(kappa, (1, 1, 1), c0, [covariance_factor(t, total) for t in gaps])
    normalized = closed_sector_trace(flux, (1, 1, 1), theta, damp)
    if flux in (1, 3):
        assert (abs(scalar_z*normalized)/flux - scalar_z*damp/flux).contains(0)
    return {
        "same_sign_attenuation_min_max": [bounds(same_lower), bounds(same_upper)],
        "mixed_sign_attenuation_min_max": [bounds(mixed_lower), bounds(mixed_upper)],
        "one_factor_scalar_partition": bounds(scalar_z),
        "one_factor_lower_pauli_partition": bounds(pauli_z),
        "normalized_same_sign_124_real_imag": [bounds(normalized.real), bounds(normalized.imag)],
    }


def integral_enclosures(flux, subdivisions):
    # Triangulate u+v+w=1 in (u,v). Each cell has area 1/(2*n^2).
    # The three covariance ranges use the exact coordinate extrema of the cell.
    total = arb(2)
    kappa = arb.pi()/(2*flux)
    c0 = coth(total/2)
    step = total/subdivisions
    point = [covariance_factor(step*i, total) for i in range(subdivisions+1)]
    segment = [
        point[i].union(point[i+1]) for i in range(subdivisions)
    ]
    assert subdivisions % 2 == 0  # The unique covariance minimum is a grid point.
    same_sum = mixed_sum = arb(0)
    cells = 0
    for j in range(subdivisions):
        for i in range(subdivisions-j):
            k = subdivisions-i-j-1
            for third in (k, k-1) if k else (k,):
                cyclic = segment[i], segment[j], segment[third]
                same_sum += attenuation(kappa, (1, 1, 1), c0, cyclic)
                mixed_sum += attenuation(kappa, (1, 1, -1), c0, cyclic)
                cells += 1
    assert cells == subdivisions**2
    weight = arb(1)/(2*cells)
    return same_sum*weight, mixed_sum*weight


def verify_marked_selector(root):
    # Remove the fixed lowest-band attenuation from the published enclosures.
    certificate = json.loads((root/"ch39-prime-cubic-flux-selector.json").read_text())
    assert (certificate["prime"], certificate["height"], certificate["positive_zeros"]) == (19, 2048, 1561)
    marked = certificate["finite"]["marked"]
    raw = {}
    for n in (1, 3):
        lo, hi = marked[f"flux_{n}"]
        interval = (arb(lo)/10**9).union(arb(hi)/10**9)
        raw[n] = interval * (3*arb.pi()/(2*n)).exp()
    assert raw[3] < raw[1] < 0
    return {n: bounds(value) for n, value in raw.items()}


def main():
    root = Path(__file__).resolve().parents[2]
    for name, digest in MODEL_INPUTS.items():
        assert sha256((root/name).read_bytes()).hexdigest() == digest, name
    ctx.prec = 192
    height = acb.zeta_zero(11431).imag
    theta = arb(19).log()*height
    phase = ((1-arb(724)/1734).acos()-(1-arb(244)/1734).acos())*height
    trace_cases = {n: verify_ordered(n, theta, phase) for n in (1, 2, 3, 4)}
    subdivisions = 64
    coefficients = {}
    for n in (1, 3):
        same, mixed = integral_enclosures(n, subdivisions)
        assert 0 < same < mixed
        delta = phase-theta/n
        coefficient = -(3*delta).cos()*same/12
        if n == 1:
            coefficient -= delta.cos()*mixed/4
        assert (coefficient > 0) if n == 1 else (coefficient < 0)
        coefficients[n] = {
            "same_sign_integral_unit_simplex": bounds(same),
            "mixed_sign_integral_unit_simplex": bounds(mixed),
            "third_partition_coefficient_over_T_cubed": bounds(coefficient),
        }
    return {
        "input_commit": MODEL_PIN,
        "endpoint_units": "1e-12",
        "actual_positive_zero_index": 11431,
        "prime": 19,
        "shell_difference_chords_squared": [724, 244],
        "dimensionless_total_time": 2,
        "cyclic_gap_ratios_permuted": [1, 2, 4],
        "scalar_mass": "7/5",
        "direct_mehler_word_checks": 4*6*8,
        "trace_cases": trace_cases,
        "marked_cutoff_character_sums_from_fixed_certificate": verify_marked_selector(root),
        "equal_area_triangles_per_flux": subdivisions**2,
        "real_source_coefficient_boxes": coefficients,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2))
