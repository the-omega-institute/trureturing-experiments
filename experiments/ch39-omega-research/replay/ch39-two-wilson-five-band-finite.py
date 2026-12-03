"""Certify a fourth difference of the two Wilson minors at joint finite cutoffs."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
PIN = "8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b"
INPUTS = {
    "ch39-two-wilson-finite-zero-cutoff.py": "8776c873ab7cd4daa099024d3b1893a555d0b9dccc6c4f0d429ab1ff2f44bdfa",
    "ch39-two-wilson-prime-bandwidth.json": "85f4613218b4fdb7a80ddc0178bc3ef6d0188d0edc615666c225682ef29d9e77",
}
COLUMNS = (16, 17)
NODES = tuple(Q(134 + 32*i, 2**20) for i in range(-2, 3))
H = NODES[1] - NODES[0]
STENCIL = (1, -4, 6, -4, 1)
NORM = 8 * H**3
ETA = Q(1, 10**17)
SCALE = 10**30


def box(value, scale=SCALE):
    value *= scale
    return (int(value.lower().floor().unique_fmpz()), int(value.upper().ceil().unique_fmpz()))


def rational_interval(value, scale=SCALE):
    return tuple(Q(endpoint, scale) for endpoint in box(value, scale))


def interval_units(interval, scale=SCALE):
    return [floor(scale * interval[0]), ceil(scale * interval[1])]


def reference_signal(source, a, b):
    c, v = source["loop_vectors"]()
    det = source["determinant"]
    ball = source["ball"]
    assert 0 < a < b < arb(1)/2
    # Check the pinned contact, coefficients and sign against the original replay.
    source["bandwidth_source"](a, b)
    census = json.loads((HERE / source["SOURCE_FILE"]).read_bytes())
    second = census["contacts_in_order"][1]
    b1 = 2*(b-a) - (arb(19)/17).log()
    assert [ball(node) > b1 for node in NODES] == [False, False, True, True, True]
    assert ball(NODES[1]) < b1 < ball(NODES[2])
    assert ball(NODES[-1]) < 2*b1
    assert NODES[-1] < Q(second["gap_exact_enclosure_1e12"][0], 10**12)
    assert all(sum(w * node**p for w, node in zip(STENCIL, NODES)) == 0 for p in range(4))

    log2, log17 = arb(2).log(), arb(17).log()
    atom_scale = 2*(arb(17)/19).sqrt()*arb(19).log()
    coefficient = atom_scale*log2*ball(det(c, v))
    assert coefficient > ball(Q(1, 100))
    eta_band, samples = [], []
    for node in NODES:
        width = ball(node)
        positive_gap = width-b1 if width > b1 else arb(0)
        multiplier = atom_scale*(positive_gap/width)**3
        eta_band.append(rational_interval(multiplier)[1])
        col16 = [ball(x)*log2 for x in c]
        col17 = [ball(x)*log17+ball(y)*multiplier for x, y in zip(c, v)]
        value = coefficient*positive_gap**3
        assert (width**3*det(col16, col17)).overlaps(value)
        samples.append(value)

    contrast = sum(w*y for w, y in zip(STENCIL, samples))
    u = (ball(NODES[2])-b1)/ball(H)
    assert 0 < u < 1
    assert contrast.overlaps(coefficient*ball(H**3)*(4-6*u**2+3*u**3))
    return {
        "first_contact": box(b1),
        "positive_branch_coefficient": box(coefficient),
        "registration_offset_over_step": box(u),
        "samples": [rational_interval(y) for y in samples],
        "contrast": rational_interval(contrast),
        "eta_band_upper": eta_band,
        "log_upper": [rational_interval(log_value)[1] for log_value in (log2, log17)],
    }


def sharper_zero_moment(source, k):
    """Bound the kernel-weighted real zero tail by a count with a smooth main term."""
    t = 2**k
    ell = Q(7*k, 10)
    count_error = Q(2, 5)*ell + 10
    smooth_mass = (ell-Q(17, 12))/(18*t**3)
    smooth_density = (ell-Q(7, 4))/(6*t**4)
    # h times the primitive of g - 15/4 at the lower integration limit.
    ball = source["ball"]
    origin = -8*ball(H*t/2).sin() + ball(2*H*t).sin()/8
    primitive_lower = rational_interval(origin)[0]
    weighted_main = Q(15, 4)*smooth_mass + (Q(65, 8)-primitive_lower)/H*smooth_density
    count_remainder = (
        8*(2*count_error+Q(1, 10))/t**4
        + Q(5, 2)*H*(count_error/3+Q(2, 45))/t**3
    )
    return min(8*source["tail_integrals"](k)[0], weighted_main+count_remainder)


def fourier_limits(source, a, b):
    hcoef = source["h_coefficient"]
    s = source["SHAPE"]
    loop_coefficients = {
        (u, v): (2*s*hcoef(1, u)*hcoef(1, v),
                 8*s*hcoef(2, u)*(hcoef(1, v)-s*hcoef(2, v)))
        for u in range(-2, 3) for v in range(-2, 3)
    }
    l1 = tuple(sum(map(abs, row)) for row in zip(*loop_coefficients.values()))
    min_frequency = Q(1, 16)
    minimum = arb(100)
    for m in COLUMNS:
        for (u, v), coeffs in loop_coefficients.items():
            if any(coeffs):
                center = abs(arb(m).log()+2*(u*a+v*b))
                minimum = minimum.min(center)
                assert center-source["ball"](NODES[-1]) > source["ball"](min_frequency)
    g2048 = acb(arb(1)/4, 1024).digamma().real-arb.pi().log()
    assert g2048 > 0
    return l1, min_frequency, box(minimum-source["ball"](NODES[-1])), box(g2048)


def cutoff(source, reference, l1, min_frequency, k):
    t = 2**k
    z, arch_published = source["tail_integrals"](k)
    strip = 384*source["STRIP_BOUND"]*source["tail_integrals"](40)[0]
    c, v = source["loop_vectors"]()
    s = source["SHAPE"]
    r = source["ROOT_BOUNDS"]
    loop_bounds = source["LOOP_BOUNDS"]
    log2, log17 = reference["log_upper"]
    arch_oscillatory = 2*Q(7*k, 10)/(min_frequency*t**4)
    zero_moment = sharper_zero_moment(source, k)

    # Bounds on B^3 times an entry error. Their unweighted versions depend on B.
    arch = {m: [r[m]*min(64*u*arch_published, 64*f*arch_oscillatory)
                for u, f in zip(loop_bounds, l1)] for m in COLUMNS}
    weighted = {m: [384*r[m]*u*z+a+r[m]*strip for u, a in zip(loop_bounds, arch[m])]
                for m in COLUMNS}
    published = {m: [r[m]*(u*(384*z+64*arch_published)+strip) for u in loop_bounds]
                 for m in COLUMNS}

    # On the real line the projected loop is s^2*A*D*(4*A*(1-s*D)-p).
    p = 3-9*s/4
    projection = max(s**2*(4-p)**2/(16*s), s**2*p**2/(16*(1-s)))
    carrier_bound = r[17]*log2+r[16]*log17
    real_contrast = 384*projection*carrier_bound*zero_moment
    strip_contrast = sum(map(abs, STENCIL))*sum(c)*strip*carrier_bound
    arch_contrast = 16*(log2*(c[0]*arch[17][1]+c[1]*arch[17][0])
                        + log17*(c[0]*arch[16][1]+c[1]*arch[16][0]))

    # Use exact determinant multilinearity before taking the contrast.
    per_band, published_triangle, nonlinear = [], Q(0), Q(0)
    for node, w, eta_band, sample in zip(NODES, STENCIL, reference["eta_band_upper"], reference["samples"]):
        columns = {16: [log2*x for x in c], 17: [log17*x+eta_band*y for x, y in zip(c, v)]}
        for errors, use_published in ((weighted, False), (published, True)):
            ordinary = {m: [e/node**3 for e in errors[m]] for m in COLUMNS}
            error = node**3*source["determinant_error"](columns, ordinary)
            if use_published:
                published_triangle += abs(w)*error
            else:
                per_band.append(interval_units((sample[0]-error, sample[1]+error)))
        ea, ec = weighted[16]
        eb, ed = weighted[17]
        nonlinear += abs(w)*(eta_band*(v[1]*ea+v[0]*ec)+(ea*ed+eb*ec)/node**3)

    error = real_contrast+strip_contrast+arch_contrast+nonlinear
    low, high = reference["contrast"]
    finite = (low-error, high+error)
    perturbed = (finite[0]-16*ETA, finite[1]+16*ETA)
    return {
        "height": t,
        "positive_zero_count_flint": int(arb(t).zeta_nzeros().unique_fmpz()),
        "weighted_finite_sample_enclosures_1e30": per_band,
        "published_entrywise_contrast_error_upper_1e30": ceil(SCALE*published_triangle),
        "contrast_error_terms_upper_1e30": {
            key: ceil(SCALE*value) for key, value in (
                ("real_zero_linear", real_contrast), ("strip_zero_linear", strip_contrast),
                ("archimedean_linear", arch_contrast), ("contact_and_quadratic", nonlinear))
        },
        "strip_weighted_entry_error_upper_exact": str(max(r[m] for m in COLUMNS)*strip),
        "sharpened_contrast_error_upper_1e30": ceil(SCALE*error),
        "finite_contrast_enclosure_1e30": interval_units(finite),
        "finite_contrast_over_8h3_enclosure_1e15": interval_units(tuple(x/NORM for x in finite), 10**15),
        "retained_fraction_lower_1e12": floor(10**12*finite[0]/high) if finite[0] > 0 else None,
        "observed_contrast_at_eta_enclosure_1e30": interval_units(perturbed),
        "observed_retained_fraction_lower_1e12": floor(10**12*perturbed[0]/high) if perturbed[0] > 0 else None,
        "sign_safe_eta_strict_upper_1e30": max(0, floor(SCALE*finite[0]/16)),
        "cubic_tube_separation_eta_strict_upper_1e30": max(0, floor(SCALE*finite[0]/32)),
        "cubic_tube_separation_margin_at_eta_lower_1e30": floor(SCALE*(finite[0]-32*ETA)),
    }


def sum_prefix(source, a, b):
    """Directly evaluate both signs of every actual zero through height 2048."""
    height = 2**11
    n = int(arb(height).zeta_nzeros().unique_fmpz())
    assert n == 1561
    zeros = acb.zeta_zeros(1, n+1)
    ordinates = [zero.imag for zero in zeros]
    assert all(zero.real == arb(1)/2 for zero in zeros)
    assert 0 < ordinates[0] and all(t < u for t, u in zip(ordinates, ordinates[1:]))
    assert ordinates[-2] < height < ordinates[-1]
    ball = source["ball"]
    s = ball(source["SHAPE"])
    logarithms = [arb(m).log() for m in COLUMNS]
    widths = [ball(band) for band in NODES]
    prefactors = [3*width/(8*arb.pi()) for width in widths]

    def tests(t):
        A, D = (a*t).sin()**2, (b*t).sin()**2
        E = s*A*D
        row_carriers = [[f*(t*ell).cos() for f in (2*E, 8*E*(A-E))] for ell in logarithms]
        for width, prefactor in zip(widths, prefactors):
            x = width*t/4
            weight = prefactor*(x.sin()/x)**4
            yield [weight*value for column in row_carriers for value in column]

    def add_ordinates(ordinates):
        sums = [[arb(0) for _ in range(4)] for _ in NODES]
        for t in ordinates:
            for band_total, band_tests in zip(sums, tests(t)):
                for i, value in enumerate(band_tests):
                    band_total[i] += value
        return sums

    positive = add_ordinates(ordinates[:-1])
    negative = add_ordinates(-t for t in ordinates[:-1])
    assert all(x.overlaps(y) for pos, neg in zip(positive, negative) for x, y in zip(pos, neg))
    poles = [[x+y for x, y in zip(pos, neg)] for pos, neg in
             zip(tests(acb(0, arb(1)/2)), tests(acb(0, -arb(1)/2)))]
    assert all(value.imag.contains(0) for band in poles for value in band)
    return {
        "height": height,
        "positive_count": n,
        "last_retained_and_first_excluded_ordinate_1e12": [box(t, 10**12) for t in ordinates[-2:]],
        "loop_and_carrier_order": [[j, m] for m in COLUMNS for j in (12, 15)],
        "unscaled_bilateral_sum_at_each_band_1e30": [[box(x+y) for x, y in zip(pos, neg)]
                                                    for pos, neg in zip(positive, negative)],
        "unscaled_two_pole_sum_at_each_band_1e30": [[box(x.real) for x in band] for band in poles],
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec = 192
    ctx.threads = 1
    for name, digest in INPUTS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest
    source = run_path(str(HERE / "ch39-two-wilson-finite-zero-cutoff.py"))
    source["rational_inputs"]()
    theta = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    a, b = [x-theta[0] for x in theta[1:]]
    reference = reference_signal(source, a, b)
    l1, frequency, certified_frequency, g2048 = fourier_limits(source, a, b)
    studies = {k: cutoff(source, reference, l1, frequency, k) for k in range(18, 24)}
    k20 = studies[20]
    assert studies[19]["finite_contrast_enclosure_1e30"][0] < 0
    assert k20["finite_contrast_enclosure_1e30"][0] > 355*10**12
    assert k20["observed_contrast_at_eta_enclosure_1e30"][0] > 195*10**12
    assert k20["cubic_tube_separation_margin_at_eta_lower_1e30"] > 35*10**12
    assert studies[23]["retained_fraction_lower_1e12"] > 9985*10**8
    assert k20["weighted_finite_sample_enclosures_1e30"][-1][0] > 0
    assert [row["positive_zero_count_flint"] for row in studies.values()] == [
        402145, 862127, 1839931, 3911214, 8285132, 17495678
    ]
    print(json.dumps({
        "tail_theorem_commit": PIN,
        "input_sha256": INPUTS,
        "bandwidths": list(map(str, NODES)),
        "step": str(H),
        "contrast_coefficients": STENCIL,
        "contrast_normalization_divisor": str(NORM),
        "fixed_absolute_sample_error": str(ETA),
        "positive_B1_1e30": reference["first_contact"],
        "positive_branch_coefficient_1e30": reference["positive_branch_coefficient"],
        "center_minus_contact_over_step_1e30": reference["registration_offset_over_step"],
        "reference_weighted_samples_1e30": [interval_units(y) for y in reference["samples"]],
        "reference_contrast_1e30": interval_units(reference["contrast"]),
        "reference_contrast_over_8h3_1e15": interval_units(tuple(x/NORM for x in reference["contrast"]), 10**15),
        "least_possible_arch_frequency_1e30": certified_frequency,
        "arch_loop_fourier_l1": list(map(str, l1)),
        "arch_G_at_2048_1e30": g2048,
        "critical_line_verification_through": 2**40,
        "dyadic_exponents": studies,
        "direct_prefix": sum_prefix(source, a, b),
    }, indent=2))


if __name__ == "__main__":
    main()
