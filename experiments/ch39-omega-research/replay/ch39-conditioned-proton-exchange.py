"""Certify two-path exchange interpolation at fixed, counted zeta zeros."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx


# Published outer count brackets and rounded heights, in ordinal order.
ZEROS = (
    (1665780304, "602267490.9375", "602267490.953125", "602267490.94450792419074513"),
    (2852211511, "1001884150.15625", "1001884150.1875", "1001884150.17014259946751592"),
)
WINDOW = "ch39-gauge-alias-flavor-density.json"
WINDOW_SHA256 = "dbd0a893d315b8fa6b1d7d27d3c3c9527ad2b71f035c57e277e32671fb703a57"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def hardy_sign(t):
    theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    value = (acb(0, theta).exp()*acb(arb(1)/2, t).zeta()).real
    require(value < 0 or value > 0, "strict Hardy sign")
    return 1 if value > 0 else -1


def height_box(n, left, right, center):
    count_left, count_right = map(arb, (left, right))
    require(count_left.is_exact() and count_right.is_exact(), "exact count endpoints")
    counts = (count_left.zeta_nzeros(), count_right.zeta_nzeros())
    require(all(v.is_exact() for v in counts) and counts == (n-1, n), f"full-strip counts at {n}")

    grid = 2**80
    middle = (arb(center)*grid).floor().unique_fmpz()
    radius = (arb("1e-16")*grid).ceil().unique_fmpz()
    lo, hi = (arb(v)/grid for v in (middle-radius, middle+radius+1))
    require(lo.is_exact() and hi.is_exact() and count_left < lo < hi < count_right,
            "exact nested Hardy endpoints")
    signs = (hardy_sign(lo), hardy_sign(hi))
    require(signs[0] == -signs[1], f"one simple critical-line zero at {n}")
    return lo.union(hi), signs


def enclose(value, places=12):
    grid = 10**places
    scaled = value*grid
    ticks = (scaled.lower().floor().unique_fmpz(), scaled.upper().ceil().unique_fmpz())
    require(all(tick is not None for tick in ticks), "directed decimal rounding")
    decimals = []
    for tick in map(int, ticks):
        whole, tail = divmod(abs(tick), grid)
        decimals.append(f"{'-' if tick < 0 else ''}{whole}.{tail:0{places}d}")
    return decimals


def certify():
    source = Path(__file__).with_name(WINDOW).read_bytes()
    require(sha256(source).hexdigest() == WINDOW_SHA256, "pinned conditioning certificate")
    window = json.loads(source)
    require(window["ordinal"] == ZEROS[1][0], "five-station reference ordinal")
    theta244, theta724, theta804 = ((1-arb(s)/1734).acos() for s in (244, 724, 804))
    tau = 2*arb.pi()
    m, n = window["character"]
    band_low, band_high = (arb(v)/10**9 for v in window["signed_positive_band_nanoturns"])
    inner_arcs = [tuple(map(arb, arc)) for arc in window["flavor"]["inner_arcs"]]
    clocks, primes, rows = [], [], []
    for item in ZEROS:
        ordinal = item[0]
        height, signs = height_box(*item)
        first = height*(theta724-theta244)/tau
        difference = height*(theta724-theta804)/tau
        first -= first.floor()
        difference -= (difference + arb(1)/2).floor()
        flavor = m*first + n*difference
        flavor -= flavor.floor()
        in_flavor = any(lo < flavor < hi for lo, hi in inner_arcs)
        in_band = band_low < difference < band_high
        require(in_flavor and (in_band if ordinal == window["ordinal"] else difference < 0),
                "strict flavor membership and signed gauge band classification")
        x = acb(0, tau*first).exp()
        z = acb(0, height*arb(2).log()).exp()
        clocks.append(x)
        primes.append(z)
        q = x*(arb(1)/2 + z/3)
        kernel = acb_mat([[2, -q], [-q.conjugate(), 3]])
        denominator = 6-abs(q)**2
        direct = kernel.inv()[0, 1]
        require(denominator > 5 and kernel.det().overlaps(acb(denominator)),
                "positive Gaussian kernel")
        require(direct.overlaps(q/denominator), "independent inverse readback")
        rows.append({
            "ordinal": ordinal,
            "full_strip_counts": [ordinal-1, ordinal],
            "inner_hardy_signs": signs,
            "height": enclose(height, 14),
            "first_clock_turns": enclose(first, 18),
            "difference_clock_turns": enclose(difference, 22),
            "flavor_turns": enclose(flavor, 15),
            "positive_five_station_gauge_flavor_member": ordinal == window["ordinal"],
            "z2_real": enclose(z.real),
            "z2_imag": enclose(z.imag),
            "det_K": enclose(denominator),
            "abs_c6": enclose(abs(direct)),
        })

    # The complex rows are [x, x*z]. The unit clock multiplies the row by a rotation.
    a, b = primes
    sigma_complex = (2 - abs(a+b)).sqrt()
    sigma_real = (1 - abs(b.real)).sqrt()
    matrix = acb_mat([[x, x*z] for x, z in zip(clocks, primes)])
    require(abs(matrix.det()).overlaps(abs(b-a)), "independent Vandermonde determinant")
    require(abs(matrix.det()) > 0, "complex interpolation has full rank")
    require(abs(b.imag) > 0, "conditioned complex readout has full real rank")

    ratio_complex = sigma_complex/(6*arb(2).sqrt())
    ratio_real = sigma_real/6
    require(ratio_real > arb("0.088") and ratio_complex > arb("0.10048"),
            "reported strict observation floors")
    return {
        "window_input_sha256": WINDOW_SHA256,
        "rows": rows,
        "window_density": window["positive_band_aliases"]["alias_and_flavor_density"],
        "conditioned_one_complex_readout_real_coefficients": {
            "sigma_min": enclose(sigma_real),
            "max_abs_c6_per_unit_coefficient_norm_lower": enclose(ratio_real)[0],
        },
        "two_complex_readouts_complex_coefficients": {
            "sigma_min": enclose(sigma_complex),
            "max_abs_c6_per_unit_coefficient_norm_lower": enclose(ratio_complex)[0],
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=192)
    args = parser.parse_args()
    ctx.prec, ctx.threads = args.bits, 1
    print(json.dumps(certify(), indent=2))
