"""Certify winding of finite Möbius–Riesz sums on the two physical height windows."""

from argparse import ArgumentParser
from math import factorial
import json

from flint import acb, acb_poly, acb_series, arb, ctx, fmpz


# Strict physical endpoint brackets in ch39-window-first-zero-count.md.
WINDOWS = (
    ((7898843997425, 7898843997937, 2**27),
     (15797746643271, 15797746643783, 2**28)),
    ((31595677209597, 31595677211645, 2**29),
     (63191588501641, 63191588501769, 2**30)),
)
DEGREE = 32
RADIUS = arb(9) / 32


def bracket(left, right, denominator):
    return (arb(left) / denominator).union(arb(right) / denominator)


def complex_error(radius):
    tail = arb(0, radius.upper())
    return acb(tail, tail)


def riesz_expansion(cutoff, center):
    coefficients = [acb(0) for _ in range(DEGREE + 1)]
    for n in range(1, cutoff):
        mu = int(fmpz(n).moebius_mu())
        if not mu:
            continue
        log_n = -arb(n).log()
        term = mu * ((cutoff - n) * (log_n * center).exp()) / cutoff
        for k in range(DEGREE + 1):
            coefficients[k] += term
            term *= log_n
    coefficients = [value / factorial(k) for k, value in enumerate(coefficients)]
    power = RADIUS * arb(cutoff).log()
    error = cutoff * power.exp() * power**(DEGREE+1) / factorial(DEGREE+1)
    return acb_poly(coefficients), complex_error(error)


def zeta_expansion(center):
    domain = center + complex_error(arb(1))
    # Only the size of a broad enclosure is used in this Cauchy bound.
    with ctx.workprec(80):
        maximum = abs(domain.zeta()).upper()
    coefficients = acb_series([center, 1], prec=DEGREE + 1).zeta()
    assert len(coefficients) == DEGREE + 1 and maximum.is_finite()
    error = maximum * RADIUS**(DEGREE+1) / (1-RADIUS)
    return acb_poly(list(coefficients)), complex_error(error)


def counts(edges):
    results = []
    for left, right, denominator in edges:
        for k in (left, right):
            z = (arb(k)/denominator).zeta_nzeros().unique_fmpz()
            assert z is not None
            results.append(int(z))
    return results


def certify(window, cutoff, pieces):
    edges = WINDOWS[window]
    heights = [bracket(*b) for b in edges]
    center = acb(arb(3)/4, arb(58851) + (arb(1)/16 if window == 0 else arb(5)/8))
    left, right = arb(51)/100, arb(99)/100
    corners = [acb(left, heights[0]), acb(right, heights[0]),
               acb(right, heights[1]), acb(left, heights[1])]
    poly, error = riesz_expansion(cutoff, center)
    zeta_poly, zeta_error = zeta_expansion(center)
    angle = arb(0)
    modulus = []
    re_product = []
    for start, end in zip(corners, corners[1:] + corners[:1]):
        for j in range(pieces):
            low = start + (end-start)*j/pieces - center
            high = start + (end-start)*(j+1)/pieces - center
            segment = acb(low.real.union(high.real), low.imag.union(high.imag))
            assert abs(segment) < RADIUS
            at_start = poly(low) + error
            at_end = poly(high) + error
            on_segment = poly(segment) + error
            # One open half-plane supplies a continuous argument on the whole arc.
            assert (on_segment*at_start.conjugate()).real > 0
            angle += (at_end/at_start).arg()
            modulus.append(abs(on_segment).lower())
            re_product.append(((zeta_poly(segment) + zeta_error)*on_segment).real.lower())
    winding = (angle/(2*arb.pi())).unique_fmpz()
    assert winding is not None
    result = dict(window=window+1, cutoff=cutoff, winding=int(winding),
                  min_abs_milli_lower=int((1000*min(modulus)).lower().fmpq().floor()),
                  min_real_product_milli_lower=int((1000*min(re_product)).lower().fmpq().floor()))
    if (window, cutoff) == (0, 65536):
        assert winding == 1 and min(modulus) > arb(1)/100
    else:
        assert winding == 0 and min(re_product) > 0
    return result


def local_zero_disk():
    # Direct value and derivative, independently of the contour polynomials.
    x = 65536
    center = acb(arb(5600923649)/10**10, arb(588509973831284)/10**10)
    radius = arb(1)/10**8
    assert center.real-radius > arb(51)/100 and center.real+radius < arb(99)/100
    lo, hi = [bracket(*b) for b in WINDOWS[0]]
    assert lo < center.imag-radius and center.imag+radius < hi
    value, derivative = acb(0), acb(0)
    for n in range(1, x):
        mu = int(fmpz(n).moebius_mu())
        if mu:
            log_n = -arb(n).log()
            term = mu * (x-n) * (log_n*center).exp() / x
            value += term
            derivative += term*log_n
    # Every term has |n^(-s)| <= 1 on this disk.
    remainder = x * arb(x).log()**2 * radius**2 / 2
    assert abs(value) + remainder < abs(derivative)*radius
    return dict(center_real='5600923649/10^10', center_imag='588509973831284/10^10',
                radius='1/10^8', zeros_with_multiplicity=1)


def main():
    if not __debug__:
        raise RuntimeError('run without -O so every interval comparison is checked')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--bits', type=int, default=128)
    parser.add_argument('--pieces', type=int, default=128)
    args = parser.parse_args()
    if args.bits < 80 or args.pieces < 1:
        parser.error('use at least 80 bits and a positive subdivision count')
    ctx.prec = args.bits
    ctx.cap = DEGREE+1
    results = [counts(pair) for pair in WINDOWS]
    assert results == [[76289]*4, [76290,76290,76291,76291]]
    cases = [certify(w,x,args.pieces) for w,x in [(0,256),(0,65536),(1,65536)]]
    print(json.dumps(dict(bits=ctx.prec, pieces_per_edge=args.pieces,
                          endpoint_counts=results, contours=cases, disk=local_zero_disk()), indent=2))


if __name__ == '__main__':
    main()
