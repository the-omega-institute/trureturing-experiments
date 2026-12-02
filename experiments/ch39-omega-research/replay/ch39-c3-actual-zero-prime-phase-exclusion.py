#!/usr/bin/env python3
"""Reproduce the C3 counts and the two-prime separation through height 1000."""

from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


PRIMES = (2, 3)
HEIGHT_LIMIT = 1000
DYADIC = 2**64
SOURCES = {
    "ch39-nineteen-lattice-shells.py":
        "0e86125c3515d7faddb093857bd0dde465ef10fe619dd322b8da97fb3cce3b93",
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load_source(name):
    path = Path(__file__).resolve().with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def check_shell_and_arcs():
    shell = load_source("ch39-nineteen-lattice-shells.py")["shell"]
    points = set(shell(867))
    require(len(points) == 19, "shell size")
    require({(y, z, x) for x, y, z in points} == points, "cyclic closure")
    require([point for point in points if point[0] == point[1] == point[2]]
            == [(17, 17, 17)], "cyclic fixed points")

    real_numerators = (745, 505, 465)
    radicands = [867**2 - x**2 for x in real_numerators]
    require(all((2*x) % 867 != 0 for x in real_numerators), "root-of-unity exclusion")
    for i, radicand in enumerate(radicands):
        for other in radicands[i+1:]:
            require(isqrt(radicand * other)**2 != radicand * other, "distinct quadratic fields")
    print("C3 multiplicities: (7, 6, 6); distinct arc fields and infinite orders checked")


def nearest_integer(value):
    result = (value + arb(1)/2).floor().unique_fmpz()
    require(result is not None, "rounding must be certified")
    return int(result)


def odd_heights(slope, pi):
    require(slope > 0, "positive odd-lift slope")
    last_index = nearest_integer(HEIGHT_LIMIT * slope / (2*pi))
    heights = [(odd, odd*pi/slope) for odd in range(1, 2*last_index + 2, 2)]
    require(heights[-2][1] < HEIGHT_LIMIT < heights[-1][1], "candidate window endpoints")
    return heights


def check_height_gap(pi, slopes):
    heights2, heights3 = [odd_heights(slope, pi) for slope in slopes]
    require((len(heights2), len(heights3)) == (213, 342), "candidate list sizes")
    closest = (233, 375)
    for m, height2 in heights2:
        for n, height3 in heights3:
            gap = abs(height2-height3)
            if (m, n) == closest:
                require(arb("0.0010812670978") < gap < arb("0.0010812670982"),
                        "unique nearest odd-lift spacing")
            else:
                require(gap > arb("0.0109"), f"other odd-lift pair {m},{n}")
    bound = arb("0.0010812670978") / (2*sum(1/slope for slope in slopes))
    require(bound > arb("0.00044369"), "uniform phase-error lower bound")
    print("odd-lift candidates (213, 342); closest odd pair (233, 375)")
    print("height gap in (0.0010812670978, 0.0010812670982)")
    print("through height 1000, maximum phase error > 0.00044369 rad when d != 0")


def enclose_height(proposal):
    scaled = proposal * DYADIC
    return tuple(arb(x) / DYADIC for x in (
        scaled.lower().floor().unique_fmpz(), scaled.upper().ceil().unique_fmpz()
    ))


def phase_errors(height, pi, beta, prime_logs):
    d = height * beta / (2*pi)
    d -= nearest_integer(d)
    require(-arb(1)/2 < d < arb(1)/2 and (d > 0 or d < 0), "strict difference-clock branch")
    target_shift = pi*d + (pi/2 if d > 0 else -pi/2)
    errors = []
    for log_prime in prime_logs:
        raw = height*log_prime + target_shift
        residual = raw - 2*pi*nearest_integer(raw/(2*pi))
        require(abs(residual) < pi, "strict circular error branch")
        errors.append(abs(residual))
    return d, errors


def check_actual_zeros(pi, beta, prime_logs):
    hardy_sign = load_source("ch39-two-fixed-mass-actual-zeros.py")["hardy_sign"]
    left_count, right_count = arb(1).zeta_nzeros(), arb(HEIGHT_LIMIT).zeta_nzeros()
    require(left_count.is_exact() and right_count.is_exact() and
            (left_count, right_count) == (0, 649), "full-strip endpoint counts")
    heights = acb.zeta_zeros(1, int(right_count.unique_fmpz()))
    require(len(heights) == 649, "number of proposed isolators")
    previous = arb(1)
    for n, proposal in enumerate(heights, 1):
        lo, hi = enclose_height(proposal.imag)
        require(lo.is_exact() and hi.is_exact() and previous < lo < hi < HEIGHT_LIMIT,
                f"ordered dyadic isolator {n}")
        require(hardy_sign(lo) == -hardy_sign(hi), f"Hardy sign change {n}")
        previous = hi
        height = lo.union(hi)
        d, (error2, error3) = phase_errors(height, pi, beta, prime_logs)
        if n == 322:
            require(arb("573.61461052675812") < height < arb("573.61461052675814"),
                    "height of minimizing ordinal")
            require(arb("-0.08291789103009") < d < arb("-0.08291789103007"),
                    "difference clock of minimizing ordinal")
            require(arb("0.07261490180657") < error2 < arb("0.07261490180658"),
                    "prime 2 error at minimizing ordinal")
            require(arb("0.03023880220331") < error3 < arb("0.03023880220332"),
                    "prime 3 error at minimizing ordinal")
        else:
            require(error2 > arb("0.111") or error3 > arb("0.111"), f"other zero {n}")
    print("N(1)=0, N(1000)=649; 649 disjoint dyadic Hardy sign changes")
    print("unique actual minimizer: ordinal 322, gamma in (573.61461052675812, 573.61461052675814)")
    print("d in (-0.08291789103009, -0.08291789103007) turns")
    print("p=2 error in (0.07261490180657, 0.07261490180658) rad")
    print("p=3 error in (0.03023880220331, 0.03023880220332) rad")
    print("each other ordinal has maximum phase error > 0.111 rad")


def main():
    ctx.prec, ctx.threads = 192, 1
    check_shell_and_arcs()
    pi = arb.pi()
    theta724, theta804 = ((1-arb(s)/1734).acos() for s in (724, 804))
    beta = theta724-theta804
    prime_logs = [arb(prime).log() for prime in PRIMES]
    check_height_gap(pi, [2*log_prime+beta for log_prime in prime_logs])
    check_actual_zeros(pi, beta, prime_logs)


if __name__ == "__main__":
    main()
