"""Enumerate the least common divisor seed at a specified Robin frame depth.

Run python3 robin-cover-seeds.py 64 for the support bound, or append
--exhaustive to visit every integer with nonincreasing prime exponents.
Use --ray-bound 1/12 to certify a margin for all rays starting at depths 3..64.
Run python3 robin-cover-seeds.py 64 --ray-minimum to certify their unique minimum.
Use --zero-cutoff for a safe number of common zero frames at the given depth.
Use --prime-cap Z to bound the minimum over the smooth rays at this depth.
An optional --prefix H selects a base-64 prefix including its leading sentinel.
All threshold and divisor-ratio comparisons use rational arithmetic.
"""

import argparse
from fractions import Fraction
from heapq import heapify, heappop, heappush
from math import floor, isqrt, lcm
from pathlib import Path
from runpy import run_path

intervals = run_path(str(Path(__file__).with_name("robin-three-frame-certificate.py")))


def ruler_enclosure(exponent, bits):
    """Enclose the Robin reference at 2**exponent to width below 2**-bits."""
    precision = bits + 8
    target = Fraction(1, 1 << bits)
    while True:
        c_lo, c_hi = intervals["robin_constant"](precision)
        log_bounds = intervals["log_bounds"]
        two_lo, two_hi = log_bounds(Fraction(2), precision)
        lo = c_lo * log_bounds(exponent * two_lo, precision)[0]
        hi = c_hi * log_bounds(exponent * two_hi, precision)[1]
        lo, hi = intervals["dyadic_enclosure"](lo, hi, precision)
        if hi - lo < target:
            return lo, hi
        precision *= 2


def initial_primes(limit):
    """Primes whose primorial is at most the inclusive search limit."""
    primes = []
    product = 1
    candidate = 2
    while product * candidate <= limit:
        root = isqrt(candidate)
        if all(candidate % prime for prime in primes if prime <= root):
            primes.append(candidate)
            product *= candidate
        candidate = 3 if candidate == 2 else candidate + 2
    return primes


def support_forms(limit, primes, base, base_sigma):
    """Start at the primorial and add weakly decreasing extra exponents."""
    stack = [(base, base_sigma, 0, limit.bit_length() - 1)]
    while stack:
        n, sigma, index, max_extra = stack.pop()
        yield n, sigma
        if index == len(primes):
            continue
        prime = primes[index]
        other_sigma = sigma // (prime + 1)
        child = n
        power_sum = prime + 1
        for extra in range(1, max_extra + 1):
            child *= prime
            if child > limit:
                break
            power_sum = prime * power_sum + 1
            stack.append((child, other_sigma * power_sum, index + 1, extra))


def scan(limit, threshold=None, exhaustive=False, odd_only=False):
    """Return visit count, smallest maximizer, maximum ratio, and least passing seed."""
    # Multiplying an odd primorial by 2 gives the corresponding full primorial.
    primes = initial_primes(2 * limit)[1:] if odd_only else initial_primes(limit)
    base = base_sigma = totient = 1
    for prime in primes:
        base *= prime
        base_sigma *= prime + 1
        totient *= prime - 1
    visited = best_n = best_sigma = 1
    least = 1 if threshold is not None and 1 > threshold else None
    while primes:
        # Every finite divisor ratio on this support is strictly below base/totient.
        if not exhaustive and (
            base * best_n <= best_sigma * totient
            and (threshold is None or base * threshold.denominator <= threshold.numerator * totient)
        ):
            break
        for n, sigma in support_forms(limit, primes, base, base_sigma):
            visited += 1
            left, right = sigma * best_n, best_sigma * n
            if left > right or (left == right and n < best_n):
                best_n, best_sigma = n, sigma
            if threshold is not None and (least is None or n < least):
                if sigma * threshold.denominator > n * threshold.numerator:
                    least = n
        prime = primes.pop()
        base //= prime
        base_sigma //= prime + 1
        totient //= prime - 1
    return visited, best_n, Fraction(best_sigma, best_n), least


def weighted_seed(depth, threshold):
    """Bound t-ceil(log_64 least_seed) using exact integer weights and divisor ratios."""
    if type(depth) is not int or depth < 1:
        raise ValueError("the depth must be a positive integer")
    if not isinstance(threshold, (Fraction, int)):
        raise ValueError("the threshold must be rational")
    scale = 12*depth + 1
    cap = 1 << (6*depth)
    budget = scale*depth + 6*depth
    # At each exact weight keep (sigma(n), n), choosing the smaller n on ties.
    # A least qualifying seed uses an initial prime support: replacing a prime
    # by a missing smaller prime reduces n and increases the divisor ratio.
    states = {0: (1, 1)}
    for p in initial_primes(cap):
        weight = ((p**scale - 1).bit_length() + 5) // 6
        following = states.copy()
        for used, (sigma, n) in states.items():
            product, divisor_sum = n, 1
            for total in range(used + weight, budget + 1, weight):
                product *= p
                divisor_sum = p*divisor_sum + 1
                numerator = sigma * divisor_sum
                previous = following.get(total)
                if previous is not None:
                    difference = numerator*previous[1] - previous[0]*product
                    if difference < 0 or (difference == 0 and product >= previous[1]):
                        continue
                following[total] = numerator, product
        states = following

    for weight in sorted(states):
        sigma, n = states[weight]
        if sigma*threshold.denominator <= n*threshold.numerator:
            continue
        # Each n<=cap has at most 6t prime factors, counted with multiplicity.
        # Thus every passing seed has log_64(n) > weight/scale - 1/2.
        min_frames = (2*weight - scale) // (2*scale) + 1
        upper = max(0, depth - min_frames)
        if n > cap:
            return weight, None, 0, upper
        actual_frames = ((n - 1).bit_length() + 5) // 6
        return weight, n, depth - actual_frames, upper
    return None, None, 0, 0


def ray_bound(depth, requested, exhaustive):
    """Certify a uniform margin using finite raw levels and the odd-part tail."""
    cap = (1 << (6 * depth + 1)) - 1
    _, _, odd_max, _ = scan(cap, exhaustive=exhaustive, odd_only=True)
    tail = depth + 1
    while True:
        tail_gap = ruler_enclosure(6 * tail, depth)[0] - 2 * odd_max
        if tail_gap > requested:
            break
        tail += 1
    worst = tail_gap
    bottleneck = tail
    for level in range(3, tail):
        cap = (1 << (6 * level + 1)) - 1
        _, _, maximum, _ = scan(cap, exhaustive=exhaustive)
        gap = ruler_enclosure(6 * level, depth)[0] - maximum
        if gap < worst:
            worst, bottleneck = gap, level
    print(f"starting_depths=3..{depth}  infinite_tail_from={tail}  bottleneck={bottleneck}")
    print(f"lower_gap={worst}  requested={requested}  certified={worst > requested}")
    return worst > requested


def zero_cutoff(depth, exhaustive=False):
    """Enclose exp(M_s/C)/ln(64) and return a safe additional frame count."""
    _, _, odd_max, _ = scan(2 * 64**depth - 1, exhaustive=exhaustive, odd_only=True)
    maximum = 2 * odd_max
    bits = 32
    while True:
        c_lo, c_hi = intervals["robin_constant"](bits)
        h_lo, h_hi = intervals["log_bounds"](Fraction(64), bits)
        x_lo, x_hi = intervals["dyadic_enclosure"](maximum / c_hi, maximum / c_lo, bits)
        term_lo = term_hi = sum_lo = sum_hi = Fraction(1)
        order = 0
        while True:
            order += 1
            term_lo *= x_lo / order
            term_hi *= x_hi / order
            sum_lo += term_lo
            sum_hi += term_hi
            # After the first omitted term all successive ratios are at most 1/2.
            tail = 2 * term_hi * x_hi / (order + 1)
            if 2 * x_hi <= order + 2 and tail < Fraction(1, 1 << bits):
                break
        lo, hi = intervals["dyadic_enclosure"](sum_lo / h_hi, (sum_hi + tail) / h_lo, bits)
        if hi - lo < Fraction(1, 4):
            return lo, hi, max(0, floor(hi) + 1 - depth)
        bits *= 2


def ray_minimum(exhaustive=False):
    """Certify the minimum over 3 <= t <= 64 and every zero extension k >= 0."""
    bits = 64
    # Use the least maximizer on the raw level 63 as the candidate witness.
    level = 63
    start = 64**level
    _, witness, ratio, _ = scan(2 * start - 1, exhaustive=exhaustive)
    if witness < start:
        raise ValueError("the candidate is outside the raw level")
    low, high = intervals["ruler_bounds"](witness, bits)[0]
    low, high = intervals["dyadic_enclosure"](low - ratio, high - ratio, bits)
    if low <= Fraction(9, 100):
        raise ValueError("the witness margin does not certify 9/100")

    # Every odd part stays fixed under a zero extension and is < 2 * 64**64.
    # At all total depths d >= 66, the ruler increases and D(n) < 2 D(odd(n)).
    _, _, odd_max, _ = scan(2 * 64**64 - 1, exhaustive=exhaustive, odd_only=True)
    tail_gap = ruler_enclosure(6 * 66, bits)[0] - 2 * odd_max
    if tail_gap <= high:
        raise ValueError("the infinite tail is not separated from the witness")

    for depth in range(3, 66):
        first = 64**depth
        cap = 2 * first - 1
        while cap >= first:
            _, record, ratio, _ = scan(cap, exhaustive=exhaustive)
            left = max(first, record)
            # Throughout [left, cap], D(n) <= D(record). The ruler increases
            # strictly, so in the witness block only its left endpoint can tie.
            if record != witness:
                (ruler_low, _), *_ = intervals["ruler_bounds"](left, bits)
                if ruler_low - ratio <= high:
                    raise ValueError(f"the block starting at {left} is not separated")
            cap = left - 1

    extensions = []
    for k in range(level - 3 + 1):
        if witness % 64**k:
            break
        extensions.append((level - k, k))
    print(f"starting_depths=3..64  unique_minimizer={witness}  (t,k)={extensions}")
    print(f"margin_enclosure=[{low}, {high}]  requested=9/100  certified=True")
    print(f"infinite_tail_from=66  tail_lower_gap={tail_gap}")


def smooth_cell(depth, cap, prefix):
    if prefix < 1 or (prefix.bit_length() - 1) % 6:
        raise ValueError("prefix must be a base-64 address with leading digit 1")
    prefix_depth = (prefix.bit_length() - 1) // 6
    if depth < prefix_depth or depth < 3:
        raise ValueError("depth must be at least 3 and contain the prefix")
    if cap is not None and cap < 2 * prefix + 1:
        raise ValueError("this construction needs prime cap >= 2*prefix+1")
    width = 64**(depth - prefix_depth)
    start = prefix * width
    stop = start + width
    reserve = 1 << (2 * (stop.bit_length() + 7).bit_length())
    if width < 2 * reserve:
        raise ValueError("prefix cell is too narrow for the monotonicity reserve")

    primes = initial_primes(2 * (stop - 1))
    if cap is not None:
        primes = [p for p in primes if p <= cap]
    return width, start, stop, reserve, primes


def place_seed(seed, width, start):
    base = seed << ((width // seed).bit_length() - 1)
    return base * ((start + base - 1) // base)


def smooth_layer_bracket(depth, cap, prefix):
    """Bound all cap-smooth rays in the prefix and evaluate one minimizing parent."""
    width, start, stop, reserve, primes = smooth_cell(depth, cap, prefix)
    euler_product = Fraction(1)
    for prime in primes:
        euler_product *= Fraction(prime, prime - 1)

    running_lcm = 1
    selected_lcm = 1
    previous = 1
    for prime in primes:
        for n in range(previous + 1, prime + 1):
            running_lcm = lcm(running_lcm, n)
        if reserve * running_lcm > width:
            break
        selected_lcm = running_lcm
        previous = prime
    parent = place_seed(reserve * selected_lcm, width, start)
    assert start <= parent < stop and parent % reserve == 0

    # Keep an absolute error below 1/sqrt(depth) for each outward-rounded end.
    precision = depth.bit_length() + 16
    while True:
        start_lo, start_hi = intervals["ruler_bounds"](start, precision)[0]
        parent_lo, parent_hi = intervals["ruler_bounds"](parent, precision)[0]
        if max(start_hi - start_lo, parent_hi - parent_lo)**2 * depth <= 1:
            break
        precision *= 2
    ratio = intervals["divisor_ratios"](parent)[0]
    return previous, primes[-1], parent, start_lo - euler_product, parent_hi - ratio


def marginal_layer_bracket(depth, cap, prefix):
    """Enclose the whole layer using one parent built from marginal divisor gains."""
    from flint import arb, ctx

    width, start, stop, reserve, primes = smooth_cell(depth, cap, prefix)
    bits = stop.bit_length()
    scale = 2 * bits**3
    with ctx.workprec(max(160, 2 * scale.bit_length() + 32)):
        def key(prime, power_sum):
            # log(1+1/power_sum)/log(prime) < 1/power_sum for odd primes.
            if power_sum >= scale:
                return 0
            value = scale * (1 + arb(1) / power_sum).log() / arb(prime).log()
            rounded = int(value.lower().floor().unique_fmpz())
            if not (value - rounded < 2):
                raise ArithmeticError("insufficient accuracy for the marginal gain")
            return rounded

        # Each heap entry represents the next exponent of one odd prime.
        queue = [(-key(p, p), p, p, p) for p in primes if p != 2]
        heapify(queue)
        seed = 1
        ratio = arb(1)
        while queue:
            neg_key, prime, power, power_sum = heappop(queue)
            if reserve * seed * prime > width:
                break
            seed *= prime
            ratio *= 1 + arb(1) / power_sum
            power *= prime
            if power <= stop:
                power_sum += power
                next_key = min(-neg_key, key(prime, power_sum))
                heappush(queue, (-next_key, prime, power, power_sum))
        else:
            raise ArithmeticError("odd prime powers did not fill the layer budget")

        parent = place_seed(reserve * seed, width, start)
        log_stop = arb(stop).log()
        log_seed = arb(seed).log()
        delta = (-neg_key * (log_stop - log_seed) + 2 * (log_stop + log_seed)) / scale
        c = arb.const_euler().exp()
        low = c * arb(start).log().log() - 2 * ratio * delta.exp()
        # seed divides the odd part. Even if placement adds odd factors, this
        # smaller ratio gives a valid upper bound at the actual parent.
        power_of_two = parent & -parent
        high = c * arb(parent).log().log() - (2 - arb(1) / power_of_two) * ratio
        return (seed, parent, Fraction(str(low.lower().fmpq())),
                Fraction(str(high.upper().fmpq())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", type=int)
    parser.add_argument("--exhaustive", action="store_true", help="visit every normal form")
    rays = parser.add_mutually_exclusive_group()
    rays.add_argument("--ray-bound", type=Fraction, help="verify a rational all-ray margin")
    rays.add_argument("--zero-cutoff", action="store_true",
                      help="certify a common zero suffix after which all rays are positive")
    rays.add_argument("--ray-minimum", action="store_true",
                      help="certify the unique minimum for starting depths 3..64")
    rays.add_argument("--prime-cap", type=int, metavar="Z",
                      help="bound the minimum on rays with largest parent prime at most Z")
    rays.add_argument("--weighted-seed", action="store_true",
                      help="bound common-seed coverage to at most one frame by integer weights")
    parser.add_argument("--seed-threshold", metavar="RATIO", type=Fraction,
                        help="use a rational calibration threshold with --weighted-seed")
    parser.add_argument("--marginal", action="store_true",
                        help="select the parent by marginal divisor gains, optionally with --prime-cap")
    parser.add_argument("--prefix", type=int, metavar="H",
                        help="sentinel-prefixed integer for the --prime-cap cell")
    args = parser.parse_args()
    if args.seed_threshold is not None and not args.weighted_seed:
        parser.error("--seed-threshold requires --weighted-seed")
    if args.weighted_seed:
        if args.depth < 1 or args.exhaustive or args.marginal or args.prefix is not None:
            parser.error("--weighted-seed takes a positive depth and an optional --seed-threshold")
        threshold = args.seed_threshold
        if threshold is None:
            threshold = ruler_enclosure(6 * args.depth + 1, args.depth)[1]
        weight, seed, low, high = weighted_seed(args.depth, threshold)
        print(f"depth={args.depth}  strict_threshold={threshold}  least_passing_weight={weight}")
        print(f"qualifying_seed={seed}  J in [{low}, {high}]")
        return
    if args.marginal and (args.exhaustive or args.zero_cutoff or args.ray_minimum
                          or args.ray_bound is not None):
        parser.error("--marginal selects its own layer reader")
    if args.prefix is not None and args.prime_cap is None and not args.marginal:
        parser.error("--prefix requires --prime-cap or --marginal")
    if args.prime_cap is not None or args.marginal:
        if args.exhaustive:
            parser.error("--prime-cap constructs one parent per layer")
        try:
            prefix = 1 if args.prefix is None else args.prefix
            if args.marginal:
                seed, parent, lo, hi = marginal_layer_bracket(args.depth, args.prime_cap, prefix)
                print(f"odd_seed={seed}  parent={parent}")
            else:
                p_min, p_max, parent, lo, hi = smooth_layer_bracket(args.depth, args.prime_cap, prefix)
                print(f"lcm_prime={p_min}  primorial_prime={p_max}  parent={parent}")
        except ValueError as error:
            parser.error(str(error))
        print(f"layer_ray_minimum in [{lo}, {hi}]")
        if lo > 0:
            print("all selected rays are strictly positive")
        elif hi < 0:
            print(f"strict negative certificate at {parent}")
        else:
            print("interval includes zero")
        return
    if args.depth < 3:
        parser.error("depth must be at least 3")
    if args.zero_cutoff:
        lo, hi, cutoff = zero_cutoff(args.depth, args.exhaustive)
        print(f"depth={args.depth}  transition_enclosure=[{lo}, {hi}]  safe_zero_frames={cutoff}")
        return
    if args.ray_minimum:
        if args.depth != 64:
            parser.error("the minimum certificate covers starting depths 3..64")
        ray_minimum(args.exhaustive)
        return
    if args.ray_bound is not None:
        if args.ray_bound < 0:
            parser.error("ray bound must be nonnegative")
        if not ray_bound(args.depth, args.ray_bound, args.exhaustive):
            raise SystemExit(1)
        return
    lo, upper = ruler_enclosure(6 * args.depth + 1, args.depth)
    count, best, ratio, least = scan(1 << (6 * args.depth), upper, args.exhaustive)
    # (n - 1).bit_length() is the exact ceiling of log2(n), also for n=1.
    level = 0 if least is None else args.depth - ((least - 1).bit_length() + 5) // 6
    print(f"depth={args.depth}  visited={count}  layer_enclosure=[{lo}, {upper}]")
    print(f"maximizer={best}  max_ratio={ratio}")
    print(f"least_seed={least}  J={level}")


if __name__ == "__main__":
    main()
