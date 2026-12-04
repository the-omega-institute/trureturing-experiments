"""Check prime-power occupancy and the RH error budget of a norm-five log clock.

All cuts are open on the left and closed on the right. A word is selected by
its initial phase. The remaining entries describe the same sample after known
rotor steps and do not require those dilated scales to be prime powers.
"""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from math import isqrt

from flint import arb, ctx

ctx.prec = 192
beta = (arb.pi() - (arb(4)/3).atan()) / (2*arb.pi())
period = arb(5).log()/beta
constant = arb(7)/8


def floor_certified(value):
    integer = value.floor().unique_fmpz()
    assert integer is not None, value
    return int(integer)


def boundaries(scale, length):
    phases = []
    for step in range(length):
        for quarter in range(4):
            unwrapped = arb(quarter)/4 - step*beta
            phases.append(unwrapped-floor_certified(unwrapped))
    phases.sort(key=float)
    phases.append(arb(1))
    assert phases[0] == 0
    assert all(a < b for a,b in zip(phases,phases[1:]))
    return [scale*(phase*period).exp() for phase in phases]


def prime_table(upper):
    sieve = bytearray([1]) * (upper + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(upper) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((upper-p*p)//p + 1)
    return sieve


def prime_power_sample(scale):
    maximum = floor_certified(scale*period.exp())
    prime = prime_table(maximum)
    samples = []
    for p in range(2,maximum+1):
        if prime[p]:
            n = p
            while n<=maximum:
                if n>scale:
                    samples.append((n,p))
                n *= p
    return sorted(samples)


def occupied_range(scale, last_full, missing, expected_count):
    observations = prime_power_sample(scale)
    samples = [n for n,_ in observations]
    assert len(samples) == expected_count
    for length in (last_full,last_full+1):
        cuts = [floor_certified(v) for v in boundaries(scale,length)]
        indices = [bisect_right(samples,x) for x in cuts]
        empty = [(a+1,b) for a,b,l,r in zip(cuts,cuts[1:],indices,indices[1:]) if l==r]
        assert empty == ([] if length==last_full else [missing])
    cuts = boundaries(scale,last_full)
    offsets = [bisect_right(samples,floor_certified(x)) for x in cuts]
    masses = [sum((arb(p).log()/n for n,p in observations[i:j]),arb(0))
              for i,j in zip(offsets,offsets[1:])]
    total_mass = sum(masses,arb(0))
    differences = [mass/total_mass - (b/a).log()/period
                   for a,b,mass in zip(cuts,cuts[1:],masses)]
    variation = sum(map(abs,differences),arb(0))/2
    lower,upper = ("0.03443967","0.03443968") if scale==5000 else ("0.05313861","0.05313863")
    assert arb(lower)<variation<arb(upper)
    print("Measured probability TV at length",last_full,variation.str(14))
    print(scale,expected_count,"prime powers;",4*last_full,"occupied words at length",last_full,
          "; first missing integer interval",missing)



def higher_power_only_cells(scale, length, primes, higher_powers):
    """Return cells containing prime powers but no prime from the same sample."""
    cuts = [floor_certified(x) for x in boundaries(scale, length)]
    cells = []
    for left, right in zip(cuts, cuts[1:]):
        if bisect_right(primes, left) != bisect_right(primes, right):
            continue
        start = bisect_right(higher_powers, left)
        end = bisect_right(higher_powers, right)
        if start < end:
            cells.append((left + 1, right, higher_powers[start:end]))
    return cells


def distinguish_prime_powers(scale, first_length, expected_cell):
    sample = prime_power_sample(scale)
    primes = [n for n, p in sample if n == p]
    higher_powers = [n for n, p in sample if n != p]
    # Each step refines every cell. Its child containing a higher power retains
    # the absence of primes, so checking adjacent lengths establishes firstness.
    assert not higher_power_only_cells(scale, first_length - 1, primes, higher_powers)
    assert higher_power_only_cells(scale, first_length, primes, higher_powers) == [expected_cell]
    print(scale, "first cell with only higher powers at length", first_length, expected_cell)


def prime_weight_lower_bound(left, right, mangoldt_lower):
    # For each j >= 2, at most 1 + (right-left)/(j left^(1-1/j)) integer
    # jth roots contribute. Each contributes at most log(right)/j.
    log_right = right.log()
    higher_weight = log_right * (
        (right - left) / left.sqrt() + (log_right / arb(2).log()).log()
    )
    return mangoldt_lower - higher_weight


def rh_lower_masses(scale,length, primes_only=False):
    cuts = boundaries(scale,length)
    errors = [constant*x.sqrt()*x.log()**2 for x in cuts]
    bounds = []
    for a, b, error_a, error_b in zip(cuts, cuts[1:], errors, errors[1:]):
        lower = b - a - error_a - error_b
        if primes_only:
            lower = prime_weight_lower_bound(a, b, lower)
        bounds.append(lower)
    return bounds


def check_last_prime_witness():
    scale, length = 10**12, 478
    cuts = boundaries(scale, length)
    lower = rh_lower_masses(scale, length, primes_only=True)
    undecided = [i for i, value in enumerate(lower) if not value > 0]
    assert len(undecided) == 1
    index = undecided[0]
    prime = 1960285590217
    assert cuts[index] < prime <= cuts[index + 1]
    assert all(prime % divisor for divisor in range(2, isqrt(prime) + 1))
    print("1911 length-478 cells pass the prime weight bound; the last contains", prime)


def verify():
    occupied_range(5000,92,(7130,7147),39578)
    occupied_range(10000,329,(12856,12888),74751)
    for scale,last_full in ((10**6,2),(10**8,7),(10**10,83),(10**12,477)):
        assert all(x>0 for x in rh_lower_masses(scale,last_full))
        assert any(x<0 for x in rh_lower_masses(scale,last_full+1))
        print(scale,"endpoint bounds certify all",4*last_full,"words at length",last_full)
    check_last_prime_witness()
    distinguish_prime_powers(5000, 457, (6230, 6245, [79**2]))
    distinguish_prime_powers(10000, 335, (12166, 12196, [23**3]))
    prime_bounds = rh_lower_masses(10**12, 477, primes_only=True)
    assert all(amount > 267496534 for amount in prime_bounds)
    print("All 1908 length-477 cells have prime log weight above 267496534.")
    assert arb("4.56686463") < period < arb("4.56686464")


def integer_cuts(scale, length):
    """Use right-closed intervals, including a boundary atom in the preceding cell."""
    return [floor_certified(end) for end in boundaries(scale, length)]


def weight_prefix(cuts):
    """Cumulative von Mangoldt log mass and support count on (cuts[0], cuts[-1]]."""
    assert all(a < b for a, b in zip(cuts, cuts[1:]))
    upper = cuts[-1]
    sieve = prime_table(upper)
    mass = [arb(0) for _ in cuts]
    count = [0] * len(cuts)
    p = sieve.find(b"\x01", 2)
    while p != -1:
        weight = arb(p).log()
        n = p
        while n <= upper:
            if n > cuts[0]:
                cell = bisect_left(cuts, n)
                mass[cell] += weight/n
                count[cell] += 1
            n *= p
        p = sieve.find(b"\x01", p+1)
    for i in range(1, len(cuts)):
        mass[i] += mass[i-1]
        count[i] += count[i-1]
    return {cut: (value, total) for cut, value, total in zip(cuts, mass, count)}


def folded_distribution(cuts, prefix):
    initial, final = prefix[cuts[0]], prefix[cuts[-1]]
    total = final[0] - initial[0]
    weights = [(prefix[b][0]-prefix[a][0])/total for a, b in zip(cuts, cuts[1:])]
    return weights, final[1]-initial[1]


def verify_two_turns():
    # Bounds for the reported decimals, expressed as integer billionths.
    expected = {1: (500381601, 923879532), 8: (502425242, 997484208),
                32: (507687399, 999819918), 92: (517473565, 999987677),
                93: (517510537, 999987677)}
    lengths = tuple(expected)
    scales = (arb(5000), 5000*period.exp())
    grids = [integer_cuts(scale, lengths[-1]) for scale in scales]
    assert grids[0][-1] == grids[1][0]
    prefix = weight_prefix(grids[0] + grids[1][1:])
    for length in lengths:
        first, first_count = folded_distribution(integer_cuts(scales[0], length), prefix)
        second, second_count = folded_distribution(integer_cuts(scales[1], length), prefix)
        success = arb(1)/2 + sum((abs(x-y) for x,y in zip(first,second)), arb(0))/4
        endpoints = boundaries(arb(1), length)
        gaps = [(b/a).log()/period for a,b in zip(endpoints,endpoints[1:])]
        # Some geometric gaps tie. A hull of the largest lower and upper endpoints
        # encloses the maximum even when no comparison can resolve those ties.
        longest = gaps[0]
        for gap in gaps[1:]:
            longest = longest.max(gap)
        margin = (arb.pi()*longest/2).cos()
        assert (first_count, second_count) == (39578, 2753443)
        for value, floor in zip((success, margin), expected[length]):
            assert floor < value * 10**9 < floor + 1
        print(length, first_count, second_count, success.str(13), margin.str(13))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the interval certificates.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--two-turns", action="store_true",
                        help="check sheet classification and signed-reference margins on two turns")
    if parser.parse_args().two_turns:
        verify_two_turns()
    else:
        verify()
