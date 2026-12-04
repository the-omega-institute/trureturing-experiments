"""Check prime-power occupancy and the RH error budget of a norm-five log clock.

All cuts are open on the left and closed on the right. A word is selected by
its initial phase. The remaining entries describe the same sample after known
rotor steps and do not require those dilated scales to be prime powers.
"""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from fractions import Fraction
from itertools import product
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


def prime_power_atoms(lower, upper):
    """Yield the prime powers and their von Mangoldt log weights on (lower, upper]."""
    sieve = prime_table(upper)
    p = sieve.find(b"\x01", 2)
    while p != -1:
        log_p = arb(p).log()
        n = p
        while n <= upper:
            if n > lower:
                yield n, log_p/n
            n *= p
        p = sieve.find(b"\x01", p+1)


def weight_prefix(cuts):
    """Cumulative von Mangoldt log mass and support count on (cuts[0], cuts[-1]]."""
    assert all(a < b for a, b in zip(cuts, cuts[1:]))
    mass = [arb(0) for _ in cuts]
    count = [0] * len(cuts)
    for n, weight in prime_power_atoms(cuts[0], cuts[-1]):
        cell = bisect_left(cuts, n)
        mass[cell] += weight
        count[cell] += 1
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


def native_seed_outputs():
    """Return twice the signed quaternions obtained at the identity."""
    trigrams = list(product((-1, 1), repeat=3))
    outputs = []
    for x, y, z in trigrams:
        for a, b, c in trigrams:
            # (1,x,y,z)(1,-a,-b,-c), before division by four.
            raw = (1+x*a+y*b+z*c, x-a-y*c+z*b, y-b-z*a+x*c, z-c-x*b+y*a)
            assert all(component % 2 == 0 for component in raw)
            outputs.append(tuple(component//2 for component in raw))
    return outputs


def prime_power_base(value):
    """Trial division suffices for the short intervals adjoining the bisectors."""
    if value < 2:
        return None
    for divisor in range(2, isqrt(value)+1):
        if value % divisor == 0:
            while value % divisor == 0:
                value //= divisor
            return divisor if value == 1 else None
    return value


def verify_native_references():
    outputs = native_seed_outputs()
    axes = {tuple(sign*2 if j == axis else 0 for j in range(4))
            for axis in range(4) for sign in (-1, 1)}
    halves = set(product((-1, 1), repeat=4))
    complete = set(outputs) | {tuple(-x for x in r) for r in outputs}
    assert len(outputs) == 64 and len(set(outputs)) == 23
    assert complete == axes | halves
    assert complete - set(outputs) == {(-2, 0, 0, 0)}
    assert sum(r in axes for r in outputs) == 32
    print("64 addresses, 23 outputs, 24 after calibrated sign reversal")

    # Both mounted arcs have cos(delta)=24/25, sin(delta)=7/25.
    # The tangent is v/(k sqrt(2)); the midpoint is (1,1,0,0)/sqrt(2).
    for k, v, targets in (
        (1, (1, -1, 0, 0), (Fraction(289, 1250), Fraction(288, 625))),
        (3, (1, -1, 4, 0), (Fraction(169, 450), Fraction(169, 450))),
    ):
        ends = [tuple(24*k*m + sign*7*t for m, t in zip((1, 1, 0, 0), v))
                for sign in (-1, 1)]
        for library, expected in zip((axes, complete), targets):
            numerator = max(min(sum(x*y for x, y in zip(r, end)) for end in ends)
                            for r in library)
            assert numerator > 0 and Fraction(numerator**2, 5000*k*k) == expected

    # A balanced tangent at a least favorable midpoint has rational projective endpoints.
    endpoints = ((3, 2, 1, 0), (2, 3, -1, 0))
    assert all(sum(x*x for x in point) == 14 for point in endpoints)
    readings = [min(sum(x*y for x, y in zip(reference, point)) for point in endpoints)
                for reference in complete]
    best = max(readings)
    assert best > 0 and Fraction(best*best, 4*14) == Fraction(2, 7)
    assert readings.count(best) == 6
    print("Global equality witness: six references attain squared margin 2/7")

    scale = arb(5000)
    neighbors = ((15649, 15661), (153623, 153641), (1507211, 1507229), (14786221, 14786227))
    for turn in (0, 1):
        distances = []
        for quarter in (1, 3):
            center = scale * (period*(turn + arb(quarter)/4)).exp()
            below = floor_certified(center)
            assert below < center < below+1
            above = below+1
            while prime_power_base(below) is None:
                below -= 1
            while prime_power_base(above) is None:
                above += 1
            assert scale*(period*turn).exp() < below < above < scale*(period*(turn+1)).exp()
            assert (below, above) == neighbors[2*turn + quarter//2]
            distances.extend([((center/below).log()/period, below),
                              ((above/center).log()/period, above)])
            print("Turn", turn, "quarter", quarter, "adjacent prime powers", below, above)
        gap, witness = min(distances, key=lambda pair: float(pair[0]))
        assert all(gap < other for other, sample in distances if sample != witness)
        angle = arb.pi()*gap
        margin = (angle.cos()+angle.sin())/arb(2).sqrt()
        assert witness == (15661, 14786221)[turn]
        rounded = (707116254243, 707106784384)[turn]
        assert rounded < margin*10**12 < rounded+1
        print("Worst-sample native margin", margin.str(15), "at", witness)


def verify_block_clock():
    """Compare emitted-symbol counts for a quarter partition with skipped ticks."""
    first = arb(1)/2 - beta  # record (0,1) emits MM
    second = beta - arb(1)/4  # record (0,2) emits S
    mean_length = 2*first + second
    fraction = 2*first/mean_length
    assert arb("0.74240291") < fraction < arb("0.74240292")

    scale = 5000
    cuts = [floor_certified(arb(scale)*(phase*period).exp())
            for phase in (arb(0), first, arb(1)/4)]
    assert cuts == [5000, 9810, 15660]
    samples = prime_power_sample(scale)
    masses = [sum((arb(p).log()/n for n, p in samples if left < n <= right), arb(0))
              for left, right in zip(cuts, cuts[1:])]
    observed = 2*masses[0]/(2*masses[0]+masses[1])
    assert arb("0.74314597") < observed < arb("0.74314598")
    print("Mystic-label fraction by emitted counts:", fraction.str(16))
    print("Measured prime-power-weighted fraction at 5000:", observed.str(16))

    large_scale = arb(10**12)
    error_rate = constant * large_scale.log()**2 / large_scale.sqrt()
    first_error, second_error = [error_rate*(2/period+cell) for cell in (first, second)]
    lower_length = mean_length - 2*first_error - second_error
    assert lower_length > 0
    error_bound = (2*(1-fraction)*first_error + fraction*second_error)/lower_length
    assert arb("0.00118431") < error_bound < arb("0.00118432")
    print("Certified error bound at 10^12:", error_bound.str(16))


def verify_memory_clock():
    """Compare a toggled event bit on one trajectory and on independent samples."""
    length = arb(1)/2 - beta
    assert arb(1)/4 < beta < arb(1)/2 and 2*beta > arb(1)/2
    tick_frequency = length / 2
    assert arb("0.07379180") < tick_frequency < arb("0.07379181")

    scale = 5000
    samples = prime_power_sample(scale)
    left = 5*scale
    right = floor_certified(scale*(period/2).exp())
    assert (left, right) == (25000, 49051)
    event = [(n, p) for n, p in samples if left < n <= right]
    assert len(event) == 2293 and (event[0][0], event[-1][0]) == (25013, 49043)
    # Compare the interval shortcut with an independently initialized observer.
    scale_ticks = [scale]
    while scale_ticks[-1] <= samples[-1][0]:
        scale_ticks.append(5*scale_ticks[-1])
    by_initial_bit = [[], []]
    for n, _ in samples:
        phase = (arb(n)/scale).log()/period
        previous = (-floor_certified(-4*(phase-beta))-1) % 4
        current = (-floor_certified(-4*phase)-1) % 4
        if (previous, current) == (0, 1):
            tick = bisect_right(scale_ticks, n) - 1
            for initial in (0, 1):
                if (tick + initial) % 2 == 1:
                    by_initial_bit[initial].append(n)
    assert by_initial_bit == [[n for n, _ in event], []]
    mass = sum((arb(p).log()/n for n, p in event), arb(0))
    total = sum((arb(p).log()/n for n, p in samples), arb(0))
    share = mass / total
    assert arb("0.14727325") < share < arb("0.14727326")
    print("Tick frequency for the quarter pair and a specified bit:", tick_frequency.str(16))
    print("First-turn weight share at 5000:", share.str(16), "from", len(event), "prime powers")

    large_scale = arb(10**12)
    rate = constant * large_scale.log()**2 / large_scale.sqrt()
    interval_error = rate * (2/period + length)
    total_error = rate * (2/period + 1)
    assert total_error < 1
    bound = (interval_error + length*total_error) / (1-total_error)
    assert arb("0.00053343") < bound < arb("0.00053344")
    print("Error bound at 10^12 for the chosen initialization:", bound.str(16))

    # Compare both bit preparations over many complete turns from the fixed scale.
    p, q = 1345, 948
    assert 1/(2*beta) - arb(p)/q > -arb(1)/q**2
    assert 1/(2*beta) - arb(p)/q < arb(1)/q**2
    log_scale = arb(scale).log()
    ratio = (-period/2).exp()
    tail = (log_scale**2/(1-ratio)
            + 2*log_scale*period*ratio/(1-ratio)**2
            + period**2*ratio*(1+ratio)/(1-ratio)**3)/arb(scale).sqrt()
    event_budget = constant*(2/period+length)*tail
    total_budget = constant*(2/period+1)*tail
    assert total_budget < q
    long_error = length/q + (event_budget+length*total_budget)/(q-total_budget)
    assert arb("0.00113458") < long_error < arb("0.00113459")
    print("Error for either bit after 948 turns at scale 5000:", long_error.str(16))


def verify_transport_reset():
    """Reset the transverse tangent before 17 ticks at each sampled log phase."""
    # Each positive detour selects an arc (left, right] in initial phase.
    ticks = 17
    endpoints = []
    for step in range(1, ticks + 1):
        for point, jump in (((1-step)*beta, 1), (arb(1)/2-step*beta, -1)):
            endpoints.append((point-floor_certified(point), jump))
    endpoints.sort(key=lambda pair: float(pair[0]))
    assert endpoints[0][0] == 0 and endpoints[0][1] == 1
    assert all(left[0] < right[0] and left[1] == -right[1]
               for left, right in zip(endpoints, endpoints[1:]))
    assert endpoints[-1][1] == -1

    data = prime_power_sample(5000)
    numbers = [n for n, _ in data]
    length = [arb(0) for _ in range(4)]
    weight = [arb(0) for _ in range(4)]
    counts = [0] * 4
    edges = [point for point, _ in endpoints] + [arb(1)]
    for left, right in zip(edges, edges[1:]):
        midpoint = (left + right)/2
        detours = 0
        for step in range(1, ticks + 1):
            phase = midpoint + step*beta
            phase -= floor_certified(phase)
            detours += int(beta < phase <= arb(1)/2)
        assert detours in (2, 3)
        start, stop = [bisect_right(numbers, floor_certified(5000*(u*period).exp()))
                       for u in (left, right)]
        length[detours] += right-left
        weight[detours] += sum((arb(p).log()/n for n, p in data[start:stop]), arb(0))
        counts[detours] += stop-start
    assert counts == [0, 0, 19685, 19893]
    share = weight[3]/sum(weight)
    assert arb("0.510261102126") < share < arb("0.510261102127")
    continuous = ticks*(arb(1)/2-beta)-2
    assert (length[3]-continuous).contains(0)
    print("17-step reset counts for the four tangent directions:", counts)
    print("Three-detour weight and phase shares:", share.str(15), continuous.str(15))

    scale = arb(10**12)
    rate = constant*scale.log()**2/scale.sqrt()
    total_error = rate*(2/period+1)
    numerator_error = rate*(2*ticks/period+continuous)
    assert total_error < 1
    error = (numerator_error+continuous*total_error)/(1-total_error)
    assert arb("0.00580793") < error < arb("0.00580794")
    print("Bound on the three-detour share error at 10^12:", error.str(15))

    even_denominator = 262624
    displacement = abs(beta - arb(92553)/even_denominator)
    central_share = 1 - even_denominator**2*displacement/2
    assert arb("0.7600420010") < central_share < arb("0.7600420011")
    print("Central phase share at the 262624-tick reset:", central_share.str(16))

    # All native scalar overlaps use doubled integer coordinates.
    raw = native_seed_outputs()
    references = set(raw) | {tuple(-v for v in item) for item in raw}
    assert len(references) == 24
    assert all(len({r[2], r[3], -r[2], -r[3]}) <= 3 for r in references)
    # The unrestricted analyzer (j+3k)/sqrt(10) has four equally spaced scores.
    scores = sorted((1, 3, -1, -3))
    assert all(right-left == 2 for left, right in zip(scores, scores[1:]))
    assert 1**2 + 3**2 == 10


def tangent_cells(ticks):
    """Visit every initial-phase cell, including its right endpoint."""
    cuts = []
    residues = [0] * 4
    detours = 0
    for step in range(1, ticks + 1):
        for point, jump in (((1-step)*beta, 1), (arb(1)/2-step*beta, -1)):
            cuts.append((point-floor_certified(point), step, jump))
        phase = step*beta
        phase -= floor_certified(phase)
        # At initial phase zero, the very first arrival is on the excluded edge.
        if step > 1:
            if beta < phase < arb(1)/2:
                detours += 1
            else:
                assert phase < beta or phase > arb(1)/2
        residues[detours % 4] |= 1 << (step-1)

    cuts.sort(key=lambda item: float(item[0]))
    right_ends = [point for point, _, _ in cuts[1:]] + [arb(1)]
    assert cuts[0][0] == 0 and cuts[0][1:] == (1, 1)
    all_ticks = (1 << ticks)-1
    original = residues.copy()
    for (left, step, jump), right in zip(cuts, right_ends):
        assert left < right
        # Crossing this cut shifts the sheet at every time from 'step' onwards.
        prefix = (1 << (step-1))-1
        suffix = all_ticks ^ prefix
        residues = [(residues[r] & prefix) | (residues[(r-jump) % 4] & suffix)
                    for r in range(4)]
        detours += jump
        yield right, tuple(group.bit_count() for group in residues), detours
    assert residues == original


def tangent_histograms(ticks):
    for right, histogram, _ in tangent_cells(ticks):
        yield right, histogram


def verify_observation_window():
    """Uniformly sample one of M consecutive observation times after a reset."""
    for ticks, expected in [(64, Fraction(23, 64)), (256, Fraction(21, 128)),
                            (1024, Fraction(79, 1024)), (4096, Fraction(231, 4096)),
                            (16384, Fraction(351, 8192))]:
        largest = 0
        for _, histogram in tangent_histograms(ticks):
            difference = sum(abs(4*n-ticks) for n in histogram)
            largest = max(largest, difference)
        distance = Fraction(largest, 8*ticks)
        assert distance == expected
        print(f"{ticks} equally likely observation times: maximum TV = {distance}")

    ticks = 4096
    scale = 5000
    data = prime_power_sample(scale)
    assert len(data) == 39578
    numbers = [n for n, _ in data]
    masses = [arb(0)] * 4
    stop = 0
    for right, counts in tangent_histograms(ticks):
        start = stop
        end = floor_certified(scale*(right*period).exp())
        stop = bisect_right(numbers, end)
        weight = sum((arb(p).log()/n for n, p in data[start:stop]), arb(0))
        for r in range(4):
            masses[r] += counts[r]*weight
    assert stop == len(data)
    total = sum(masses)
    shares = [mass/total for mass in masses]
    distance = sum(abs(share-arb(1)/4) for share in shares)/2
    assert arb("0.001097946492217") < distance < arb("0.001097946492219")
    print("4096-tick window, prime-power shares at 5000:",
          [share.str(15) for share in shares])
    print("4096-tick window, prime-power TV:", distance.str(15))

    # Condition on the two powers 5X and 25X, with X=5^6. Their weight ratio is 5:1.
    # Their phases differ by a single clock tick. Count their two parities directly.
    assert 2*beta < 1
    first_counts = [0] * 4
    moves = [0] * 4
    sheets = [0, 0]
    for tick in range(1, ticks+1):
        for seed in (0, 1):
            arrival = (tick+seed+1)*beta
            arrival -= floor_certified(arrival)
            if beta < arrival < arb(1)/2:
                sheets[seed] = (sheets[seed]+1) % 4
            else:
                assert arrival < beta or arrival > arb(1)/2
        first, second = sheets
        first_counts[first] += 1
        assert second in (first, (first+1) % 4)
        moves[first] += int(first != second)
    first_even = moves[0]+moves[2]
    second_even = moves[1]+moves[3]
    both_even = first_counts[0]+first_counts[2]-first_even
    both_odd = first_counts[1]+first_counts[3]-second_even
    assert (both_even, first_even, second_even, both_odd) == (1672, 303, 303, 1818)
    agreeing = both_even+both_odd
    for selected_second in (first_even, second_even):
        fill = (Fraction(ticks, 6)-selected_second)/agreeing
        assert 0 <= fill <= 1
    minimum = Fraction(both_even, ticks)
    maximum = Fraction(ticks-both_odd, ticks)
    independent = Fraction(6*both_even + 5*first_even + second_even, 6*ticks)
    print("Two prime powers, even outcomes (minimum, independent, maximum):",
          minimum, independent, maximum)

    # Every choice on the disagreement ticks leaves enough slack to fill the seed quota.
    assert sum(moves) <= Fraction(ticks, 6) <= ticks-sum(moves)
    largest = 0
    for transfers in product(*[(0, count) for count in moves]):
        counts = [first_counts[r]-transfers[r]+transfers[r-1] for r in range(4)]
        largest = max(largest, sum(abs(4*count-ticks) for count in counts))
    assert first_counts == [982, 1066, 993, 1055] and moves == [152, 152, 151, 151]
    assert Fraction(largest, 8*ticks) == Fraction(47, 512)
    print("Two prime powers, first-seed counts and directional disagreements:",
          first_counts, moves)
    print("Two prime powers, largest TV over all couplings:",
          Fraction(largest, 8*ticks))


def return_clock_cells(ticks):
    """Accumulate fifths of a local tick against the incoming tangent."""
    for right, arrivals, detours in tangent_cells(ticks):
        end_sheet = detours % 4
        amounts = []
        for sheet in range(4):
            departures = arrivals[sheet] + int(sheet == 0) - int(sheet == end_sheet)
            moves = detours//4 + int(sheet < end_sheet)
            assert 0 <= moves <= departures
            correction = moves if sheet%2 == 0 else -moves
            amounts.append(4*departures + correction)
        assert sum(amounts) == 4*ticks + end_sheet%2
        yield right, amounts


def verify_return_clock():
    data = prime_power_sample(5000)
    numbers = [n for n, _ in data]
    assert len(data) == 39578
    for ticks in (17, 4096):
        start = 0
        left = arb(0)
        continuous_even = arb(0)
        continuous_total = arb(0)
        sample_even = arb(0)
        sample_total = arb(0)
        per_seed = arb(0)
        all_weights = arb(0)
        cells = []
        for right, amounts in return_clock_cells(ticks):
            even = amounts[0]+amounts[2]
            total = sum(amounts)
            stop = bisect_right(numbers, floor_certified(5000*(right*period).exp()))
            weight = sum((arb(p).log()/n for n, p in data[start:stop]), arb(0))
            width = right-left
            continuous_even += width*even
            continuous_total += width*total
            sample_even += weight*even
            sample_total += weight*total
            per_seed += weight*even/total
            all_weights += weight
            cells.append((width, even, total))
            left, start = right, stop
        assert start == len(data)
        target = continuous_even/continuous_total
        pooled = sample_even/sample_total
        separately = per_seed/all_weights
        expected = {17: ("0.627118743795634", "0.626339985296654", "0.626910486309784"),
                    4096: ("0.520066177969304", "0.519667931106279", "0.519667974245970")}
        for value, approximate in zip((target, pooled, separately), expected[ticks]):
            assert abs(value-arb(approximate)) < arb("1e-15")
        print(f"{ticks}-tick even residence (continuous, pooled primes, per seed):",
              target.str(15), pooled.str(15), separately.str(15))

        if ticks == 17:
            # Integrate the centered step function against the Chebyshev error.
            # Both interval endpoints and all interior jumps are charged exactly once.
            centered = [even-target*total for _, even, total in cells]
            # Keep the scale-dependent square-root bound at each individual cut.
            log_scale = arb(10**12).log()
            def at_cut(u):
                s = log_scale + period*u
                factor = constant*(-s/2).exp()
                error = factor*s**2
                primitive = -2*factor*(s**2+4*s+8)/period
                return error, primitive

            position = arb(0)
            left_error, previous_primitive = at_cut(position)
            boundary = abs(centered[0])*left_error
            interior = arb(0)
            for k, ((width, _, _), value) in enumerate(zip(cells, centered)):
                position += width
                error, primitive = at_cut(position)
                interior += abs(value)*(primitive-previous_primitive)
                jump = abs(centered[k+1]-value) if k+1 < len(cells) else abs(value)
                boundary += jump*error
                previous_primitive = primitive
            base_error, base_primitive = at_cut(0)
            end_error, end_primitive = at_cut(1)
            mass_error = (base_error+end_error)/period + end_primitive-base_primitive
            assert mass_error < 1
            bound = (boundary/period+interior)/(4*ticks*(1-mass_error))
            assert arb("0.0007554419564") < bound < arb("0.0007554419565")
            print("17-tick RH error bound at 10^12:", bound.str(15))

    # The rational apertures on this curve keep the sum of all four detour rates fixed.
    x = Fraction(225, 4)
    y = Fraction(4425, 8)
    assert y*y == x*(x*x-4*x+2500)
    u = (x-50)/(2*(x+50))
    w = 8*x/y
    assert (u, w) == (Fraction(1, 34), Fraction(48, 59))
    assert 13*u*u*w*w+8*u*u+3*w*w == 2
    rates = [(1-z*z)/(1+z*z) for z in (Fraction(0),u,u,w)]
    v = Fraction(4,5)
    assert sum(rates) == 4*v
    variation_per_detour = sum(abs(b-v) for b in rates)/(8*v)
    assert variation_per_detour == Fraction(3451,18512)
    assert Fraction(1,8) < variation_per_detour < Fraction(3,16)
    print("Rational clock, TV divided by detour frequency:", variation_per_detour)


def verify_midpoint_boundary():
    """Compare two return-calibrated clocks at the midpoint of every local tick."""
    data = prime_power_sample(5000)
    numbers = [n for n, _ in data]
    for ticks in (17, 4096):
        stop = 0
        base = [arb(0)] * 4
        alternating = [arb(0)] * 4
        terminal = [arb(0)] * 4
        for right, arrivals, moves in tangent_cells(ticks):
            start = stop
            stop = bisect_right(numbers, floor_certified(5000*(right*period).exp()))
            weight = sum((arb(p).log()/n for n, p in data[start:stop]), arb(0))
            end = moves % 4
            terminal[end] += weight
            for r in range(4):
                # Time in tenths of a tick. At the midpoint each edge gives half to each end.
                steps = 8*arrivals[r] + 4*(int(r == 0)-int(r == end))
                change = int(r == 0) - (-1)**end*int(r == end)
                base[r] += weight*steps
                alternating[r] += weight*(steps+change)
        assert stop == len(data) == 39578
        base_total = sum(base)
        alt_total = sum(alternating)
        assert (base_total-8*ticks*sum(terminal)).contains(0)
        base_law = [x/base_total for x in base]
        alt_law = [x/alt_total for x in alternating]
        tv = sum(abs(x-y) for x,y in zip(base_law,alt_law))/2
        even_change = alt_law[0]+alt_law[2]-base_law[0]-base_law[2]
        expected = {17: ("0.00781256903856", "-0.00069878571738"),
                    4096: ("0.0000159510559262", "-0.0000000356017549168")}
        for actual, approx in zip((tv, even_change), expected[ticks]):
            assert abs(actual-arb(approx)) < arb("1e-14")
        print(f"{ticks}-tick midpoint difference (four-direction TV, even share):",
              tv.str(15), even_change.str(15))
        print("Terminal weights:", [(w/sum(terminal)).str(14) for w in terminal])

    # At 17 ticks the terminal sheets are 2 and 3. The frozen error for sheet 3
    # bounds the lost sheet-2 probability in the same two-clock comparison.
    ideal_three = 17*(arb(1)/2-beta)-2
    scale = arb(10**12)
    rate = constant*scale.log()**2/scale.sqrt()
    mass_error = rate*(2/period+1)
    assert mass_error < 1
    eta_error = (rate*(34/period+ideal_three)+ideal_three*mass_error)/(1-mass_error)
    eta_max = ideal_three + eta_error
    lower = (1-eta_max)/(2*(4*17+eta_max))
    assert arb("0.00354135") < lower < arb("0.00354137")
    print("Guaranteed 17-tick midpoint TV at 10^12 exceeds:", lower.str(15))

    for ticks in range(1, 8):
        start = 0
        counts = [0] * 4
        first = {}
        possible = set()
        for right, _, moves in tangent_cells(ticks):
            sheet = moves % 4
            possible.add(sheet)
            stop = bisect_right(numbers, floor_certified(5000*(right*period).exp()))
            if stop > start:
                counts[sheet] += stop-start
                first.setdefault(sheet, numbers[start])
            start = stop
        if ticks < 7:
            assert 3 not in possible
        else:
            assert counts == [11682, 13855, 13945, 96]
            assert first == {0: 9811, 1: 7559, 2: 5821, 3: 5003}
            print("Seven-tick terminal counts and first seeds:", counts,
                  [first[r] for r in range(4)])


def verify_untagged_clock():
    """Decode return-clock offsets from weighted elapsed times at a fixed reset."""
    from itertools import combinations
    from flint import arb_mat

    scale = 5000
    partitions = {}
    all_edges = {scale}
    for ticks in range(1, 8):
        cells = []
        left = arb(0)
        for right, _, moves in tangent_cells(ticks):
            cut = floor_certified(scale*(period*right).exp())
            all_edges.add(cut)
            cells.append((left, right, cut, moves % 4))
            left = right
        partitions[ticks] = cells
    cumulative = weight_prefix(sorted(all_edges))
    total, count = cumulative[max(all_edges)]
    assert count == 39578
    probabilities = {}
    seven_counts = [0] * 4
    for ticks, cells in partitions.items():
        mass = [arb(0)] * 4
        previous = scale
        for _, _, cut, sheet in cells:
            mass[sheet] += cumulative[cut][0] - cumulative[previous][0]
            if ticks == 7:
                seven_counts[sheet] += cumulative[cut][1] - cumulative[previous][1]
            previous = cut
        probabilities[ticks] = [entry/total for entry in mass]

    # Prior to seven ticks the third offset is invisible. Before four ticks
    # only the first offset is visible. Other triples can be tested by inversion.
    norms = {}
    for windows in combinations(range(1, 8), 3):
        if windows[-1] < 7 or windows[1] < 4:
            continue
        matrix = arb_mat([probabilities[m][1:] for m in windows])
        assert not matrix.det().contains(0)
        inverse = matrix.inv()
        norms[windows] = max(sum(abs(inverse[i,j]) for j in range(3)) for i in range(3))
    best = norms[(3, 6, 7)]
    assert all(best < value for windows,value in norms.items() if windows != (3, 6, 7))
    assert arb("65.21766") < best < arb("65.21768")
    print("Best three mean readings through seven ticks: (3, 6, 7), inverse row-sum norm", best.str(15))

    # A prime observed only on one sheet gives its mass a unique log coefficient.
    witnesses = (7559, 5821, 5003)
    assert min(witnesses)**2 > max(all_edges)
    prime = prime_table(max(witnesses))
    for sheet, seed in enumerate(witnesses, 1):
        terminal = next(r for _, _, cut, r in partitions[7] if seed <= cut)
        assert prime[seed] and terminal == sheet
    print("Prime witnesses for nonanchored sheets 1, 2, 3:", witnesses)

    # A nonzero difference between subset masses has coefficients -1,0,1.
    # Fix its first nonzero sign positive and drop the common anchored sheet.
    p = probabilities[7]
    gaps = {}
    for coefficients in product((-1, 0, 1), repeat=3):
        if next((c for c in coefficients if c), 0) == 1:
            gaps[(0,)+coefficients] = abs(sum(c*w for c,w in zip(coefficients,p[1:])))
    count_gaps = {coeff: abs(sum(c*n for c,n in zip(coeff,seven_counts))) for coeff in gaps}
    assert seven_counts == [11682, 13855, 13945, 96]
    assert min(count_gaps.values()) == count_gaps[(0, 1, -1, 1)] == 6
    print(f"One vote per seed: smallest mass gap 6/{count}")
    closest = (0, 1, -1, -1)
    gap = gaps[closest]
    assert len(gaps) == 13 and 0 < gap
    assert all(gap < value for key,value in gaps.items() if key != closest)
    axis_gap = min(p[2], p[1], p[3], abs(p[1]-p[3]))
    assert arb("0.01539162901062") < gap < arb("0.01539162901063")
    assert arb("0.03309868107805") < axis_gap < arb("0.03309868107806")
    print("Seven-tick mass gaps, anonymous and axis-tagged:", gap.str(15), axis_gap.str(15))

    # Partial summation with |psi(y)-y| / y <= q. The error on each
    # constant cell uses q at its left end, since q decreases for log(y)>4.
    large = arb(10**12)
    def q(phase):
        log_y = large.log() + period*phase
        return constant*log_y**2*(-log_y/2).exp()

    def bound(coefficients):
        integral = arb(0)
        error = arb(0)
        previous = 0
        for left, right, _, sheet in partitions[7]:
            value = coefficients[sheet]
            width = right-left
            integral += value*width
            error += q(left)*(abs(value-previous)/period + abs(value)*width)
            previous = value
        return integral, error + abs(previous)*q(1)/period

    _, normalizer_error = bound((1, 1, 1, 1))
    assert normalizer_error < 1
    certified = []
    for coefficients in gaps:
        integral, error = bound(coefficients)
        certified.append((abs(integral)-error)/(1+normalizer_error))
    lower = min(certified)
    assert arb("0.01374680") < lower < arb("0.01374681")
    print("Frozen-RH lower bound on the seven-tick anonymous mass gap at 10^12:", lower.str(15))


def verify_binned_clock(p_two):
    """Compare forward and reversed readings after finite time resolution."""
    from collections import Counter

    def signed_counts(ring, width, origin, timestamps=False):
        def counts(clock):
            def label(value):
                return (value+origin)//width
            return Counter((label(a), label(a+b if timestamps else b))
                           for a, b in zip(clock, clock[1:]+clock[:1]))
        difference = counts(ring)
        difference.subtract(counts(ring[::-1]))
        return difference

    def variation(difference):
        # Four equally probable two-detour starts and the factor 1/2 in TV.
        return sum((abs(value) for value in difference.values()), Fraction(0))/8

    ring = (1, 2, -1, -2)  # Offsets in units of one twentieth of a tick.
    def compare_origins(width):
        cuts = sorted({Fraction(0), width} | {(-x) % width for x in ring})
        retained = Fraction(0)
        pooled = Counter()
        for left, right in zip(cuts, cuts[1:]):
            weight = (right-left)/width
            diff = signed_counts(ring, width, (left+right)/2)
            retained += weight*variation(diff)
            for cell, count in diff.items():
                pooled[cell] += weight*count
        return retained, variation(pooled)

    expected = {Fraction(1): (1, 1),
                Fraction(3, 2): (Fraction(2, 3), Fraction(1, 2)),
                Fraction(2): (Fraction(3, 4), 0),
                Fraction(5, 2): (Fraction(3, 10), 0),
                Fraction(3): (0, 0)}
    for width, result in expected.items():
        actual = compare_origins(width)
        assert actual == result
        print(f"Pitch {width}: reversal TV divided by two-detour weight, "
              f"with/without origin: {actual[0]}, {actual[1]}")

    # At pitch two, each half of the calibration range has one signed law.
    # Keep the half bit and independently flip it with the indicated error.
    halves = [signed_counts(ring, 2, u) for u in (Fraction(1, 2), Fraction(3, 2))]
    keys = halves[0].keys() | halves[1].keys()
    assert all(halves[0][k] == -halves[1][k] for k in keys)
    for error in (0, Fraction(1, 4), Fraction(1, 2), 1):
        joint = {(bit, k): ((1-error)*halves[bit][k]+error*halves[1-bit][k])*Fraction(1, 2)
                 for bit in (0, 1) for k in keys}
        assert variation(joint) == Fraction(3, 4)*abs(1-2*error)

    # Quantizing timestamps and then subtracting is bijective on the two
    # integer labels. Quantizing the two time increments can change the law.
    for clock, origin, interval_tv, stamp_tv in (
            (ring, Fraction(1, 4), 0, Fraction(1, 2)),
            ((-2, 1, -1, 2), Fraction(3, 2), Fraction(3, 4), 0)):
        for use_stamps, target in ((False, interval_tv), (True, stamp_tv)):
            counts = signed_counts(clock, 3, origin, use_stamps)
            assert variation(counts) == target

    assert arb("0.06759954823367") < 3*p_two/4 < arb("0.06759954823368")
    print("One calibration bit, pitch two, uncorrupted TV:", (3*p_two/4).str(15))


def verify_shared_calibration(weights, p_lower, pair_lower):
    """Redraw the prime seed and sheet on each route, holding the bin origin fixed."""
    from collections import defaultdict

    def one_record(clock, half):
        law = defaultdict(lambda: arb(0))
        for (moves, early), probability in weights.items():
            for start in range(4):
                first = clock[start] if early else 0
                total = sum(clock[(start+i) % 4] for i in range(moves))
                # The units are d. Within either origin half every label is constant.
                pair = ((first+half)//2, (total-first+half)//2)
                law[pair] += probability/4
        return law

    ring = (1, 2, -1, -2)
    forward = [one_record(ring, half) for half in (0, 1)]
    reverse = [one_record(ring[::-1], half) for half in (0, 1)]
    labels = set().union(*(law.keys() for law in forward+reverse))
    for pair in labels:
        assert (sum(law[pair] for law in forward)-sum(law[pair] for law in reverse)).contains(0)

    # Draw the unobserved half once, then multiply the two conditional laws.
    distance = arb(0)
    for a, b in product(labels, repeat=2):
        difference = sum(f[a]*f[b]-r[a]*r[b] for f,r in zip(forward,reverse))/2
        distance += abs(difference)/2
    early, late, both = weights[1, True], weights[1, False], weights[2, True]
    formula = both*(2*(early+late)+abs(early-late)+3*both)/8
    assert (distance-formula).contains(0)
    assert arb("0.01563595400964") < distance < arb("0.01563595400965")
    print("Two routes with a common unrecorded origin, reversal TV:", distance.str(15))
    assert pair_lower > arb("0.0155")
    print("Frozen-RH lower bound on two-route reversal TV:", pair_lower.str(15))

    # At a fixed half and orientation, each exclusive nonzero marker has
    # probability P/4. All other occupied cells have a zero coordinate.
    for direction, laws in enumerate((forward, reverse)):
        for half, law in enumerate(laws):
            loop_label = 2*half-1
            opposite_label = loop_label*(-1)**direction
            # For the lower-origin forward clock the cross-pair is (+1,-1).
            markers = {(loop_label, loop_label), (-opposite_label, opposite_label)}
            for label in labels:
                if 0 not in label:
                    if label in markers:
                        assert (law[label]-both/4).contains(0)
                    else:
                        assert law[label] == 0
                else:
                    assert law[label] > 0

    def coverage(routes, p):
        return 1-2*(1-p/4)**routes + (1-p/2)**routes
    assert coverage(161, both) < arb("0.95") < coverage(162, both)
    assert coverage(162, p_lower) > arb("0.95025")
    print("Probability of a zero-error direction report on 162 routes:",
          coverage(162, both).str(15))
    print("Frozen-RH lower bound on 162-route coverage:", coverage(162, p_lower).str(15))


def verify_spectral_residue(p_two, p_lower):
    """Test two geometric moments against the isolated atom of a model response."""
    from collections import Counter
    from math import prod

    def fidelity(q):
        return Fraction(q[0]**2, sum(v*v for v in q))

    counts = Counter(fidelity(q) for q in native_seed_outputs())
    assert counts == {1: 8, Fraction(1, 4): 32, 0: 24}
    nodes = tuple(map(fidelity, ((1, 2, 0, 0), (7, 9, 3, 1), (1, 1, 0, 0), (1, 0, 0, 0))))
    assert nodes == (Fraction(1, 5), Fraction(7, 20), Fraction(1, 2), 1)
    plus, minus = (0, 160, 0, 9), (65, 0, 104, 0)
    def moment(register, order):
        return sum(n*y**order for n, y in zip(register, nodes))/169
    assert sum(plus) == sum(minus) == 169
    assert moment(plus, 1) == moment(minus, 1) == Fraction(5, 13)
    assert moment(plus, 2) == moment(minus, 2) == Fraction(11, 65)
    assert moment(plus, 3)-moment(minus, 3) == Fraction(9, 650)
    response_difference = sum((i-j)*2*y/(1+y) for i,j,y in zip(plus, minus, nodes))/169
    assert response_difference == Fraction(2, 351)

    # The quadratic approximating the indicator at 1 has its sole turning
    # point at 7/20. Its errors at that vertex and the two endpoints of the
    # massive interval therefore certify its uniform error over the interval.
    def quadratic(y):
        return (89-560*y+800*y*y)/338
    error = Fraction(9, 338)
    assert -560+1600*nodes[1] == 0
    assert tuple(quadratic(y)-int(y == 1) for y in nodes) == (error, -error, error, -error)
    def isolated_atom(y):
        return prod((y-z)/(1-z) for z in nodes[:3])
    assert [isolated_atom(y) for y in nodes] == [0, 0, 0, 1]

    gap = 9*p_two/169
    assert arb("0.00479996792191") < gap < arb("0.00479996792192")
    assert 9*p_lower/169 > arb("0.00478731")
    print("Two unresolved geometric moments, prime-weighted residue gap:", gap.str(15))
    print("Frozen-RH lower bound on that gap:", (9*p_lower/169).str(15))

    # A further finite response resolves this four-point carrier exactly.
    def four_site_projector(y):
        return (-7 - 210*y - 200*(y-y*y) + 243*2*y/(1+y))/26

    assert [four_site_projector(y) for y in nodes] == [0, 0, 0, 1]
    assert Fraction(243, 26) * response_difference == Fraction(9, 169)

    # On the full band rescale y to x=(20*y-7)/3. The test functions
    # span cubics divided by 1+y. The two square factorizations in the
    # accompanying proof give the four alternating contacts exactly.
    d = 9 - 4*arb(5).sqrt()
    def equioscillator(x):
        numerator = 4*x**3 - 3*x + 2*d*(2*x*x-1) + d*d*x
        return numerator/(1+2*d*x+d*d)

    contacts = (-arb(1), -(1+d)/2, (1-d)/2, arb(1))
    for x, sign in zip(contacts, (-1, 1, -1, 1)):
        assert equioscillator(x).contains(sign)
    error = 1/(1+equioscillator(arb(13)/3))
    assert arb("0.00467240162416") < error < arb("0.00467240162418")

    # Two finite rational preparations with equal observations, using
    # realizable projective states [1:t:0:0] near the four contacts.
    slopes = (Fraction(2), Fraction(41, 25), Fraction(27, 23),
              Fraction(1), Fraction(0))
    sites = [1/(1+t*t) for t in slopes]
    def half_gap_on_five_sites(ordered_sites):
        assert len(ordered_sites) == 5 and ordered_sites == sorted(set(ordered_sites))
        assert ordered_sites[-1] == 1
        assert all(Fraction(1, 5) <= y <= Fraction(1, 2) for y in ordered_sites[:-1])
        weights = [(1+y)/prod(y-z for z in ordered_sites if z != y) for y in ordered_sites]
        for kernel in (lambda y: 1, lambda y: y, lambda y: y*y, lambda y: 2*y/(1+y)):
            assert sum(w*kernel(y) for w, y in zip(weights, ordered_sites)) == 0
        return weights[-1]/(2*sum(w for w in weights if w > 0))

    witness_radius = half_gap_on_five_sites(sites)
    assert witness_radius == Fraction(493247300, 105567440211)
    radius_ball = arb(witness_radius.numerator)/witness_radius.denominator
    assert arb("0.004672") < radius_ball < error

    # Repeated q=1+2i alone approximates the four massive contacts.
    depths = (1, 52, 73, 83, 0)
    by_depth = {}
    real, imaginary = 1, 0
    for n in range(max(depths)+1):
        if n in depths:
            y = Fraction(real*real, 5**n)
            by_depth[n] = y
            cosine = 2*y-1
            sine = Fraction(2*real*imaginary, 5**n)
            sign_product = (cosine-sine)*(cosine+sine)
            assert (sign_product > 0) == (n == 0)
            assert n == 0 or sign_product <= Fraction(-7, 25)
        real, imaginary = real-2*imaginary, 2*real+imaginary
    orbit_radius = half_gap_on_five_sites([by_depth[n] for n in depths])
    assert Fraction("0.00455415355343") < orbit_radius < Fraction("0.00455415355345")
    # The norm-seven body-diagonal rotor fixes (1,1,1) at every depth.
    # All five preparations now carry the same complete octant label.
    diagonal_depths = (138, 91, 34, 263, 0)
    diagonal_sites = {}
    real, component = 1, 0
    for n in range(max(diagonal_depths)+1):
        if n in diagonal_depths:
            assert real*real+3*component*component == 7**n
            diagonal_sites[n] = Fraction(real*real, 7**n)
        real, component = 2*real-3*component, real+2*component
    blind_radius = half_gap_on_five_sites([diagonal_sites[n] for n in diagonal_depths])
    assert Fraction("0.0044") < blind_radius < Fraction("0.00468")
    print("Body-diagonal prime rotor, half-gap with octant tag:",
          (arb(blind_radius.numerator)/blind_radius.denominator).str(16))
    print("Unit-mass minimax error after the s=2 probe:", error.str(16))
    print("Five rational sites, half of the exact ambiguity:", witness_radius)
    print("Single prime rotor through depth 83, half-gap:",
          (arb(orbit_radius.numerator)/orbit_radius.denominator).str(16))
    weighted = 2*error*p_two
    assert arb("0.00084227263722") < weighted < arb("0.00084227263724")
    assert 2*error*p_lower > arb("0.00084005306")
    print("Supremum of prime-weighted residue gaps at X=5000:", weighted.str(16))
    print("Frozen-RH lower bound on that supremum:", (2*error*p_lower).str(16))
    verify_octant_probe_count(depths, 2*orbit_radius)


def verify_octant_probe_count(depths, gap):
    """Use three diagonal probes on the same rotation, or record only their marginals."""
    from collections import Counter
    from itertools import permutations

    probes = ((1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1))

    def images(q):
        w, x, y, z = q
        norm = w*w + x*x + y*y + z*z
        matrix = ((norm-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)),
                  (2*(x*y+w*z), norm-2*(x*x+z*z), 2*(y*z-w*x)),
                  (2*(x*z-w*y), 2*(y*z+w*x), norm-2*(x*x+y*y)))
        return [tuple(sum(a*b for a, b in zip(row, v)) for row in matrix) for v in probes]

    def matches(q):
        return tuple(all(a*b > 0 for a, b in zip(v, rv)) for v, rv in zip(probes, images(q)))

    witness = (59, 5, 38, 45)
    assert sum(v*v for v in witness) == 6975 and 2*59**2 < 6975 < 5*59**2
    assert images(witness)[:2] == [(41, 11395, 4013), (-33, 15, 12081)]
    # Proper signed coordinate permutations conjugate the same example.
    pair_masks = set()
    for axis in permutations(witness[1:]):
        inversions = sum(x > y for i, x in enumerate(axis) for y in axis[i+1:])
        for sx, sy in product((-1, 1), repeat=2):
            signs = (sx, sy, (-1)**inversions * sx * sy)
            q = (59, *(a*b for a, b in zip(axis, signs)))
            pair_masks.add(matches(q))
    assert pair_masks == {m for m in product((False, True), repeat=4) if sum(m) == 2}
    assert sum(matches((1, 2, 0, 0))) == 0
    assert sum(matches((1, 0, 0, 0))) == 4

    # Two unit-mass laws with identical individual rates for k probes.
    for k in (3, 4):
        paired = [m[:k] for m in pair_masks if sum(m[:k]) == 2]
        assert all(Fraction(sum(bits), len(bits)) == Fraction(2, k) for bits in zip(*paired))

    # Keep each site's squared fidelity when changing its axis. The four
    # diagonal sign rotations distribute a match uniformly over probes.
    assert 0 < gap < Fraction(1, 4)
    w, x = 1, 0
    for n in range(max(depths)+1):
        if n != 0 and n in depths:
            assert not any(matches((w, x, 0, 0)))
            tagged = [matches((3*w, sx*x, 2*sy*x, 2*sx*sy*x))
                      for sx, sy in product((-1, 1), repeat=2)]
            count = sum(tagged[0])
            assert count >= 1 and all(sum(bits) == count for bits in zip(*tagged))
            mixture = 4*gap/count
            assert 0 < mixture < 1 and mixture*count/4 == gap
        w, x = w-2*x, 2*w+x

    counts = Counter(sum(matches(q)) for q in native_seed_outputs()
                     if q[0]*q[0] != 0)
    assert counts == {1: 32, 4: 8}
    print("Two-probe counterexample, positive signed-coordinate margin:", Fraction(15, 6975))
    print("Native retained gates by number of unchanged diagonal octants:", sorted(counts.items()))


def verify_coherent_queries(p_two, p_lower):
    """Check the coherent block probabilities on the massive rotation band."""
    # Coefficients of T_m(1+10*z/3) from the Chebyshev differential equation.
    def branch_weights(m):
        weights = [Fraction(1)]
        for k in range(m):
            ratio = Fraction(10*(m*m-k*k), 3*(k+1)*(2*k+1))
            weights.append(weights[-1]*ratio)
        total = sum(weights)
        return [w/total for w in weights]

    w2 = branch_weights(1)
    w4 = branch_weights(2)
    assert w2 == [Fraction(i, 13) for i in (3, 10)]
    assert w4 == [Fraction(i, 329) for i in (9, 120, 200)]

    def overlap(weights, z):
        return sum(w*z**k for k, w in enumerate(weights))

    for weights in (w2, w4):
        assert overlap(weights, 1) == 1 and all(w > 0 for w in weights)
    extremum = Fraction(9, 329)
    contacts = [Fraction(-3, 5), Fraction(-3, 10), Fraction(0)]
    assert [overlap(w4, z) for z in contacts] == [extremum, -extremum, extremum]
    false_accept = extremum**2
    assert false_accept == Fraction(81, 108241)

    # The third-call filter alternates at the endpoints in squared fidelity y.
    lo, hi = arb(1)/5, arb(1)/2
    root = lo+hi-(lo*hi).sqrt()
    def three_call_overlap(y):
        return y.sqrt()*(y-root)/(1-root)
    assert (three_call_overlap(lo)+three_call_overlap(hi)).contains(0)
    assert 0 < root < hi and root/3 < lo
    three_call_error = three_call_overlap(hi)**2
    assert arb("0.01778718652965") < three_call_error < arb("0.01778718652966")
    assert false_accept < Fraction(1, 100)
    weighted = p_two*false_accept.numerator/false_accept.denominator
    assert arb("0.00006744903695") < weighted < arb("0.00006744903696")
    assert p_lower*false_accept.numerator/false_accept.denominator > arb("0.00006727129")
    print("Worst massive acceptance with three and four coherent calls:",
          three_call_error.str(16), false_accept)
    print("Four-call mean only, prime-weighted supremal residue gap:", weighted.str(16))


def verify_axis_drift(p_two, p_lower):
    """Compare pairwise angle promises, native axes and four-call weights."""
    from itertools import combinations_with_replacement

    lo, hi = Fraction(1, 5), Fraction(1, 2)

    def pair_extrema(t):
        u = Fraction(7)/(8+5*t) if t > 0 else Fraction(0)
        corners = [y-u*(1-y)*d for y in (lo, hi) for d in (t, 1)]
        return min(corners), max(corners)

    assert pair_extrema(1) == (Fraction(-3, 13), Fraction(3, 13))
    assert pair_extrema(hi) == (Fraction(-1, 3), Fraction(1, 3))
    assert pair_extrema(0) == (lo, hi)
    assert Fraction(1, 2)**7 < Fraction(1, 100) < Fraction(1, 2)**6

    # Each four-call amplitude is affine separately in the two dot products.
    # At each rectangular corner it is a quadratic in the common fidelity.
    def four_call_extrema(mean, correlation):
        values = []
        for d, e in combinations_with_replacement((hi, 1), 2):
            quadratic = 1+mean*(d+e)+correlation*d*e
            linear = -mean*(d+e)-2*correlation*d*e
            constant = correlation*d*e
            vertex = -linear/(2*quadratic)
            for y in (lo, hi, vertex):
                if lo <= y <= hi:
                    values.append((quadratic*y+linear)*y+constant)
        return min(values), max(values)

    assert four_call_extrema(Fraction(191, 329), Fraction(89, 329)) == (
        Fraction(-9, 329), Fraction(641, 5264))
    assert four_call_extrema(Fraction(45, 62), Fraction(14, 31)) == (
        Fraction(-4337, 142352), Fraction(3, 31))
    assert Fraction(9, 961) < Fraction(1, 100) < Fraction(641, 5264)**2
    body_axes = {tuple((1 if q[0] > 0 else -1)*x for x in q[1:])
                 for q in native_seed_outputs() if abs(q[0]) == 1}
    assert len(body_axes) == 8
    dots = {Fraction(sum(x*y for x, y in zip(u, v)), 3) for u in body_axes for v in body_axes}
    assert dots == {-1, Fraction(-1, 3), Fraction(1, 3), 1}
    # Unit lifts of the eight native massive outputs. Individual and
    # pairwise squared fidelities can lose the sign of a triple overlap.
    outputs = {tuple(Fraction((1 if q[0] > 0 else -1)*v, 2) for v in q)
               for q in native_seed_outputs() if abs(q[0]) == 1}
    q = (hi, hi, hi, hi)
    r = (hi, hi, hi, -hi)
    s = (hi, -hi, -hi, -hi)
    assert {q, r, s} <= outputs
    for u, composition in ((r, 0), (s, 1)):
        dot = sum(x*y for x, y in zip(q, u))
        cyclic = q[0]*u[0]*dot
        scalar = q[0]*u[0]-sum(x*y for x, y in zip(q[1:], u[1:]))
        assert q[0]**2 == u[0]**2 == dot**2 == Fraction(1, 4)
        assert 1+2*cyclic-(q[0]**2+u[0]**2+dot**2) == (hi if u == r else 0)
        assert scalar**2 == 4*q[0]**2*u[0]**2-4*cyclic+dot**2 == composition
    assert (hi**2-lo**2)/(1-lo**2) == Fraction(7, 32)
    assert arb("0.01001474788647") < p_two/9 < arb("0.01001474788648")
    assert p_lower/9 > arb("0.00998835680")
    print("At a 60-degree axis limit, calibrated four-call false acceptance:", Fraction(9, 961))
    print("Two-call mean only, prime-weighted residue gap at this limit:", (p_two/9).str(16))


def verify_heaviest_split(weights, order):
    """Certify the closest 24/24 partition, with complementary splits identified."""
    from itertools import combinations

    heavy = order[-48:]
    chosen = {8, 10, 13, 24, 25, 32, 37, 45, 46, 48, 62, 65,
              70, 75, 76, 97, 102, 103, 121, 139, 163, 229, 239, 401}
    assert len(chosen) == 24 and heavy[0] in chosen and chosen <= set(heavy)
    mass = sum((weights[i] for i in heavy), arb(0))
    chosen_mass = sum((weights[i] for i in chosen), arb(0))
    optimum = min(chosen_mass, mass-chosen_mass)
    # Omitting even the lightest member of the top 48 makes the best
    # possible half-total smaller than this witness.
    assert (mass-weights[heavy[0]]+weights[order[-49]])/2 < optimum

    scale = 10**24
    q = [floor_certified(weights[i]*scale+arb(1)/2) for i in heavy]
    total = sum(q)
    witness_gap = abs(2*sum(v for i, v in zip(heavy, q) if i in chosen)-total)
    # Rounding 48 masses to nearest integers changes a signed difference
    # by at most 24. Any competing partition must be within this band.
    radius = witness_gap+48
    def partial_sums(values):
        return [[sum(xs) for xs in combinations(values, n)] for n in range(len(values)+1)]

    first, second, third, fourth = map(partial_sums, (q[1:12], q[12:24], q[24:36], q[36:]))
    def pairs(left, right, n):
        for i, xs in enumerate(left):
            if 0 <= n-i < len(right):
                yield xs, right[n-i]

    near = 0
    for k in range(24):
        # Fix the first heavy cell on the chosen side to remove complements.
        # Materialize only right sums with the required cardinality.
        right_sums = sorted(u+v for xs, ys in pairs(third, fourth, 23-k)
                            for u in xs for v in ys)
        for xs, ys in pairs(first, second, k):
            for u in xs:
                for v in ys:
                    center = total-2*(q[0]+u+v)
                    first_index = bisect_left(right_sums, (center-radius+1)//2)
                    last_index = bisect_right(right_sums, (center+radius)//2, lo=first_index)
                    near += last_index-first_index
        del right_sums
    assert near == 1
    assert arb("0.05876211649097872719") < optimum < arb("0.05876211649097872720")
    print("Maximum over arbitrary address assignments:", optimum.str(23))


def verify_seam_extrema(ambiguous, groups, weights):
    """Move the seam of the fixed sample, including boundary atoms on the right."""
    sides = [set(ambiguous[0]), set(ambiguous[4])]
    def sums_at(c):
        return [sum((weights[(j+c) % 512] for j in side), arb(0)) for side in sides]

    symmetries = []
    for direction in (1, -1):
        for c in range(512):
            image = [{(direction*j+c) % 512 for j in side} for side in sides]
            if image == sides or image == sides[::-1]:
                symmetries.append((direction, c))
    assert symmetries == [(1, 0), (1, 256), (-1, 4), (-1, 260)]
    readings = {j: (gram, endpoint) for gram, fiber in groups.items()
                for endpoint, indices in fiber.items() for j in indices}
    expected = [(512, 512), (512, 464), (128, 224), (128, 176)]
    for (direction, c), counts in zip(symmetries, expected):
        pairs = [(row, readings[(direction*j+c) % 512]) for j,row in readings.items()]
        same_gram = sum(first[0] == second[0] for first, second in pairs)
        same_endpoint = sum(first[1] == second[1] for first, second in pairs)
        assert (same_gram, same_endpoint) == counts
    assert all(row[0] == readings[(j+64) % 512][0] for j,row in readings.items())
    assert readings[18][0] == readings[82][0] == readings[146][0]
    assert [readings[j][1] for j in (18, 82, 146)] == [0, 4, 4]
    integer_risks = [min(sums_at(c)) for c in range(256)]
    assert all(integer_risks[236] < z for i,z in enumerate(integer_risks) if i != 236)
    assert all(integer_risks[110] > z for i,z in enumerate(integer_risks) if i != 110)
    print("Integer seam extremes:", integer_risks[236].str(17), integer_risks[110].str(17))

    # For fractional shift f, a seed at j+r changes address at f=r.
    # Integer masses make the running updates exact up to one common,
    # explicitly enclosed rounding error for the final normalized readings.
    scale = 10**24
    events = []
    bins = [0]*512
    total = arb(0)
    end = floor_certified(5000*period.exp())
    for n, weight in prime_power_atoms(5000, end):
        position = 512*(arb(n)/5000).log()/period
        cell = floor_certified(position)
        phase = position-cell
        assert phase > 0
        rounded = floor_certified(weight*scale+arb(1)/2)
        events.append((phase, cell, rounded))
        bins[cell] += rounded
        total += weight
    events.sort(key=lambda event: float(event[0]))
    assert all(x[0] < y[0] for x, y in zip(events, events[1:]))
    # Rotation by 256 exchanges the two classes. Only half of the integer
    # offsets can give distinct risks, also during a fractional rotation.
    a, b = [[sum(bins[(j+c) % 512] for j in side) for c in range(256)] for side in sides]
    low = min(min(a), min(b))
    high = max(min(x,y) for x,y in zip(a,b))
    changes = []
    for cell in range(512):
        effects = []
        for c in range(256):
            j = (cell-c) % 512
            diff = [int((j-1) % 512 in side)-int(j in side) for side in sides]
            if any(diff):
                effects.append((c, *diff))
        changes.append(effects)
    for _, cell, rounded in events:
        for c, da, db in changes[cell]:
            a[c] += da*rounded
            b[c] += db*rounded
            risk = min(a[c], b[c])
            low = min(low, risk)
            high = max(high, risk)
    def enclosure(value):
        return arb(value, arb(len(events))/2)/(scale*total)
    lower, upper = enclosure(low), enclosure(high)
    assert arb("0.04171824001907742230") < lower < arb("0.04171824001907742232")
    assert arb("0.04933971290795733212") < upper < arb("0.04933971290795733215")
    print("Continuous seam extrema:", lower.str(19), upper.str(19))


def verify_path_handedness(p_two, p_lower, address_order):
    """Compare a native word with its mirror using exact doubled quaternions."""
    from collections import Counter, deque
    from math import gcd

    identity = (2, 0, 0, 0)

    def canonical(q):
        return q if next(x for x in q if x) > 0 else tuple(-x for x in q)

    def multiply(q, r):
        a, b, c, d = q
        e, f, g, h = r
        twice = (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                 a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
        assert all(x % 2 == 0 for x in twice)
        return canonical(tuple(x//2 for x in twice))

    letters = sorted({canonical(q) for q in native_seed_outputs() if abs(q[0]) == 1})
    assert len(letters) == 8
    def next_letters(last, min_dot):
        return [q for q in letters if sum(x*y for x, y in zip(last[1:], q[1:])) >= min_dot]

    def step(state, q):
        _, forward, reverse = state
        return q, multiply(q, forward), multiply(reverse, q)

    def mismatch(state):
        _, forward, reverse = state
        return forward[0]**2 != reverse[0]**2

    def count_words(length, min_dot):
        paths = Counter((q, q, q) for q in letters)
        for _ in range(1, length):
            extended = Counter()
            for state, weight in paths.items():
                for q in next_letters(state[0], min_dot):
                    extended[step(state, q)] += weight
            paths = extended
        return sum(paths.values()), sum(n for state, n in paths.items() if mismatch(state))

    assert count_words(3, -3) == (512, 48)
    assert count_words(3, -1) == (392, 48)
    assert count_words(3, 1) == (128, 0)
    assert count_words(4, 1) == (512, 48)
    u, v, w = (1, 1, 1, 1), (1, 1, 1, -1), (1, 1, -1, -1)
    state = (u, identity, identity)
    for q in (u, v, v, w):
        state = step(state, q)
    assert state[1:] == (identity, (0, 2, 0, 0))

    # The same graph tracks forward and reverse projective products of a
    # Markov word. Equal indegrees certify stationarity of the uniform law.
    def reachable_graph(start, allowed):
        distance = {start: 0}
        indegrees = Counter()
        todo = deque([start])
        graph_period = 0
        while todo:
            state = todo.popleft()
            depth = distance[state]+1
            for q in allowed(state[0]):
                target = step(state, q)
                indegrees[target] += 1
                if target not in distance:
                    distance[target] = depth
                    todo.append(target)
                graph_period = gcd(graph_period, depth-distance[target])
        return distance, indegrees, graph_period

    distance, indegrees, graph_period = reachable_graph(
        (u, identity, identity), lambda last: next_letters(last, 1))
    assert len(distance) == 384 and set(indegrees.values()) == {4}
    assert all((q, q, q) in distance for q in letters)
    assert graph_period == 1
    differing = [s for s in distance if mismatch(s)]
    assert len(differing) == 48
    assert all({f[0]**2, r[0]**2} == {0, 4} for _, f, r in differing)
    assert (arb("0.00563329568613") < p_two/16 < arb("0.00563329568615"))
    assert p_lower/16 > arb("0.00561845070")
    print("Native walk stationary forward/reverse mismatch:", Fraction(len(differing), len(distance)))
    print("Prime-weighted stationary mean absolute error from the Gram record:", (p_two/16).str(16))

    # A signed cube isometry fixes the stationary fiber size. Each of the
    # four possible preceding letters has exactly one predecessor per state.
    assert set(Counter(state[0] for state in distance).values()) == {48}
    assert set(Counter(state[0] for state in differing).values()) == {6}
    predecessor_axes = {state: set() for state in distance}
    for state in distance:
        for target_axis in next_letters(state[0], 1):
            predecessor_axes[step(state, target_axis)].add(state[0])
    assert all(len(axes) == 4 for axes in predecessor_axes.values())

    # Compare missing steps starting at +++. With no holds all eight
    # vertices remain reachable, but no reversed endpoint pair disagrees.
    def flips_only(last):
        return [q for q in next_letters(last, 1) if q != last]

    # Adjacent letters multiply to a coordinate half-turn. In each pair
    # (first, second), reversing the order cycles its axis by the parity
    # of the first sign triple. All paired starts in a flip-only word have
    # the same parity, so reversal acts by one automorphism of the Klein four.
    for first in letters:
        parity = first[1]*first[2]*first[3]
        for second in flips_only(first):
            forward = multiply(second, first)
            reverse = multiply(first, second)
            assert forward[0] == reverse[0] == 0
            axis = forward[1:].index(2)
            assert reverse[1:].index(2) == (axis+parity) % 3

    def face_with_holds(last):
        return [q for q in next_letters(last, 1) if q[3] == last[3]]

    for allowed, vertices, states, cycle, count in (
        (flips_only, 8, 32, 2, 0), (face_with_holds, 4, 192, 1, 24),
    ):
        rows, inc, graph_cycle = reachable_graph((u, u, u), allowed)
        assert len({s[0] for s in rows}) == vertices and len(rows) == states
        assert set(inc) == set(rows) and set(inc.values()) == {3}
        observed = sum(mismatch(s) for s in rows)
        assert graph_cycle == cycle and observed == count
        print(allowed.__name__, "vertices, product states, mismatches:",
              len({s[0] for s in rows}), len(rows), observed)

    # Appending a whole block of three identical letters preserves both
    # projective products, including at every boundary of a Fibonacci tail.
    assert all(multiply(multiply(q, q), q) == identity for q in letters)

    # Decode each of 512 equal log-phase cells into one of the four-letter
    # words. The seed is hidden from the observer who sees only the Gram data.
    from collections import defaultdict
    from itertools import combinations
    starts = [(1, *signs) for signs in product((1, -1), repeat=3)]
    groups = defaultdict(lambda: defaultdict(list))
    for index in range(512):
        start_index, moves = divmod(index, 64)
        letters_used = [starts[start_index]]
        state = (letters_used[0], letters_used[0], letters_used[0])
        digits = (moves//16, moves//4 % 4, moves % 4)
        for coordinate in digits:
            q = list(letters_used[-1])
            if coordinate:
                q[coordinate] *= -1
            letters_used.append(tuple(q))
            state = step(state, tuple(q))
        key = tuple(sum(x*y for x, y in zip(v, w))
                    for v, w in combinations(letters_used, 2))
        groups[key][state[1][0]**2].append(index)
        i, j, k = digits
        assert mismatch(state) == (j == 0 and i != 0 and k != 0 and i != k)
    assert len(groups) == 15
    ambiguous, = [fiber for fiber in groups.values() if len(fiber) > 1]
    assert set(ambiguous) == {0, 4} and all(len(side) == 24 for side in ambiguous.values())

    cuts = [floor_certified(5000*(period*j/512).exp()) for j in range(513)]
    prefix = weight_prefix(cuts)
    total, sample_size = prefix[cuts[-1]]
    assert sample_size == 39578
    weights, counts = [], []
    for outcome in (0, 4):
        indices = ambiguous[outcome]
        weights.append(sum((prefix[cuts[j+1]][0]-prefix[cuts[j]][0] for j in indices), arb(0))/total)
        counts.append(sum(prefix[cuts[j+1]][1]-prefix[cuts[j]][1] for j in indices))
    assert counts == [1858, 1912]
    assert arb("0.04536428862434") < weights[0] < arb("0.04536428862435")
    assert arb("0.04633008797141") < weights[1] < arb("0.04633008797142")
    print("Four-letter prime address, ambiguous counts and masses (zero, one):",
          counts, *(v.str(16) for v in weights))

    # Partial summation for the von Mangoldt mass. Each eta bounds
    # |psi(v)-v|/v at the corresponding cut for every scale X >= 10^12.
    scale = arb(10**12)
    width = period/512
    def allowance(j, k):
        a, b = scale*(j*width).exp(), scale*(k*width).exp()
        la, lb = a.log(), b.log()
        # Endpoint discrepancies plus the exact integral of log²(v)/v^(3/2).
        return constant*((3*la**2+8*la+16)/a.sqrt() - (lb**2+8*lb+16)/b.sqrt())

    side_errors = [sum((allowance(j, j+1) for j in ambiguous[outcome]), arb(0))
                   for outcome in (0, 4)]
    runs = []
    for j in sorted(ambiguous[0]+ambiguous[4]):
        if runs and runs[-1][1] == j:
            runs[-1][1] = j+1
        else:
            runs.append([j, j+1])
    assert Counter(k-j for j, k in runs) == {1: 16, 2: 16}
    joint_error = sum((allowance(j, k) for j, k in runs), arb(0))
    center = 24*width
    total_error = allowance(0, 512)
    lower = (center-max(side_errors))/(period+total_error)
    # The smaller mass is bounded above by half the joint mass.
    upper = (center+min(*side_errors, joint_error/2))/(period-total_error)
    assert arb("0.04380423660") < lower < upper < arb("0.04893515429")
    print("All-scale frozen-RH enclosure for the hidden prime-address error:",
          lower.str(16), upper.str(16))


    if address_order:
        cell_mass = [(prefix[b][0]-prefix[a][0])/total for a,b in zip(cuts, cuts[1:])]
        by_mass = sorted(range(512), key=lambda j: float(cell_mass[j]))
        assert all(cell_mass[i] < cell_mass[j] for i,j in zip(by_mass, by_mass[1:]))
        least = sum((cell_mass[i] for i in by_mass[:24]), arb(0))
        assert arb("0.03321511765372010549") < least < arb("0.03321511765372010550")
        print("Minimum over arbitrary address assignments:", least.str(23))
        verify_heaviest_split(cell_mass, by_mass)
        verify_seam_extrema(ambiguous, groups, cell_mass)

        # Under any relabeling and seam shift a union of k cells has at most
        # k+1 components on this fixed turn, with total log width k*width.
        eta = constant*scale.log()**2/scale.sqrt()
        def shifted_error(k):
            return (2*(k+1)+k*width)*eta
        uniform_lower = (center-shifted_error(24))/(period+total_error)
        uniform_upper = (center+shifted_error(48)/2)/(period-total_error)
        assert arb("0.03951158269") < uniform_lower < uniform_upper < arb("0.05409882838")
        print("All seams and assignments, frozen-RH enclosure:",
              uniform_lower.str(16), uniform_upper.str(16))


def verify_hidden_reset(address_order=False):
    """Compare endpoint and paired readings with an independent uniform reset."""
    from collections import Counter, defaultdict

    cells = list(tangent_cells(4))
    cuts = [5000] + [floor_certified(5000*(period*right).exp()) for right, _, _ in cells]
    prefix = weight_prefix(cuts)
    total, count = prefix[cuts[-1]]
    assert count == 39578
    # Counts and widths for no detours, one after tick one, one at tick one,
    # and two detours. The two-detour itinerary is necessarily at ticks 1,4.
    weights = defaultdict(lambda: arb(0))
    widths = Counter()
    pieces = Counter()
    left = arb(0)
    for i, (right, visits, moves) in enumerate(cells):
        # With no wrap in four ticks, a first-tick detour never visits sheet 0.
        first = visits[0] == 0
        assert 0 <= moves <= 2 and (moves != 2 or first)
        key = (moves, first)
        weights[key] += (prefix[cuts[i+1]][0]-prefix[cuts[i]][0])/total
        widths[moves] += right-left
        pieces[moves] += 1
        left = right
    assert set(weights) == {(0, False), (1, False), (1, True), (2, True)}
    p_one = weights[1, False] + weights[1, True]
    p_two = weights[2, True]
    assert p_one > 3*p_two > 0
    assert arb("0.04506636548911") < p_two/2 < arb("0.04506636548912")
    print("Four-tick one/two detour weights:", p_one.str(15), p_two.str(15))

    def readings(offsets, paired):
        law = defaultdict(lambda: arb(0))
        for (moves, first), weight in weights.items():
            for s in range(4):
                entire = sum(offsets[(s+j) % 4] for j in range(moves))
                early = offsets[s] if first else 0
                point = (early, entire-early) if paired else entire
                law[point] += weight/4
        return law

    def tv(left_clock, right_clock, paired):
        first = readings(left_clock, paired)
        second = readings(right_clock, paired)
        return sum(abs(first[t]-second[t]) for t in first.keys() | second.keys())/2

    # Use units of 1/20 tick. The four direct rates are 4/5 and the
    # offsets sum to zero, so each displayed clock is return-calibrated.
    grouped, alternating = (1, 1, -1, -1), (1, -1, 1, -1)
    directed = (1, 2, -1, -2)
    for paired in (False, True):
        assert (tv(grouped, alternating, paired)-p_two/2).contains(0)
    assert tv(directed, directed[::-1], False).contains(0)
    assert (tv(directed, directed[::-1], True)-p_two).contains(0)
    print("Sharp class separation for either readout:", (p_two/2).str(15))
    print("Reflection separation for four distinct rates with paired readings:", p_two.str(15))

    # For y >= X >= 10^12 the frozen upper bound on |psi(y)-y|/y
    # decreases with y. A phase interval of width w costs
    # q*(2/T+w) by partial summation, prior to normalizing the masses.
    x = arb(10**12)
    q = constant*x.log()**2/x.sqrt()
    err_total = q*(2/period+1)
    def error(moves):
        return q*(2*pieces[moves]/period + widths[moves])
    assert widths[1]-error(1) > 3*(widths[2]+error(2))
    lower = (widths[2]-error(2))/(2*(1+err_total))
    assert arb("0.04494760561") < lower < arb("0.04494760562")
    print("Frozen-RH uniform lower bound on sharp class separation:", lower.str(15))
    verify_binned_clock(p_two)
    def one_detour_lower(early):
        width = arb(0)
        count = 0
        left = arb(0)
        for right, visits, moves in cells:
            if moves == 1 and (visits[0] == 0) == early:
                width += right-left
                count += 1
            left = right
        return (width-q*(2*count/period+width))/(1+err_total)

    both_lower = 2*lower
    early_lower, late_lower = one_detour_lower(True), one_detour_lower(False)
    assert early_lower > 0 and late_lower > 0
    pair_lower = both_lower*(3*both_lower+early_lower+3*late_lower)/8
    verify_shared_calibration(weights, both_lower, pair_lower)
    verify_spectral_residue(p_two, both_lower)
    verify_coherent_queries(p_two, both_lower)
    verify_axis_drift(p_two, both_lower)
    verify_path_handedness(p_two, both_lower, address_order)


def verify_axis_coupling(signs, mass, active, signed_error):
    """Certify the two-slot endpoint readout for independent, symmetric and ordered axes."""
    # Directed source masses in the order +x,-x,+y,-y,+z,-z.
    p = [sum(mass[4*i+k+1] for i,s in enumerate(signs) if s[k] == direction)
         for k in range(3) for direction in (1,-1)]
    h = [p[2*k].max(p[2*k+1]) for k in range(3)]
    off_axis = [(p[2*k]-p[2*k+1])*(1-(p[2*k]+p[2*k+1])/active) for k in range(3)]
    independent = sum(v*v for v in off_axis).sqrt()
    assert all(x < sum(h)-x for x in h)
    reversible = sum(v*v for v in h).sqrt()
    assert arb("0.00161765782105970") < independent < arb("0.00161765782105971")
    assert arb("0.21768578852483") < reversible < arb("0.21768578852484")
    print("Independent active redraw and best exchangeable endpoints:",
          independent.str(17), reversible.str(17))
    print("Spin witness for ordered cycles on actual prime-power addresses:", (2*active/3).str(17))
    # A circulation of constant mass per edge in each three-cycle retains
    # both finite marginals. Put each vertex's leftover mass on its own loop.
    circulation = 2*(p[0].min(p[2]).min(p[5])+p[1].min(p[4]).min(p[3]))
    print("Two three-cycles with both finite marginals fixed:", circulation.str(17))
    variation = sum(abs(v-active/6) for v in p)/2
    directed_upper = 2*active/3+4*variation
    assert circulation > arb("0.49354016") and directed_upper < arb("0.51413500")
    print("Marginal perturbation upper bound:", directed_upper.str(17))

    # Each signed class has four of the 32 equal log cells. Use the
    # centered indicator, so the discrepancy already includes normalization.
    radii = []
    for k in range(3):
        for direction in (1,-1):
            centered = [7 if move==k and s[k]==direction else -1
                        for s in signs for move in (-1,0,1,2)]
            radii.append(signed_error(centered)/8)
    radius = max(radii, key=float)
    assert all(r < arb(1)/24 for r in radii)
    reversible_radius = arb(3).sqrt()*radius
    assert arb(3).sqrt()*radius < arb("0.00150047423")
    print("Frozen-RH radius around sqrt(3)/8:", reversible_radius.str(16))
    activity_radius = signed_error([-3,1,1,1]*8)/4
    redraw_terms = []
    for k in range(3):
        imbalance = signed_error([s[k] if j==k else 0 for s in signs for j in (-1,0,1,2)])
        axis_radius = signed_error([3 if j==k else -1 for s in signs for j in (-1,0,1,2)])/4
        redraw_terms.append(imbalance*(1-(arb(1)/4-axis_radius)/(arb(3)/4+activity_radius)))
    redraw_upper = sum(v*v for v in redraw_terms).sqrt()
    assert redraw_upper < arb("0.001232712111")
    print("Frozen-RH upper bound for independent redraw:", redraw_upper.str(16))


    verify_uniform_axis_bound()


def verify_uniform_axis_bound(free_second=False):
    from itertools import permutations
    from flint import fmpz_mat

    # For coordinate e, a signed quarter-turn on the Bloch sphere is
    # P_e ± C_e, with P_e the axis projection and C_e the cross product.
    identity = fmpz_mat([[1,0,0],[0,1,0],[0,0,1]])
    projectors, crosses = [], []
    for k in range(3):
        for direction in (1,-1):
            proj, cross = 0*identity, 0*identity
            proj[k,k] = 1
            cross[(k+1)%3,(k+2)%3] = -direction
            cross[(k+2)%3,(k+1)%3] = direction
            projectors.append(proj)
            crosses.append(cross)
    blocks = [[projectors[j]*crosses[i]+crosses[j]*projectors[i]
               for j in range(6)] for i in range(6)]
    def endpoint(mapping):
        return sum((blocks[i][j] for i,j in enumerate(mapping)), 0*identity)
    # Uniform directed marginals give a doubly stochastic coupling after
    # scaling by 6/A. The convex endpoint norm is bounded on permutations.
    tested = 0
    maps = product(range(6), repeat=6) if free_second else permutations(range(6))
    for mapping in maps:
        matrix = endpoint(mapping)
        gram = matrix.transpose()*matrix
        # Positive semidefiniteness of 16 I - gram certifies sigma_max <= 4.
        cap = 16*identity-gram
        assert all(cap[k,k] >= 0 for k in range(3))
        assert all(cap[i,i]*cap[j,j] >= cap[i,j]**2 for i,j in ((0,1),(1,2),(2,0)))
        assert cap.det() >= 0
        if sum(gram[k,k] for k in range(3)) > 21:
            # The remaining spectrum is 16,4,4. At trace <= 21, Cauchy
            # bounds the sum of the three singular values by sqrt(63).
            assert gram.charpoly().coeffs() == [-256,144,-24,1]
        tested += 1
    mapping = (2,4,5,1,3,0)
    n = fmpz_mat([[1],[1],[-1]])
    assert all((n.transpose()*blocks[i][j]*n)[0,0] == 2 for i,j in enumerate(mapping))
    assert tested == (46656 if free_second else 720) and endpoint(mapping)*n == 4*n
    bell = endpoint((0,2,4,3,1,5))
    assert bell.transpose()*bell == 4*identity
    if free_second:
        print("All 46656 second-direction rules attain at most 2A/3 with a uniform first direction.")
    print("Uniform directed coupling maximum 2A/3; Bell witness A/2 versus spin A/3.")


def root_reference_phase():
    lower = arb("0.73908513321516064165")
    upper = arb("0.73908513321516064166")
    assert lower.cos() > lower and upper.cos() < upper
    return lower.union(upper)


def verify_berry_attention():
    """Enclose the two-arm orientation contrast with a calibrated cosine fixed point."""
    theta = root_reference_phase()
    pole_factor = ((1-theta**2)/2).sqrt()
    for height, floor in ((1, "0.28578938"), (14, "0.47510209")):
        coherence_floor = 1-arb(1)/(2*(arb(height)**2+arb(1)/4))
        assert coherence_floor*pole_factor > arb(floor)
        print("Height cutoff", height, "pole contrast lower envelope:",
              (coherence_floor*pole_factor).str(17))
    print("Pole contrast upper envelope:", pole_factor.str(17))
    for p, q in ((0, 1), (1, 2), (1, 1), (2, 1), (1, 0)):
        norm = arb(2*q*q + p*p).sqrt()
        tan_phase = p/(norm+2*q)
        sin_phase = tan_phase/(1+tan_phase**2).sqrt()
        assert sin_phase >= 0 and sin_phase <= 1
        print("Pivot", (q,q,p), "floor share", Fraction(2*q*q, 2*q*q+p*p),
              "calibrated phase factor", (theta.sin()*sin_phase).str(15))


    for depth in (1, 2, 16, 128):
        m = 3*depth
        radius = arb(m*m+1).sqrt()
        phase_tangent = 1/(radius+m)**2
        assert (phase_tangent-(radius-m)**2).contains(0)
        assert 1/(4*arb(m*m+1)) < phase_tangent < 1/(4*arb(m*m))
    print("Three primitive corner steps per frame; 36 h² tan(phi) tends to one.")
    total, mystic = 1, 0
    for _ in range(32):
        assert mystic*mystic-8*mystic*total+total*total == 1
        next_total = 8*total-mystic
        assert total*total-mystic*next_total == 1
        total, mystic = next_total, total
    odd = Fraction(7, 64)/(1-Fraction(1, 64))
    assert odd == Fraction(1, 9) and 1-2*odd == Fraction(7, 9)
    print("Spectre signed routing factor", (2*arb(15).sqrt()-7).str(17),
          "and cubic Haar parity factor", 1-2*odd)


def repeated_frame_tangents(frames):
    power = 64**frames
    central = 3*arb(3*power).sqrt()/((4*power-1)*arb(power+2).sqrt())
    corner = 1/(arb(9*frames**2+1).sqrt()+3*frames)**2
    return corner, central


def verify_coherent_addresses():
    """Certify a two-path phase comparator with prime-weighted arm intensities."""
    width = period/64
    scale = arb(10)**12
    remainder = constant*scale.log()**2/scale.sqrt()
    error = (2+width)*remainder
    visibility = (1-(error/width)**2).sqrt()
    acceptance = 2*(width-error)/(period+(2+period)*remainder)
    assert visibility > arb("0.99981") and acceptance > arb("0.03061")
    print("RH lower bounds on arm visibility and accepted mass:",
          visibility.str(14), acceptance.str(14))

    cuts = [floor_certified(5000*(j*width).exp()) for j in (0, 1, 63, 64)]
    prefix = weight_prefix(cuts)
    first, last = prefix[cuts[1]][0], prefix[cuts[3]][0]-prefix[cuts[2]][0]
    assert prefix[cuts[1]][1] == 41 and prefix[cuts[3]][1]-prefix[cuts[2]][1] == 2547
    print("First and last cells at scale 5000: visibility and acceptance",
          (2*(first*last).sqrt()/(first+last)).str(14),
          ((first+last)/prefix[cuts[-1]][0]).str(14))

    gain = root_reference_phase().sin()
    coherence = 1-arb(1)/(2*(14**2+arb(1)/4))
    threshold = arb(43)/10000
    for frames in (1, 2, 3, 9, 10):
        corner, central = repeated_frame_tangents(frames)
        separation = (corner-central)/((1+corner**2)*(1+central**2)).sqrt()
        upper = gain*abs(separation)
        lower = visibility*coherence*upper
        if frames == 2:
            assert lower > threshold
        else:
            assert upper < threshold
        print("Frame", frames, "conditional contrast in", lower.union(upper).str(14))
    corner, central = repeated_frame_tangents(3)
    # Both positive phases decrease thereafter. Their separation stays below
    # the larger of the two third-frame phases, regardless of their ordering.
    assert gain*max(corner, central) < threshold


def majority_error(n, margin):
    """Enclose a binomial left tail by a positive sum and a geometric remainder."""
    assert n % 2 == 1 and 0 < margin < 1
    p = (1+margin)/2
    q = 1-p
    k = n//2
    log_term = (arb(n+1).lgamma()-arb(k+1).lgamma()-arb(n-k+1).lgamma()
                +k*p.log()+(n-k)*q.log())
    term = log_term.exp()
    total = term
    while k:
        ratio = arb(k)*q/((n-k+1)*p)
        remainder = term*ratio/(1-ratio)
        if remainder < arb("1e-16"):
            return total.union(total+remainder)
        term *= ratio
        total += term
        k -= 1
    return total

def verify_eraser_shots():
    """Bound orientation errors for counting detections and for coherent echo pairs."""
    margin = arb(21941)/5000000
    threshold = arb(1)/20
    count = 140501
    previous = majority_error(count-2, margin)
    current = majority_error(count, margin)
    assert previous > threshold and current < threshold
    rate = arb(3061)/100000
    proposals = 4700000
    mean = proposals*rate
    shortage = (-(mean-count)**2/(2*mean)).exp()
    assert mean > count and current+shortage < threshold
    print("Majority errors at", count-2, "and", count, previous.str(17), current.str(17))
    print("Expected proposals at the admission floor:", (count/rate).str(17),
          "shortage bound at", proposals, shortage.str(12))

    corner, central = repeated_frame_tangents(2)
    delta = corner.atan()-central.atan()
    reference = root_reference_phase().sin()
    visibility = arb("0.99981")
    coherence = 1-arb(1)/(2*(14**2+arb(1)/4))
    assert visibility*coherence*reference*delta.sin() > margin
    echoes = floor_certified(arb.pi()/(4*delta)+arb(1)/2)
    assert echoes == 120
    for name, gain, trials in (("Same zero within each pair", arb(1), 5),
                               ("Independent zero on every traversal", coherence**(2*echoes), 19)):
        contrast = visibility*gain*reference*(2*echoes*delta).sin()
        risk = majority_error(trials, contrast)
        assert risk < threshold
        print(name, echoes, "echoes per trial,",
              trials, "trials, error envelope", risk.str(14))


def verify_spectral_cost():
    """Price independent parity votes at fixed depth using upper spectral moments."""
    gain_floor = arb("0.99981") * root_reference_phase().sin()
    for depth in (4, 16, 64, 256):
        corner, central = repeated_frame_tangents(depth)
        delta = corner.atan() - central.atan()
        assert 0 < delta < arb(1)/8
        low = 1/(arb(14)**2 + arb(1)/4)
        high = 1/(arb(10*depth)**2 + arb(1)/4)
        low_weight = arb(1)/(depth**2)
        mixed = low_weight*low + (1-low_weight)*high
        samples = [("shared", arb(0)), ("height-14 floor", low),
                   ("two height floors", mixed)]
        if depth == 64:
            assert 8**4 == depth**2
            total, mystics = 1, 0
            for _ in range(2):
                total, mystics = 8*total-mystics, total
            assert total == 63 and total**2-8*mystics*total+mystics**2 == 1
            double_hit = arb(1)/total**2
            samples.append(("Spectre level 2", double_hit*low+(1-double_hit)*high))
        for sample, moment in samples:
            damping = -2*(1-moment/2).log()
            pairs = floor_certified(1/(4*(delta+damping)))
            assert pairs >= 1 and 0 < 2*pairs*delta < arb.pi()/2
            margin = gain_floor*(-pairs*damping).exp()*(2*pairs*delta).sin()
            trials = floor_certified(2*arb(20).log()/margin**2) + 1
            if trials % 2 == 0:
                trials += 1
            assert (-trials*margin**2/2).exp() < arb(1)/20
            print("Depth", depth, sample, "pairs per vote", pairs, "votes", trials,
                  "total traversals", 2*pairs*trials)


def verify_heralded_loss():
    """Price the two-arm readout when a herald terminates a preparation early."""
    depth = 64
    corner, central = repeated_frame_tangents(depth)
    delta = corner.atan() - central.atan()
    reference = arb("0.99981") * root_reference_phase().sin()
    first_pass = (arb(1) + arb("0.99"))/2
    for name, eta_a, eta_b in (("asymmetric", arb(1), arb("0.99")),
                               ("balanced", first_pass, first_pass)):
        assert ((eta_a+eta_b)/2 - first_pass).contains(0)
        pair_survival = eta_a*eta_b
        loss = -pair_survival.log()/2
        pairs = floor_certified(1/(4*(delta+loss)))
        survival = pair_survival**pairs
        assert 0 < 2*pairs*delta < arb.pi()/2
        parity_margin = reference*(2*pairs*delta).sin()
        mean_vote = survival*parity_margin
        trials = floor_certified(2*arb(20).log()/mean_vote**2) + 1
        if trials % 2 == 0:
            trials += 1
        assert (-trials*mean_vote**2/2).exp() < arb(1)/20
        mean_attempts = (1+first_pass)*(1-survival)/(1-pair_survival)
        assert 0 < mean_attempts < 2*pairs
        print("Heralded", name, "depth", depth, "pairs", pairs, "trials", trials,
              "attempt cap", 2*pairs*trials, "expected attempts per preparation",
              mean_attempts.str(14))

        # Price premature losses separately from a wrong surviving vote.
        # For a zero vote on loss, this is the minimum one-trial exponential moment.
        factor = 1-survival+survival*(1-parity_margin**2).sqrt()
        stop_trials = floor_certified(arb(25).log()/(-factor.log()))+1
        assert factor**stop_trials < arb(1)/25
        length_range = 2*pairs-1
        slack = length_range*(arb(stop_trials)*arb(100).log()/2).sqrt()
        cap = floor_certified(stop_trials*mean_attempts+slack)+1
        excess = cap-stop_trials*mean_attempts
        assert (-2*excess**2/(stop_trials*length_range**2)).exp() < arb(1)/100
        assert cap < 2*pairs*trials
        print("Capped at actual attempts:", cap, "for up to", stop_trials,
              "preparations, sign risk < 0.04, overrun risk < 0.01")


def verify_loss_timing():
    """Find the smallest hard caps for timing-only decisions at one percent loss."""
    target = Fraction(1, 20)
    perfect = 1
    while Fraction(99, 100)**perfect/2 > target:
        perfect += 1
    assert Fraction(99, 100)**(perfect-1)/2 > target
    print("Perfect mark: minimum attempted passes", perfect)

    # On the positive orientation the corrected score increment is +1, -1 or 0
    # with probabilities 3/400, 1/400 and 396/400. The tie receives half credit.
    # returns stores 400**n times P(score=0); error stores 2*400**n times risk.
    returns_previous, returns = 0, 1
    denominator, error = 2, 1
    n = 0
    while 20*error > denominator:
        last_risk = Fraction(error, denominator)
        error = 400*error - 2*returns
        denominator *= 400
        numerator = (2*n+1)*396*returns - n*(396**2-12)*returns_previous
        next_returns, remainder = divmod(numerator, n+1)
        assert remainder == 0
        returns_previous, returns = returns, next_returns
        n += 1
    assert last_risk > target >= Fraction(error, denominator)
    print("Three-quarter accurate mark: minimum attempted passes", n,
          "previous and current risks", float(last_risk), float(Fraction(error, denominator)))

    # Largest single-copy timing bias with orientation supplied only by the phase.
    corner, central = repeated_frame_tangents(64)
    trace_distance = (corner.atan()-central.atan()).sin()
    overlap = (1-trace_distance**2).sqrt()
    gap = trace_distance**2/(1+overlap)
    mark_rate = arb(1)/100
    gap_per_mark = gap/mark_rate
    assert 0 < gap_per_mark < 1
    filtered_bias = (gap_per_mark*(2-gap_per_mark)).sqrt()
    efficiency_at_half_bias = gap/(1-(arb(3)/4).sqrt())
    assert trace_distance < arb("0.000006782") and filtered_bias < arb("0.000067816")
    assert arb("1.71636e-10") < efficiency_at_half_bias < arb("1.71638e-10")
    print("Depth 64 pure-state limits, scalar survival and unrestricted filter:",
          trace_distance.str(16), filtered_bias.str(16))
    print("Largest half-bias mark probability:", efficiency_at_half_bias.str(16))



def verify_one_bit_exit_record(weights, biases, calibration):
    """Enclose the best worst-prior excess error using one prior-independent bit."""
    ordered = sorted(zip(biases, range(1, len(weights)+1), weights),
                     key=lambda row: float(row[0]))
    assert all(a[0] < b[0] for a, b in zip(ordered, ordered[1:]))
    total_bias = sum(bias*weight for bias, _, weight in ordered)
    prefix_mass = arb(0)
    prefix_bias = arb(0)

    def tails(fraction):
        mass = prefix_mass + fraction*weight
        moment = prefix_bias + fraction*weight*bias
        low = moment/mass
        high = (total_bias-moment)/(1-mass)
        left = sum(w*(low-b).max(0) for b, _, w in ordered)
        right = sum(w*(b-high).max(0) for b, _, w in ordered)
        return left, right

    for rank, (bias, index, weight) in enumerate(ordered):
        if 0 < rank < len(ordered)-1:
            left_lo, right_lo = tails(0)
            left_hi, right_hi = tails(1)
            if left_lo < right_lo and left_hi > right_hi:
                break
        prefix_mass += weight
        prefix_bias += weight*bias
    else:
        raise AssertionError("Expected the crossing inside an interior exit atom")

    lo, hi = arb(0), arb(1)
    for _ in range(40):
        middle = (lo+hi)/2
        left, right = tails(middle)
        if left < right:
            lo = middle
        else:
            assert left > right
            hi = middle
    # The low tail increases throughout the bracket, the high tail decreases.
    fraction = lo.union(hi)
    optimum = (tails(lo)[0]/2).union(tails(hi)[0]/2)
    whole_atom = right_lo.min(left_hi)/2
    assert optimum < whole_atom
    print(calibration, "pass", index, "fraction sent low", fraction.str(11),
          "minimax excess risk", optimum.str(12),
          "best deterministic threshold", whole_atom.str(12))


def verify_stopped_phase():
    """Price the phase in the accessible output of the terminating pass."""
    corner, central = repeated_frame_tangents(64)
    delta = corner.atan() - central.atan()
    loss = arb(1)/100
    survival = 1-loss
    limit = 400
    gain = arb("0.99981")
    coherence = 1-1/(2*(arb(14)**2+arb(1)/4))
    weights = [survival**(j-1)*(loss if j < limit else 1)
               for j in range(1, limit+1)]
    assert (sum(weights)-1).contains(0)
    mean_length = (1-survival**limit)/loss
    assert (sum(j*w for j,w in enumerate(weights,1))-mean_length).contains(0)
    second_moment = sum(j*j*w for j,w in enumerate(weights,1))
    assert second_moment/mean_length < (2-loss)/loss
    print("400-pass cap: mean paid length", mean_length.str(14),
          "coherent small-gap coefficient at unit visibility",
          (second_moment/(2*mean_length)).str(14))
    coefficient_ratio = second_moment/mean_length**2
    assert 1 < coefficient_ratio < 2-loss
    print("Tagged / erased small-gap coefficients:", coefficient_ratio.str(14),
          "uncapped geometric limit", (2-loss).str(8))
    # In the fully coherent calibration the positive Y biases increase on this interval.
    assert limit*delta < arb.pi()/2
    biases = []
    earlier_mass = arb(0)
    earlier_signal = arb(0)
    improvement = arb(0)
    for j, weight in enumerate(weights, 1):
        bias = (j*delta).sin()
        biases.append(bias)
        improvement += weight*(earlier_mass*bias-earlier_signal)/2
        earlier_mass += weight
        earlier_signal += weight*bias
    one_risk = (1-earlier_signal)/2
    assert 0 < improvement < one_risk
    print("Fixed Y readout, erased risk and tagged two-trial risk:",
          one_risk.str(15), (one_risk-improvement).str(15))

    mean_bias = earlier_signal
    first_above = next(j for j,b in enumerate(biases,1) if b > mean_bias)
    assert biases[first_above-2] < mean_bias < biases[first_above-1]
    prior_gain = sum(w*abs(b-mean_bias) for w,b in zip(weights,biases))/4
    assert 0 < prior_gain <= improvement < 2*prior_gain
    print("First pass above the mean bias:", first_above,
          "prior maximizing the one-vote gain:", ((1+mean_bias)/2).str(16))
    print("One vote at that prior, erased and tagged risks:", one_risk.str(16),
          (one_risk-prior_gain).str(16), "gain:", prior_gain.str(16))

    verify_one_bit_exit_record(weights, biases, "Pure coherent calibration")
    from flint import acb
    first_height = acb.zeta_zero(1).imag
    first_moment = 1-1/(2*(first_height**2+arb(1)/4))
    finite_biases = [b*first_moment**j for j, b in enumerate(biases, 1)]
    assert all(a < b for a, b in zip(finite_biases, finite_biases[1:]))
    verify_one_bit_exit_record(weights, finite_biases, "First RH pair, independent draws")

    for name in ("shared in a pair", "redrawn on each pass"):
        deficit = arb(0)
        for j, weight in enumerate(weights, 1):
            attenuation = coherence**(j % 2 if name == "shared in a pair" else j)
            bias = gain*attenuation*(j*delta).sin()
            assert 0 < bias < 1
            deficit += weight*bias**2/(1+(1-bias**2).sqrt())
        # Half the product affinity bounds each sign error by symmetry with fair ties.
        trials = floor_certified((arb(25)/2).log()/(-(1-deficit).log()))+1
        assert (1-deficit)**trials/2 < arb(1)/25
        slack = (limit-1)*(arb(trials)*arb(100).log()/2).sqrt()
        cap = floor_certified(trials*mean_length+slack)+1
        excess = cap-trials*mean_length
        assert (-2*excess**2/(trials*(limit-1)**2)).exp() < arb(1)/100
        print(name, "trials", trials, "hard traversal cap", cap)


def verify_corner_prefix_radius(records):
    """Compare the worst pair against every competitor for all corner frames."""
    from itertools import combinations
    from math import lcm
    from flint import fmpz_poly

    # n = 3 + u allows every coefficient test below to cover u >= 0.
    n = fmpz_poly([3, 1])
    reference_denominator = (6*n+7)*(4*n+5)
    rays = []
    for word, marker, gate in records:
        total = lcm(*(v.denominator for v in marker))
        y, z = (int(total*v) for v in marker[1:])
        transverse = y+z
        # The axial difference equals the negative of the transverse-total difference.
        rays.append((word, (transverse, y, z), total+n*transverse, gate))
    witness = ((3,0,0), (3,0,3))
    for (u, a, du, gu), (v, b, dv, gv) in combinations(rays, 2):
        target = 2*du*dv
        coordinates = [(x*dv-y*du)*reference_denominator for x,y in zip(a,b)]
        if (u,v) == witness:
            assert gu == gv == (2,0,0,0)
            assert 6*du == (6*n+7)*a[0] and 4*dv == (4*n+5)*b[0]
            assert coordinates[0] in (target,-target)
            assert 2*coordinates[1] == 2*coordinates[2] == coordinates[0]
            continue
        for coordinate in coordinates:
            signed = coordinate if coordinate[0] >= 0 else -coordinate
            excess = signed-target
            if excess[0] > 0 and all(c >= 0 for c in excess.coeffs()):
                break
        else:
            raise AssertionError((u, v))
    print("Corner-prefix radius 1/((18h+7)(12h+5)) for h >= 1; unique pair 300,303")
    from flint import acb
    height = acb.zeta_zero(1).imag
    # Equate the two off-axis ports' combined uniform and marker probabilities.
    for address, tau in (("300", arb(7)/6), ("303", arb(5)/4)):
        crossing = 2*height**2-tau/3
        assert 399 < crossing < 400
        print("First-zero background crossover", address, crossing.str(12))


def verify_registered_ray_gaps(children):
    """Check one-frame marker reconstruction and its sharp readout tolerance."""
    from itertools import combinations
    from flint import fmpz_mat

    unit_marker = fmpz_mat([[1], [1], [1]])
    gates = native_seed_outputs()
    records = []
    for word in product(range(4), repeat=3):
        matrix = children[word[0]] * children[word[1]] * children[word[2]]
        coords = tuple(int(v) for v in matrix * unit_marker)
        marker = tuple(Fraction(v, sum(coords)) for v in coords)
        for digit in word:
            total = sum(coords)
            corner = next((j for j,x in enumerate(coords) if 2*x > total), 3)
            assert corner == digit
            if corner == 3:
                coords = tuple(total-2*x for x in coords)
            else:
                coords = tuple(2*x-total if j == corner else x for j,x in enumerate(coords))
            assert min(coords) > 0
        assert len(set(coords)) == 1
        left = sum((x//2)*place for x,place in zip(word, (4,2,1)))
        right = sum((x%2)*place for x,place in zip(word, (4,2,1)))
        records.append((word, marker, gates[8*left+right]))

    verify_corner_prefix_radius(records)
    distances = []
    for (u,x,g), (v,y,k) in combinations(records, 2):
        gap = max(abs(a-b) for a,b in zip(x,y))
        distances.append((gap,u,v,g==k))
    minimum = min(row[0] for row in distances)
    closest = [(u,v) for gap,u,v,_ in distances if gap == minimum]
    same_gate = [(u,v) for gap,u,v,equal in distances if equal and gap == minimum]
    assert minimum == Fraction(2,45) and len(closest) == 9
    assert same_gate == [((0,3,0),(0,3,3))]
    assert records[12][1] == (Fraction(5,9), Fraction(2,9), Fraction(2,9))
    assert records[15][1] == (Fraction(3,5), Fraction(1,5), Fraction(1,5))
    assert records[12][2] == records[15][2] == (2,0,0,0)
    print("Registered rays: closest pairs", len(closest),
          "with equal signed output", len(same_gate), "sharp error radius", minimum/2)


def verify_frame_signals():
    """Read the parent-frame Berry contrast for a repeated three-digit address."""
    from collections import Counter
    from flint import fmpz_mat
    from math import gcd

    corners = [fmpz_mat([[int(i == j or i == k) for j in range(3)]
                          for i in range(3)]) for k in range(3)]
    center = fmpz_mat([[int(i != j) for j in range(3)] for i in range(3)])
    children = corners + [center]
    verify_registered_ray_gaps(children)
    counts = Counter()
    for word in product(range(4), repeat=3):
        matrix = children[word[0]] * children[word[1]] * children[word[2]]
        determinant = 2**word.count(3)
        assert matrix.det() == determinant
        counts[tuple(int(x) for x in matrix.charpoly().coeffs())] += 1
        for frames in (1, 2, 9):
            columns = matrix**frames
            assert columns.det() == determinant**frames
            assert all(gcd(*(int(columns[i, j]) for i in range(3))) == 1
                       for j in range(3))
    assert counts == {(-1, 3, -3, 1): 3, (-1, 5, -5, 1): 18,
                      (-1, 5, -7, 1): 6, (-2, -7, -4, 1): 9,
                      (-2, -7, -5, 1): 18, (-4, 11, -8, 1): 9,
                      (-8, -15, -6, 1): 1}
    print("Repeated three-digit addresses: 3 inverse-square and 61 exponential.")

    # Common reference and common finite, conjugate-paired spectral sample.
    gain = root_reference_phase().sin()
    coherence = 1-arb(1)/(2*(14**2+arb(1)/4))
    threshold = arb(1)/5000
    for frames in (1, 2, 3, 9, 10):
        corner, central = repeated_frame_tangents(frames)
        basis = center**(3*frames)
        gram = basis.transpose()*basis
        squared = gram[0, 0]
        pair = gram[0, 1]
        assert all(gram[i, j] == (squared if i == j else pair)
                   for i in range(3) for j in range(3))
        direct = arb(basis.det())/(arb(squared).sqrt()*(squared+3*pair))
        assert (direct-central).contains(0)
        for name, phase, last in (("333", central, 2), ("000", corner, 9)):
            maximum = gain*phase/(1+phase**2).sqrt()
            minimum = coherence*maximum
            if frames <= last:
                assert minimum > threshold
            else:
                assert maximum < threshold
            print(name, frames, "port contrast in", minimum.union(maximum).str(12))


def verify_reserved_addresses(groups, normalizer):
    """Route four explicit sets of prime addresses without splitting their weights."""
    # Each entry specifies the prime tail length, the nonreserve prefix count,
    # and a bit mask on 40 equally spaced ranks in the prime tail.
    rules = {2: (2048, 2509, 0xb93a09f95a), 5: (2048, 7099, 0xffe1526234),
             1: (4096, 8022, 0x75a0945acf), 3: (4096, 7362, 0x92a08d5f3b)}
    sieve = prime_table(max(n for group in groups for n, _ in group))
    sent = []
    for label, group in enumerate(groups):
        selected = sorted(group)
        if label in rules:
            width, prefix, mask = rules[label]
            primes = [n for n, _ in selected if sieve[n]][-width:]
            assert len(primes) == width
            reserve = {primes[j*(width-1)//39]: j for j in range(40)}
            base = [(n,w) for n,w in selected if n not in reserve][:prefix]
            selected = base + [(n,w) for n,w in selected if n in reserve and mask & (1 << reserve[n])]
        sent.append(sum(w for _,w in selected)/normalizer)
    tv = sum(sum(abs(sent[i]-sent[cycle[j-1]]) for j,i in enumerate(cycle))/2
             for cycle in ((0,2,5), (1,4,3)))
    contrast = 2*sum(sent)/3
    assert arb("3.96930999855121920509e-16") < tv < arb("3.96930999855121920510e-16")
    assert arb("0.49354016153950481427280270030690") < contrast < arb("0.49354016153950481427280270030691")
    print("Reserved prime addresses, marginal TV and endpoint probability difference:",
          tv.str(18), contrast.str(18))


def verify_indivisible_paths(direction_precision=False):
    """Certify two endpoint probabilities using only whole prime-power addresses."""
    cuts = [floor_certified(5000*(period*j/32).exp()) for j in range(33)]
    octants = list(product((1, -1), repeat=3))
    groups = [[] for _ in range(6)]
    normalizer = arb(0)
    count = 0
    for n, weight in prime_power_atoms(cuts[0], cuts[-1]):
        count += 1
        normalizer += weight
        octant, move = divmod(bisect_left(cuts, n)-1, 4)
        if move:
            axis = move-1
            direction = 2*axis + int(octants[octant][axis] < 0)
            groups[direction].append((n, weight))
    assert count == 39578
    if direction_precision:
        verify_reserved_addresses(groups, normalizer)
        verify_uniform_axis_bound(free_second=True)
        return
    row_mass = [sum(weight for _, weight in group) for group in groups]
    sent = [arb(0) for _ in groups]
    variation = arb(0)
    for cycle in ((0, 2, 5), (1, 4, 3)):
        smallest = min(cycle, key=lambda i: float(row_mass[i]))
        target = row_mass[smallest]
        for i in cycle:
            if i == smallest:
                sent[i] = target
                continue
            assert target < row_mass[i]
            for _, weight in sorted(groups[i]):
                next_mass = sent[i]+weight
                if next_mass > target:
                    break
                assert next_mass < target
                sent[i] = next_mass
        variation += sum(abs(sent[i]-sent[cycle[j-1]]) for j, i in enumerate(cycle))/2
    variation /= normalizer
    contrast = 2*sum(sent)/(3*normalizer)
    assert arb("0.00000865734255186") < variation < arb("0.00000865734255187")
    assert arb("0.49353170945090") < contrast < arb("0.49353170945091")
    print("Deterministic prefix marginal TV and endpoint probability difference:",
          variation.str(16), contrast.str(16))

    scale = arb(10**12)
    log_x = scale.log()
    mass_error = constant*(3*log_x**2+8*log_x+16)/scale.sqrt()
    assert period-mass_error > arb("4.56465")
    atom_bound = log_x/(scale*(period-mass_error))
    assert 2*atom_bound < arb("1.211e-11") and 15*atom_bound < arb("9.080e-11")
    print("Uniform upper bounds on two and fifteen atom masses:",
          (2*atom_bound).str(16), (15*atom_bound).str(16))


def verify_midpoint_gate(axis_coupling=False):
    """Compare passive and controlled readouts on the same held coordinate axis."""
    from itertools import combinations

    axes = range(3)
    signs = list(product((1, -1), repeat=3))
    # Only the three starting signs and the first move affect this experiment.
    cuts = [floor_certified(5000*(period*j/32).exp()) for j in range(33)]
    prefix = weight_prefix(cuts)
    total, sample_count = prefix[cuts[-1]]
    assert sample_count == 39578
    mass = [(prefix[v][0]-prefix[u][0])/total for u,v in zip(cuts,cuts[1:])]
    active = sum(mass[4*i+k+1] for i in range(8) for k in axes)
    d = [sum(s[k]*mass[4*i+k+1] for i,s in enumerate(signs)) for k in axes]
    single = sum(v*v for v in d).sqrt()
    controlled = sum(abs(v) for v in d)
    assert arb("0.00241942008758") < single < arb("0.00241942008760")
    assert arb("0.00392160276689") < controlled < arb("0.00392160276690")
    assert arb("0.75013729078900") < active < arb("0.75013729078901")
    print("Held axes, normalized signed mass differences:", *(v.str(16) for v in d))
    print("One call, controlled pair, known signed directions:",
          single.str(16), controlled.str(16), active.str(16))
    print("Fixed calibrated gate with a single spin:", (controlled-min(abs(v) for v in d)).str(16))

    # Doubled rational coordinates of q b q for b a native half-unit.
    for s in signs:
        midpoint = (1, *s)
        accept = (-1, *s)
        rejected = []
        for k in axes:
            for h in (1, -1):
                after = list(midpoint)
                after[0] = -h*s[k]*midpoint[1+k]
                after[k+1] = h*s[k]*midpoint[0]
                overlap = sum(a*b for a,b in zip(after, accept))
                if h == 1:
                    assert tuple(after) == accept and overlap == 4
                else:
                    assert overlap == 0
                    rejected.append(after)
        assert all(sum(x*y for x,y in zip(u,v)) == 0 for u,v in combinations(rejected, 2))

    # A flag given before the move picks one of K calibrated sign frames.
    # Optimize the source-dependent Hamming cost over all native codebooks.
    def frontier(weights):
        from functools import reduce
        def minimum(items):
            return reduce(arb.min, items) if isinstance(weights[0], arb) else min(items)
        costs = [[sum((weights[4*i+k+1] for k in axes if u[k] != v[k]), 0*weights[0])
                  for v in signs] for i,u in enumerate(signs)]
        activity = sum(weights[4*i+k+1] for i in range(8) for k in axes)
        values = []
        for k in range(1,9):
            loss = minimum(sum(minimum(row[c] for c in centers) for row in costs)
                       for centers in combinations(range(8), k))
            values.append(activity-2*loss)
        return values

    uniform = frontier([Fraction(1,32)]*32)
    finite = frontier(mass)
    assert uniform == [Fraction(x,16) for x in (0,6,7,8,9,10,11,12)]
    assert arb("0.37940067716216") < finite[1] < arb("0.37940067716218")
    assert all(x < y for x,y in zip(finite,finite[1:]))
    print("Uniform early-flag distinguishability by number of messages:", list(map(str,uniform)))
    print("Prime-weighted early-flag distinguishability:", *(x.str(15) for x in finite))

    # Partial summation for a step function. Shared endpoints contribute
    # exactly the jump of its coefficient, also at the boundaries of the turn.
    scale = arb(10**12)
    endpoints = [scale*(j*period/32).exp() for j in range(33)]
    eta = [constant*t.log()**2/t.sqrt() for t in endpoints]
    primitive = [2*constant*(t.log()**2+4*t.log()+8)/t.sqrt() for t in endpoints]
    interiors = [a-b for a,b in zip(primitive, primitive[1:])]
    denominator = period-eta[0]-eta[-1]-sum(interiors)
    assert denominator > 0
    def signed_error(factors):
        jumps = [a-b for a,b in zip([0]+factors, factors+[0])]
        error = sum(abs(v)*e for v,e in zip(jumps,eta))
        error += sum(abs(v)*e for v,e in zip(factors,interiors))
        return error/denominator

    bounds = []
    for frame in signs:
        factors = [v[k]*frame[k] if k >= 0 else 0 for v in signs for k in (-1,0,1,2)]
        bounds.append(signed_error(factors))
    upper = max(bounds, key=float)
    assert all(bound < arb("0.00226783866") for bound in bounds)
    print("Frozen-RH upper bound for the unrevealed controlled pair:", upper.str(16))
    activity_error = signed_error([-3,1,1,1]*8)/4
    assert activity_error < arb("0.00120224383")
    print("Frozen-RH upper bound for |active mass - 3/4|:", activity_error.str(16))


    if axis_coupling:
        verify_axis_coupling(signs, mass, active, signed_error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the interval certificates.")
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--native-references", action="store_true",
                       help="check finite gate outputs and prime-power bisector margins")
    modes.add_argument("--two-turns", action="store_true",
                        help="check sheet classification and signed-reference margins on two turns")
    modes.add_argument("--block-clock", action="store_true",
                       help="check variable output lengths on the octant clock")
    modes.add_argument("--finite-memory", action="store_true",
                       help="check a stateful clock on the trajectory and at prime powers")
    modes.add_argument("--transport-reset", action="store_true",
                       help="check a transverse tangent reset before each prime-power sample")
    modes.add_argument("--observation-window", action="store_true",
                       help="check tangent shares over consecutive observation times")
    modes.add_argument("--return-clock", action="store_true",
                       help="check elapsed time for a clock calibrated on sheet returns")
    modes.add_argument("--midpoint-boundary", action="store_true",
                       help="compare finite midpoint displays by their terminal sheets")
    modes.add_argument("--untagged-clock", action="store_true",
                       help="recover return-clock offsets from anonymous ensemble readings")
    modes.add_argument("--hidden-reset", action="store_true",
                       help="compare scalar and paired clock readings under uniform initial directions")
    modes.add_argument("--address-order", action="store_true",
                       help="certify prime-weighted errors under moving seams and address reassignments")
    modes.add_argument("--midpoint-gate", action="store_true",
                       help="compare a held-axis quarter turn with two calls and a midpoint gate")
    modes.add_argument("--axis-coupling", action="store_true",
                       help="certify passive two-slot readings for correlated signed axes")
    modes.add_argument("--indivisible-paths", action="store_true",
                       help="check whole-atom path selection and endpoint precision")
    modes.add_argument("--direction-precision", action="store_true",
                       help="check a reserved prime address witness and all second-direction maps")
    modes.add_argument("--berry-attention", action="store_true",
                       help="enclose the octant orientation contrast at the root phase setting")
    modes.add_argument("--frame-signals", action="store_true",
                       help="check parent-frame octant phase decay and orientation resolution")
    modes.add_argument("--coherent-addresses", action="store_true",
                       help="compare two coherent octant addresses using prime-weighted intensities")
    modes.add_argument("--eraser-shots", action="store_true",
                       help="certify orientation trial counts and phase-swap echo budgets")
    modes.add_argument("--spectral-cost", action="store_true",
                       help="price octant traversals for shared and independently sampled phases")
    modes.add_argument("--heralded-loss", action="store_true",
                       help="price attempted traversals with immediate loss heralds")
    modes.add_argument("--loss-timing", action="store_true",
                       help="check exact risk thresholds for within-pass loss timing")
    modes.add_argument("--stopped-phase", action="store_true",
                       help="price the phase recorded at a randomly terminating pass")
    args = parser.parse_args()
    if args.stopped_phase:
        verify_stopped_phase()
    elif args.loss_timing:
        verify_loss_timing()
    elif args.heralded_loss:
        verify_heralded_loss()
    elif args.spectral_cost:
        verify_spectral_cost()
    elif args.eraser_shots:
        verify_eraser_shots()
    elif args.coherent_addresses:
        verify_coherent_addresses()
    elif args.frame_signals:
        verify_frame_signals()
    elif args.berry_attention:
        verify_berry_attention()
    elif args.indivisible_paths or args.direction_precision:
        verify_indivisible_paths(args.direction_precision)
    elif args.midpoint_gate or args.axis_coupling:
        verify_midpoint_gate(args.axis_coupling)
    elif args.native_references:
        verify_native_references()
    elif args.hidden_reset or args.address_order:
        verify_hidden_reset(args.address_order)
    elif args.untagged_clock:
        verify_untagged_clock()
    elif args.midpoint_boundary:
        verify_midpoint_boundary()
    elif args.return_clock:
        verify_return_clock()
    elif args.observation_window:
        verify_observation_window()
    elif args.transport_reset:
        verify_transport_reset()
    elif args.finite_memory:
        verify_memory_clock()
    elif args.block_clock:
        verify_block_clock()
    elif args.two_turns:
        verify_two_turns()
    else:
        verify()
