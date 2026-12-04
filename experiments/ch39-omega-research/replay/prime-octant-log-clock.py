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


def verify_cyclic_prefix_radius(children, records):
    """Test address recovery for a rotating corner frame, with either readout."""
    from itertools import combinations

    frame = children[0] * children[1] * children[2]
    assert tuple(frame.charpoly().coeffs()) == (-1, 5, -7, 1)
    expected = [
        ((Fraction(1, 754), "131", "133"), (Fraction(1, 682), "030", "033")),
        ((Fraction(3, 38306), "131", "133"), (Fraction(13, 132012), "030", "033")),
        ((Fraction(13, 2537423), "101", "103"), (Fraction(1, 134512), "030", "033")),
    ]
    for depth, (ray_only, with_gate) in enumerate(expected, 1):
        transform = frame**depth
        markers = []
        for word, marker, gate in records:
            coords = [sum(int(transform[i,j])*marker[j] for j in range(3))
                      for i in range(3)]
            total = sum(coords)
            markers.append(("".join(map(str, word)), [x/total for x in coords], gate))
        pairs = []
        for (u, x, gate_u), (v, y, gate_v) in combinations(markers, 2):
            distance = max(abs(a-b) for a,b in zip(x,y))
            pairs.append(((distance/2, u, v), gate_u == gate_v))
        for eligible, witness in (([r for r, _ in pairs], ray_only),
                                  ([r for r, same in pairs if same], with_gate)):
            minimum = min(r[0] for r in eligible)
            assert [r for r in eligible if r[0] == minimum] == [witness]
        print("012 prefix", depth, "ray radius", ray_only, "with signed gate", with_gate)


def hamilton(a, b):
    w, x, y, z = a
    t, i, j, k = b
    return (w*t-x*i-y*j-z*k, w*i+x*t+y*k-z*j,
            w*j-x*k+y*t+z*i, w*k+x*j-y*i+z*t)


def verify_registered_gate_cuts(records):
    """Resolve suffix markers after reading specified signed quaternion coordinates."""
    from collections import Counter
    from itertools import combinations

    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    scaled_identity = tuple(tuple(4*x for x in axis) for axis in basis)



    # Rows are stored at four times their physical value.
    matrices, markers = [scaled_identity], []
    for word, marker, _ in records:
        left = (1, *(2*(d//2)-1 for d in word))
        right_conjugate = (1, *(1-2*(d%2) for d in word))
        columns = [hamilton(hamilton(left, axis), right_conjugate) for axis in basis]
        matrices.append(tuple(zip(*columns)))
        transverse = marker[1]+marker[2]
        markers.append((marker[1]/transverse, 1/transverse))

    units = {tuple(4*sign*x for x in axis) for axis in basis for sign in (-1, 1)}
    units.update(product((-2, 2), repeat=4))
    for axis in range(4):
        absent = tuple(-4*x for x in basis[axis])
        assert {matrix[axis] for matrix in matrices} == units-{absent}

    def scaled_values(v):
        return {sum(x*y for x,y in zip(row, v)) for row in units}

    probe = (1, 2, 4, 17)
    assert len(scaled_values(probe)) == 24
    assert all(x % 4 == 0 for x in scaled_values(probe))
    optimal = []
    for candidate in combinations(range(1, 18), 4):
        norm = sum(x*x for x in candidate)
        if norm <= 310 and norm % 2 == 0 and len(scaled_values(candidate)) == 24:
            optimal.append(candidate)
    assert len(optimal) == 6 and all(sum(x*x for x in v) == 310 for v in optimal)
    verify_auxiliary_error(matrices[1:], markers, optimal)

    spectra = ({1: 8, 3: 8, 4: 6, 9: 1}, {1: 33, 2: 16}, {1: 65}, {1: 65})
    for width, spectrum in enumerate(spectra, 1):
        for mask in combinations(range(4), width):
            keys = [tuple(matrix[j] for j in mask) for matrix in matrices]
            counts = Counter(keys)
            assert Counter(counts.values()) == spectrum
            assert counts[keys[0]] == (9 if width == 1 else 1)

    bounds = [(4, Fraction(3,4)), (6, Fraction(5,12)), (4, Fraction(1,3)),
              (0, Fraction(1,84)), (0, Fraction(1,12)), (0, Fraction(1,4))]
    for mask, (expected_equal, coefficient) in zip(combinations(range(4), 2), bounds):
        keys = [tuple(matrix[j] for j in mask) for matrix in matrices[1:]]
        pairs = [(markers[i], markers[j]) for i,j in combinations(range(64), 2)
                 if keys[i] == keys[j]]
        equal = [abs(t-u) for (p,t),(q,u) in pairs if p == q]
        assert len(pairs) == 16 and len(equal) == expected_equal
        gaps = equal or [abs(p-q) for (p,_),(q,_) in pairs]
        assert min(gaps) == coefficient
        print("Signed gate coordinates", mask, "equal transverse proportions", len(equal),
              "leading distance coefficient", coefficient)
        if mask in ((0, 1), (2, 3)):
            verify_two_cut_radius(mask, pairs)


def verify_auxiliary_error(matrices, markers, universal_probes):
    """Price overlap of two bounded, signed integer-coordinate readouts."""
    from collections import Counter
    from itertools import combinations, permutations
    from flint import fmpq_poly

    def integer_readout(matrix, probe):
        return tuple(sum(a*b for a,b in zip(row, probe))//4 for row in matrix[2:])

    pairs = list(combinations(range(len(markers)), 2))
    parallel = [(i,j) for i,j in pairs if markers[i][0] == markers[j][0]]
    assert len(parallel) == 96

    def distance(outputs, i, j):
        return max(abs(a-b) for a,b in zip(outputs[i],outputs[j]))

    outputs = [integer_readout(matrix, (1,2,4,17)) for matrix in matrices]
    verify_common_drift(outputs, markers, pairs)
    verify_spectral_bracket(outputs, parallel)
    gaps = {(i,j): distance(outputs, i, j) for i,j in pairs}
    # With closed error boxes the middle regime admits distances 1 through 14,
    # as well as zero. Check its two endpoints to cover every intermediate set.
    for limit in (1, 14):
        possible = [(i,j) for i,j in pairs if gaps[i,j] <= limit]
        n = fmpq_poly([6, 1])
        count = verify_radius_polynomial([(markers[i], markers[j]) for i,j in possible],
                                         n, 2*(7*n+9)*(7*n+10)/7)
        assert count == (1 if limit == 1 else 2)
        rays = [(1/(3+t), p/(3+t), (1-p)/(3+t)) for p,t in markers]
        assert min(distance(rays, i, j) for i,j in possible)/2 == Fraction(2,649)
    assert gaps[int("301",4),int("332",4)] == 1
    assert gaps[int("300",4),int("303",4)] == 15

    thresholds = Counter()
    for magnitudes in universal_probes:
        for order in permutations(magnitudes):
            for signs in product((-1,1), repeat=4):
                probe = tuple(a*b for a,b in zip(order, signs))
                readings = [integer_readout(matrix, probe) for matrix in matrices]
                thresholds[min(distance(readings, i, j) for i,j in parallel)] += 1
    assert thresholds == {1: 1256, 2: 852, 3: 132, 4: 64}
    best = [integer_readout(matrix, (1,16,7,2)) for matrix in matrices]
    assert min(distance(best, i, j) for i,j in parallel) == 4
    print("Half-unit error boundary; universal probes by doubled threshold:",
          sorted(thresholds.items()))


def verify_spectral_bracket(outputs, equal_slope_pairs):
    """Find the offset and contrast gaps that first hide a transverse slope."""
    gaps = set()
    for i, j in equal_slope_pairs:
        dy = outputs[i][0] - outputs[j][0]
        dz = outputs[i][1] - outputs[j][1]
        gaps.add((max(abs(dy), abs(dz)), abs(dy-dz)))
    minimal = {(m, c) for m, c in gaps
               if not any((a, b) != (m, c) and a <= m and b <= c for a, b in gaps)}
    assert minimal == {(1, 2), (2, 0)}
    # The independent prime-window certificate encloses the first ordinate here.
    gamma = arb("14.134725142 +/- 0.000000003")
    response = 1 - (gamma * arb(2).log()).cos()
    assert arb("1.9313") < response < arb("1.9314")
    noise = arb(1)/8
    free_phase = 3*response/5
    aligned = free_phase/2
    assert arb(1)/2 < aligned + noise < 1 < free_phase + noise < arb(3)/2
    verify_poisson_reference(response, gamma)
    print("Spectral reference at log 2: minimal offset and contrast gaps", sorted(minimal))


def verify_poisson_reference(first, gamma):
    """Propagate the full Li-weighted spectrum and its omitted tail into the gate thresholds."""
    two = arb(2)
    euler = arb.const_euler()
    mass = (2 + euler - (4*arb.pi()).log())/2
    background = 6 + 4*euler - 3*arb(3).log() - 2*two.log() - 2*(2*arb.pi()).log()
    full = 1 - background/(4*two.sqrt()*mass)
    gain, noise = arb(3)/5, arb(1)/8
    fraction = ((1-noise)/gain - full)/(first-full)
    assert arb("1.3752242883") < full < arb("1.3752242884")
    assert arb("0.14944032") < fraction < arb("0.14944033")
    assert arb(1)/2 < gain*full + noise < 1 < gain*first + noise < arb(3)/2
    assert arb(1)/2 < gain*full/2 + noise < gain*first/2 + noise < 1

    height = arb(10000)
    inverse_square_tail = (((height/(2*arb.pi())).log() + 1)/(2*arb.pi()*height)
                           + arb("0.28")*(2*height.log() + arb(1)/2)/height**2)
    omitted = inverse_square_tail/mass
    retained_low = (full-2*omitted)/(1-omitted)
    retained_high = full/(1-omitted)
    assert omitted < arb("0.005772")
    assert arb("0.9479") < gain*retained_low + noise < gain*retained_high + noise < arb("0.9550")
    verify_prime_threshold_jump(gamma, mass, (1-noise)/gain)
    verify_prime_window_moments(gamma, mass, (1-noise)/gain)
    verify_rational_octant_stations(gamma, mass, (1-noise)/gain)
    verify_aperture_gains(gamma, (1-noise)/gain)
    print("Full-spectrum response", full.str(13), "first-zero mixture threshold", fraction.str(9))


def poisson_gate_calibration(delay, gamma):
    """Smooth Poisson background and first-zero response at a positive delay."""
    x = delay.exp()
    numerator = ((x-1)*(x-1).log() - (x+1)*(x+1).log() - 2*(x-1)*x.log()
                 + 2*x*(1+arb.const_euler()) + 2 - 2*(2*arb.pi()).log())
    return numerator/(4*x.sqrt()), 1-(gamma*delay).cos()


def verify_prime_threshold_jump(gamma, mass, threshold):
    """Recover the first Mangoldt atom from three synthetic compatibility thresholds."""
    two = arb(2)
    center, step = two.log(), arb(1)/1024
    kernel = (step/2).sinh()
    weight = -2*(step/2).cosh()
    calibration_error = arb("0.00001")
    # Rounded model predictions, in increasing delay order. The control removes the atom.
    examples = [(center, ("0.155269262", "0.149440322", "0.159359674")),
                (arb(0), ("0.155269262", "0.149440322", "0.143413122"))]
    for atom, rounded in examples:
        residuals = []
        uncertainty = arb(0)
        for j, observation in zip((-1, 0, 1), rounded):
            delay = center + j*step
            background, first = poisson_gate_calibration(delay, gamma)
            surplus = atom*kernel/two.sqrt() if j == 1 else arb(0)
            full = 1 - (background+surplus)/mass
            assert full < threshold < first
            fraction = (threshold-full)/(first-full)
            value = arb(observation)
            assert abs(fraction-value) < arb("0.000000002")
            if j == 0 and atom > 0:
                jump = (1-fraction)*center/((first-full)*2*two.sqrt()*mass)
                assert arb("16.22831") < jump < arb("16.22833")

            # Invert the reported threshold without passing the input atom to the inverse.
            response = 1 - threshold + (first-threshold)*value/(1-value)
            residuals.append(mass*response-background)
            # Independent absolute perturbations about each true threshold.
            loss_error = ((first-threshold)*calibration_error
                          / ((1-fraction)*(1-fraction-calibration_error)))
            uncertainty += (abs(weight) if j == 0 else 1)*loss_error

        estimate = two.sqrt()*(residuals[0]+weight*residuals[1]+residuals[2])/kernel
        bound = two.sqrt()*mass*uncertainty/kernel
        assert abs(estimate-atom) < arb("0.000001")
        assert bound < arb("0.002")
        print("Three rounded gate thresholds", *rounded, "recovered mass", estimate.str(9),
              "calibration error bound", bound.str(6))


def verify_prime_window_moments(gamma, mass, threshold):
    """Test what four outer thresholds and one interior threshold can distinguish."""
    outer = [arb(i)/1000 for i in (690, 692, 694, 696)]
    inner = arb(69315)/100000
    step = outer[1]-outer[0]
    kernel = (step/2).sinh()
    middle_weight = 2*(step/2).cosh()
    prime = arb(2).log()
    split = arb(1)/4000
    components = [(-(arb(1)/2+split).log(), prime/2),
                  (-(arb(1)/2-split).log(), prime/2)]
    models = [[(prime, prime)], components]
    # Both inputs have the same total mass and the same weighted mean of exp(-xi).
    # Include a nonzero smooth homogeneous nuisance in both simulated instruments.
    first_thresholds = []
    for count, atoms in enumerate(models, 1):
        readouts = []
        for index, delay in enumerate([*outer, inner]):
            background, first = poisson_gate_calibration(delay, gamma)
            hinge = sum((weight*(-position/2).exp()*((delay-position)/2).sinh()
                         for position, weight in atoms if delay > position), arb(0))
            nuisance = ((delay-prime)/2).sinh()/50
            full = 1 - (background+hinge+nuisance)/mass
            assert full < threshold < first
            fraction = (threshold-full)/(first-full)
            if count == 1:
                first_thresholds.append(fraction)
            elif index < 4:
                assert abs(fraction-first_thresholds[index]) < arb("0.00000001")
            else:
                assert fraction-first_thresholds[index] > arb("0.004")
            noisy = fraction+arb("0 +/- 0.00001")
            response = 1-threshold+(first-threshold)*noisy/(1-noisy)
            readouts.append(mass*response-background)

        # The two differences remove the unknown homogeneous response.
        t0, t1, t2, t3, interior = readouts
        left = t0-middle_weight*t1+t2
        right = t1-middle_weight*t2+t3
        assert left > 0 and right > 0
        low_weight = (outer[1]/2).exp()*left
        high_weight = (outer[2]/2).exp()*right
        total = (low_weight+high_weight)/kernel
        # Compute -log(N/M) near the left endpoint to avoid interval cancellation.
        location = outer[1]-(1-(1-(-step).exp())*high_weight/(low_weight+high_weight)).log()
        assert abs(total-prime) < arb("0.004")
        assert abs(location-prime) < arb("0.000012")

        def extend(lo, hi):
            return (((outer[hi]-inner)/2).sinh()*readouts[lo]
                    + ((inner-outer[lo])/2).sinh()*readouts[hi])/kernel

        gap = interior - extend(0, 1).max(extend(2, 3))
        if count == 1:
            assert abs(gap) < arb("0.000002")
        else:
            assert arb("0.000058") < gap < arb("0.000064")
        print("Positive masses in window", count, "mass error", (total-prime).abs_upper().str(5),
              "position error", (location-prime).abs_upper().str(5), "interior surplus", gap.str(8))


def verify_rational_octant_stations(gamma, mass, threshold):
    """Realize five spectral exposures on a primitive octant edge."""
    two = arb(2)
    prime = two.log()
    split = arb(1)/4000
    inverse_positions = [arb(1)/2+split, arb(1)/2-split]
    lower, upper = (-x.log() for x in inverse_positions)

    def less(a, b):
        if a < b:
            return True
        assert a > b, (a, b)
        return False

    def response(delay, positions):
        x = delay.exp()
        background, first = poisson_gate_calibration(delay, gamma)
        ramp = sum(((x*r-1).nonnegative_part() for r in positions), arb(0))*prime/len(positions)
        full = 1-(background+ramp/(2*x.sqrt()))/mass
        return full, first, background

    single = [arb(1)/2]
    leg_loss, leg_first, _ = response(prime/2, single)
    assert arb("0.95199") < leg_loss < arb("0.95201") < threshold
    assert arb("0.8147") < leg_first < arb("0.8148") < threshold

    # Every primitive edge direction first appears as one mediant.
    intervals = [((0, 1), (1, 0))]
    eligible = [dict(), dict()]
    cutoff = arb(3).log()
    for depth in range(1, 13):
        children = []
        for left, right in intervals:
            p, q = (left[i]+right[i] for i in range(2))
            children.extend([(left, (p, q)), ((p, q), right)])
            if p == q:
                continue
            k = arb(p)/q
            leg = (1+k*k).log()/2
            delay = prime/2+leg
            if not less(delay, cutoff) or not (less(delay, lower) or less(upper, delay)):
                continue
            full, first, _ = response(delay, single)
            if less(full, threshold) and less(threshold, first):
                full_leg, first_leg, _ = response(leg, single)
                if less(full_leg, threshold) and less(first_leg, threshold):
                    eligible[int(p > q)][Fraction(p, q)] = depth
        if depth == 11:
            assert [len(group) for group in eligible] == [1, 5]
        intervals = children
    assert [len(group) for group in eligible] == [2, 10]
    slopes = [Fraction(10, 11), Fraction(11, 12), Fraction(12, 11), Fraction(11, 10)]
    assert [eligible[int(k>1)][k] for k in slopes] == [11, 12, 12, 11]

    def extend(x, left, right):
        x0, y0 = left
        x1, y1 = right
        return ((x1-x)*y0+(x-x0)*y1)/(x1-x0)

    for positions in (single, inverse_positions):
        samples = []
        for slope in [*slopes, Fraction(1)]:
            k = arb(slope.numerator)/slope.denominator
            x = (2*(1+k*k)).sqrt()
            full, first, background = response(x.log(), positions)
            assert full < threshold < first
            fraction = (threshold-full)/(first-full)
            noisy = fraction+arb("0 +/- 0.00001")
            measured = mass*(1-threshold+(first-threshold)*noisy/(1-noisy))-background
            samples.append((x, 2*x.sqrt()*measured))
            if slope == 1 and len(positions) == 1:
                assert arb("0.14944032") < fraction < arb("0.14944033")
        target, value = samples[-1]
        gap = value-extend(target,*samples[:2]).max(extend(target,*samples[2:4]))
        if len(positions) == 1:
            assert abs(gap) < arb("0.00008")
        else:
            assert arb("0.00009") < gap < arb("0.00020")
        print("Rational octant stations at depths 11,12,12,11,1",
              "masses",len(positions),"fifth excess endpoints", gap.lower().str(8),gap.upper().str(8))
    phase = -(3-2*two.sqrt()).atan()
    assert arb("-0.169919") < phase < arb("-0.169918")


def verify_inherited_apertures(children):
    """Certify the sharp cell delays and one common rational angle in all 64 cells."""
    from itertools import combinations, permutations
    from flint import fmpz_mat

    # Local nonnegative coefficients for one representative of each axis-permutation orbit.
    rays = {
        (0, 0, 0): ((223, 68, 1), (22, 1, 7)),
        (0, 0, 1): ((41, 125, 40), (3, 0, 70)),
        (0, 0, 3): ((5, 123, 69), (2, 9, 41)),
        (0, 1, 0): ((0, 28, 1), (23, 48, 235)),
        (0, 1, 1): ((41, 188, 4), (4, 7, 14)),
        (0, 1, 2): ((1, 0, 0), (0, 0, 1)),
        (0, 1, 3): ((76, 7, 0), (11, 11, 69)),
        (0, 3, 0): ((0, 1, 0), (1, 7, 13)),
        (0, 3, 1): ((8, 31, 0), (13, 13, 46)),
        (0, 3, 3): ((0, 1, 0), (21, 45, 89)),
        (3, 0, 0): ((17, 87, 13), (7, 8, 18)),
        (3, 0, 1): ((123, 1519, 161), (8, 64, 241)),
        (3, 0, 3): ((17, 169, 53), (15, 5, 41)),
        (3, 3, 0): ((17, 55, 3), (17, 6, 30)),
        (3, 3, 3): ((53, 5, 13), (1, 13, 5)),
    }
    diameters = {}
    child_matrices = {}
    pivot_types = []
    for word, ray_pair in rays.items():
        for perm in permutations(range(3)):
            suffix = tuple(3 if digit == 3 else perm[digit] for digit in word)
            if suffix in diameters:
                continue
            matrix = children[suffix[0]] * children[suffix[1]] * children[suffix[2]]
            gram = matrix.transpose()*matrix
            squared_cosines = [Fraction(int(gram[i,j])**2, int(gram[i,i]*gram[j,j]))
                               for i,j in combinations(range(3),2)]
            diameters[suffix] = min(squared_cosines)
            child_matrices[suffix] = matrix
            minors = []
            for pivot in range(3):
                i,j = sorted({0,1,2}-{pivot})
                minors.append(int(gram[pivot,pivot]*gram[i,j]-gram[pivot,i]*gram[pivot,j]))
            pivot_types.append(min(minors))
            coefficients = fmpz_mat([[v[perm.index(i)] for v in ray_pair] for i in range(3)])
            assert min(coefficients.entries()) >= 0
            pair = matrix*coefficients
            products = pair.transpose()*pair
            assert products[0,1] > 0
            assert 126*products[0,1]**2 == 121*products[0,0]*products[1,1]
    assert set(diameters) == set(product(range(4), repeat=3))
    widest, tightest = min(diameters.values()), max(diameters.values())
    assert widest == Fraction(81,100) and tightest == Fraction(121,126)
    assert {w for w,v in diameters.items() if v == widest} == {
        (i,i,j) for i in range(3) for j in (i,3)}
    assert {w for w,v in diameters.items() if v == tightest} == set(permutations(range(3)))
    assert [sum(x>0 for x in pivot_types), pivot_types.count(0), sum(x<0 for x in pivot_types)] == [25,15,24]

    verify_fixed_pivot_readouts(child_matrices, children)
    print("Inherited apertures",widest,tightest,"64 exact rational common-angle pairs")


def verify_fixed_pivot_readouts(cells, children):
    """Test exact shared readout and enclose a forbidden target in all 64 closed cells."""
    target = Fraction(7, 256)
    gain = 2 * arb(2).log() / (arb(263) / 256).log()
    planes = {
        (1, 1, 1): ((1, 0, 0), (0, 0, 1)),
        (0, 1, 1): ((0, 0, 1), (1, -1, 0)),
        (0, 1, 2): ((2, -3, 0), (3, 2, -13)),
    }

    def dot(left, right):
        return sum(x*y for x,y in zip(left, right))

    signatures = []
    for word, (u, v) in planes.items():
        pivot = tuple(int(cells[word][i, 1]) for i in range(3))
        assert dot(pivot, u) == dot(pivot, v) == dot(u, v) == 0
        a, b = dot(u, u), dot(v, v)
        residues = {(a*x*x + b*y*y) % 128 for x in range(128) for y in range(128)
                    if (x | y) & 1}
        classes = set()
        for residue in residues:
            power = residue & -residue
            assert power and 8*power <= 128
            classes.add(((power.bit_length()-1) % 2, (residue // power) % 8))
        signatures.append(classes)
    assert signatures[0] & signatures[1] == {(0, 1), (1, 1)}
    assert signatures[2] == {(0, 3), (0, 5), (1, 3), (1, 5)}
    print("Fixed-pivot dyadic square classes for 111, 011, 012:", [sorted(s) for s in signatures])

    farthest = {}
    brackets = {bits: [] for bits in (12, 18, 24)}
    for word, matrix in cells.items():
        gram = matrix.transpose() * matrix
        norm = int(gram[1, 1])
        edges = []
        for j in (0, 2):
            mixed = int(gram[1, j])
            discriminant = norm * int(gram[j,j]) - mixed**2
            edges.append((Fraction(discriminant, mixed**2), discriminant, mixed))
        farthest[word], discriminant, mixed = max(edges)
        assert farthest[word] > target
        for bits, pairs in brackets.items():
            denominator = 2**bits

            def squared_tangent(m):
                return Fraction(discriminant * m**2, (norm*denominator + mixed*m)**2)

            lo, hi = 0, 1
            while squared_tangent(hi) < target:
                hi *= 2
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if squared_tangent(mid) < target:
                    lo = mid
                else:
                    hi = mid
            lower, upper = squared_tangent(lo), squared_tangent(hi)
            assert lower < target < upper
            pairs.append((lower, upper))
    assert min(farthest.values()) == Fraction(1, 27)
    assert {w for w in cells if farthest[w] == Fraction(1, 27)} == {(0,1,2), (2,1,0)}
    print("Fixed-pivot minimum farthest-vertex squared tangent:", min(farthest.values()))
    print("Calibrated gain at 7/256:", gain.str(14))
    verify_native_prime_brackets(cells, children, gain, target)
    error_bounds = {12: "0.000471", 18: "0.00000622", 24: "0.00000008411"}
    for bits, pairs in brackets.items():
        assert len(pairs) == 64
        # The logarithm is increasing. These two endpoints bound all 64 brackets.
        ends = (min(low for low, high in pairs), max(high for low, high in pairs))
        ratios = [(1 + r) / (1 + target) for r in ends]
        errors = [abs((arb(q.numerator) / q.denominator).log()) * gain/2 for q in ratios]
        max_error = errors[0].max(errors[1])
        assert max_error < arb(error_bounds[bits])
        print("Dyadic edge parameter:", bits, "fractional bits; maximum endpoint error:",
              max_error.str(14))


def verify_native_prime_brackets(cells, children, gain, target):
    """Bound log(2) using actual corner descendants and the inherited memory pivot."""
    tolerances = [arb("1e-3"), arb("1e-5"), arb("1e-7")]
    depths = [{} for _ in tolerances]
    derivatives = {}
    orbits = {}
    tapes = []

    def delay_error(r):
        ratio = (1 + r) / (1 + target)
        return abs((arb(ratio.numerator) / ratio.denominator).log()) * gain/2

    for word, matrix in cells.items():
        pivot = 1
        gram = matrix.transpose() * matrix
        norm = int(gram[pivot, pivot])
        eligible = []
        tape_candidates = []
        for other in (0, 2):
            mixed = int(gram[pivot, other])
            discriminant = norm * int(gram[other, other]) - mixed**2
            edge_max = Fraction(discriminant, mixed**2)
            if edge_max <= target:
                continue
            orbits[word, other] = verify_edge_return_form(norm, mixed, discriminant)
            # Uniform derivative upper bound in u=p/(p+q) on this edge, divided by g.
            eligible.append(Fraction(discriminant*norm, min(norm, mixed)**3))

            def squared_tangent(p, q):
                return Fraction(discriminant*p*p, (norm*q + mixed*p)**2)

            low, high = (0, 1), (1, 0)
            errors = [delay_error(squared_tangent(*pair)) for pair in (low, high)]
            descendant = matrix
            address = []
            depth = 0
            for index, tol in enumerate(tolerances):
                while not all(err < tol for err in errors):
                    assert any(err > tol for err in errors)
                    p, q = low[0]+high[0], low[1]+high[1]
                    r = squared_tangent(p, q)
                    assert r != target
                    if r < target:
                        low = p, q
                        errors[0] = delay_error(r)
                        descendant = descendant * children[other]
                        address.append(other)
                    else:
                        high = p, q
                        errors[1] = delay_error(r)
                        descendant = descendant * children[pivot]
                        address.append(pivot)
                    depth += 1
                    assert high[0]*low[1] - high[1]*low[0] == 1
                    assert depth <= 10000
                for j, (p, q) in zip((pivot, other), (low, high)):
                    assert all(descendant[i,j] == q*matrix[i,pivot] + p*matrix[i,other]
                               for i in range(3))
                if word not in depths[index] or depths[index][word] > depth:
                    depths[index][word] = depth
            # Continue within the same bracket to a common three-level frame boundary.
            if depth <= 66:
                while len(address) < 66:
                    p, q = low[0]+high[0], low[1]+high[1]
                    if squared_tangent(p, q) < target:
                        low, digit = (p, q), other
                    else:
                        high, digit = (p, q), pivot
                    address.append(digit)
                    descendant = descendant * children[digit]
                for j, (p, q) in zip((pivot, other), (low, high)):
                    assert all(descendant[i,j] == q*matrix[i,pivot] + p*matrix[i,other]
                               for i in range(3))
                assert squared_tangent(*low) < target < squared_tangent(*high)
                assert all(delay_error(squared_tangent(*pair)) < tolerances[-1] for pair in (low,high))
                tape_candidates.append((depth, tuple(address)))
        tapes.append(word + min(tape_candidates)[1])
        derivatives[word] = min(eligible)
    summarize_edge_returns(orbits)
    verify_joint_prime_heights(cells, orbits, gain, target)
    verify_clock_splices(cells, gain)
    verify_inherited_turns(cells, gain)
    verify_exact_prime_path(cells, children, gain)
    verify_quantum_prototile()
    verify_gate_tomography(False)
    verify_native_address_tapes(tapes)
    worst_derivative = max(derivatives.values())
    assert worst_derivative == 1
    print("Native edge slope bound divided by gain:", worst_derivative)
    for tol, result, expected in zip(tolerances, depths, [(8,34), (14,61), (20,65)]):
        assert len(result) == 64
        limits = (min(result.values()), max(result.values()))
        assert limits == expected
        words = ["".join(map(str,w)) for w,v in sorted(result.items()) if v == limits[1]]
        print("Native prime edge bracket tolerance", tol.str(3), "additional depths", *limits,
              "three-level frames", (limits[1]+2)//3, "worst cells", *words)


def verify_edge_return_form(norm, mixed, discriminant):
    """Follow the signed integer form for the squared tangent target 7/256."""
    from math import gcd
    from flint import fmpz_mat

    lower = -7 * norm**2
    cross = -14 * norm * mixed
    upper = 256 * discriminant - 7 * mixed**2
    divisor = gcd(gcd(abs(lower), abs(cross)), abs(upper))
    start = (lower // divisor, cross // divisor, upper // divisor)
    form = start
    visited = set()
    transform = fmpz_mat([[1,0],[0,1]])
    while form not in visited:
        visited.add(form)
        previous = form
        a,b,c = form
        assert a < 0 < c and a+b+c != 0
        if a+b+c < 0:
            form = (a+b+c, b+2*c, c)
            transform = transform * fmpz_mat([[1,0],[1,1]])
        else:
            form = (a, b+2*a, a+b+c)
            transform = transform * fmpz_mat([[1,1],[0,1]])
        a,b,c = form
        former_endpoint = a-b+c
        before = ((former_endpoint, b-2*c, c) if former_endpoint < 0
                  else (a, b-2*a, former_endpoint))
        assert before == previous
    assert form == start and transform.det() == 1 and min(transform.entries()) > 0
    a,b,c = start
    binary = fmpz_mat([[2*a,b],[b,2*c]])
    assert transform.transpose()*binary*transform == binary
    for power in (transform, transform*transform):
        q,p = int(power[0,0]), int(power[1,0])
        trace = int(power[0,0] + power[1,1])
        assert 256 * discriminant * p**2 * trace**2 == 7 * (norm*q+mixed*p)**2 * (trace**2-4)
    return len(visited), transform


def summarize_edge_returns(orbits):
    assert len(orbits) == 112 and len({w for w,j in orbits}) == 64
    lengths = {key: data[0] for key,data in orbits.items()}
    assert min(lengths.values()) == 33 and max(lengths.values()) == 9053
    assert {key for key,value in lengths.items() if value == 9053} == {
        ((3,3,0),2), ((3,3,2),0), ((3,3,3),0), ((3,3,3),2)}
    length, matrix = orbits[(1,1,1),0]
    assert length == 33 and matrix.tolist() == [[64,579],[21,190]]
    gain = 2 * arb(2).log() / (arb(263)/256).log()
    print("Fixed addresses: 112 eligible edges in 64 children; integer-form periods 33 to 9053; exact trace law at both returns")
    for cycle, height in enumerate([219963, 14190850588], 1):
        power = matrix**cycle
        q,p = int(power[0,1]), int(power[1,1])
        ratio = (1 + Fraction(p*p, (q+3*p)**2)) / (1+Fraction(7,256))
        error = (arb(ratio.numerator) / ratio.denominator).log() * gain/2
        assert height*error < arb.pi() < (height+1)*error
        print("111 upper endpoint, periods",cycle,"integer observing height",height,
              "scaled error", (height*error).str(14))


def verify_native_address_controls(labels, prime_bins):
    """Measure six-bit gate addresses using bounded reversible classical controls."""
    from collections import Counter
    from flint import arb, fmpz_mat
    def contrasts(labels, raw):
        return [[int((group, ray) == (basis, slot)) - int((group, ray) == (basis, 3))
                 for group, ray in labels] for basis in range(int(raw), 3) for slot in range(3)]
    def parity(x):
        return (-1)**x.bit_count()
    def frequencies(rows):
        return {s for s in range(1,64)
                if any(sum(v*parity(a&s) for a,v in enumerate(row)) for row in rows)}
    def covered_by_degree(support):
        weights={s.bit_count() for s in support}
        return {s for s in range(1,64) if s.bit_count() in weights}
    def next_reach(previous):
        # Pulling back a Walsh character toggles the control index if its target is present.
        return previous | {m^(1<<c) for m in previous for t in range(6) if m&(1<<t)
                           for c in range(6) if c!=t}
    def readdress(index, circuit):
        wires, flip, xors = circuit
        result=sum(((index>>w)&1)<<k for k,w in enumerate(wires))
        for c,t in xors:
            result ^= ((result>>c)&1)<<t
        return result^flip
    def control_matrix(labels, raw, circuits):
        matrix=[[1]*64]
        for circuit in circuits:
            matrix.extend(contrasts([labels[readdress(j,circuit)] for j in range(64)], raw))
        return matrix
    def report_geometry(labels):
        for raw in (False,True):
            rows=contrasts(labels,raw)
            support=frequencies(rows)
            reachable=covered_by_degree(support)
            sizes=[len(reachable)]
            for _ in range(2):
                reachable=next_reach(reachable)
                sizes.append(len(reachable))
            assert sizes==[50,62,63]
            print('raw',raw,'flips alone',len(support),'Walsh degrees',sorted(Counter(m.bit_count() for m in support).items()),'ranks',sizes)
        cols=lambda j: sum(((j>>(2*k))&1)<<k for k in range(3))
        rows=lambda j: cols(j>>1)
        for raw in (False,True):
            for row in contrasts(labels,raw):
                assert all(sum(x for j,x in enumerate(row) if f(j)==outer)==0 for outer in range(8) for f in (cols,rows))
    def report_prime(prime_bins):
        for x in (64,4096,65536):
            mass=prime_bins(x)
            total=sum(mass)
            weight=[v/total for v in mass]
            parity_mean=sum(parity(j)*v for j,v in enumerate(weight))
            lower=parity_mean-64*min(v for j,v in enumerate(weight) if parity(j)==1)
            upper=parity_mean+64*min(v for j,v in enumerate(weight) if parity(j)==-1)
            empty=[sum(v.is_zero() for j,v in enumerate(weight) if parity(j)==sign) for sign in (1,-1)]
            expected={64:([25,22],'-0.231656555444','0'), 4096:([0,0],'0.0134601146747','1.15883130576'), 65536:([0,0],'-0.00939734446345','1.82277558989')}
            zero_counts,center,width=expected[x]
            assert empty==zero_counts
            assert abs(parity_mean-arb(center))<arb("1e-11") and abs((upper-lower)-arb(width))<arb("1e-11")
            print('dyadic start',x,'parity',parity_mean.str(12),'zeros (+,-)',empty,'eligible parity interval',lower.str(12),upper.str(12),'width',(upper-lower).str(12))


    def verify_circuits(labels):
        controls = (
            (False, -135182755611803648, [
                ((1, 5, 2, 4, 0, 3), 44, ((5, 4), (4, 0))),
                ((2, 3, 4, 1, 5, 0), 2, ((5, 4), (3, 0))),
                ((4, 3, 5, 1, 2, 0), 35, ((0, 2), (2, 1))),
                ((2, 0, 1, 5, 4, 3), 23, ((2, 4), (4, 2))),
                ((2, 1, 0, 3, 5, 4), 27, ((0, 5), (3, 5))),
                ((5, 4, 1, 3, 0, 2), 6, ((3, 2), (2, 4))),
                ((0, 4, 1, 5, 3, 2), 46, ((0, 2), (1, 2))),
            ]),
            (True, 138678525293224519631865118720, [
                ((1, 4, 0, 5, 3, 2), 56, ((2, 3), (1, 4))),
                ((3, 5, 2, 4, 0, 1), 26, ((2, 3), (5, 0))),
                ((3, 4, 2, 5, 0, 1), 53, ((2, 0), (2, 5))),
                ((1, 3, 2, 4, 0, 5), 3, ((3, 2), (4, 5))),
                ((3, 0, 1, 2, 5, 4), 21, ((1, 0), (1, 2))),
                ((0, 3, 1, 5, 4, 2), 55, ((2, 0), (5, 2))),
                ((3, 0, 2, 1, 4, 5), 27, ((1, 5), (1, 0))),
                ((5, 4, 3, 1, 0, 2), 4, ((3, 0), (2, 4))),
                ((3, 2, 0, 1, 4, 5), 30, ((2, 1), (5, 2))),
                ((0, 4, 2, 3, 1, 5), 13, ((3, 0), (0, 4))),
                ((5, 0, 2, 1, 3, 4), 36, ((0, 5), (1, 2))),
            ]),
        )
        for raw,determinant,circuits in controls:
            for wires,flip,operations in circuits:
                assert sorted(wires) == list(range(6)) and 0 <= flip < 64
                assert len(operations) <= 2 and all(0 <= c < 6 and 0 <= t < 6 and c != t for c,t in operations)
            matrix=fmpz_mat(control_matrix(labels,raw,circuits))
            product=matrix.transpose()*matrix if raw else matrix
            assert product.det()==determinant and determinant!=0
            print("Controlled-XOR address settings",len(circuits),"certificate",determinant)
        # Extract only the missing six-way parity from four settings of the raw instrument.
        # Bit numbers run from the least significant bit at zero.
        coefficients=[0]*64
        for offset in range(4):
            circuit=(range(6),offset,((2,0),(5,1)))
            decoded=[labels[readdress(j,circuit)] for j in range(64)]
            first,second,third=contrasts(decoded,True)[:3]
            for j in range(64):
                coefficients[j]+=parity(offset)*(first[j]-second[j]-third[j])
        assert coefficients==[parity(j) for j in range(64)]
        changes=sum(a!=b for a,b in zip(coefficients,coefficients[1:]))
        assert changes==42 and 2+2*changes==86
        print("Four raw settings return all 64 parity coefficients exactly; endpoint error factor",2+2*changes)

    report_geometry(labels)
    verify_circuits(labels)
    report_prime(prime_bins)


def certify_stability():
    from fractions import Fraction as F
    from itertools import combinations, product
    from math import gcd
    rows=[(1,*s) for s in product((-1,1), repeat=3)]
    weights=(3,1,2,0)
    rays=set()
    for q in product(range(-2,3),repeat=4):
        if not any(q):continue
        pivot=next(i for i in q if i)
        # Select one integral primitive representative of each ray.
        norm_gcd=gcd(*q)
        if pivot>0 and norm_gcd==1:rays.add(q)
    records=[]
    for q in sorted(rays):
        norm=sum(k*k for k in q)
        p=[sum(x*y for x,y in zip(q,r))**2 for r in rows]
        weighted=sum(k*x*x for k,x in zip(weights,q))
        records.append((q,norm,p,weighted))
    low=high=0
    for (q,n,p,m),(r,h,b,k) in combinations(records,2):
        # delta^2 = 4 sum (p_i-b_i)^2 + (mu_q-mu_r)^2.
        # Scale by 144*n^2*h^2, leaving only integers in the inner loop.
        scale=9*sum((h*x-n*y)**2 for x,y in zip(p,b))+16*(h*m-n*k)**2
        sin2=(n*h-sum(i*j for i,j in zip(q,r))**2)*n*h
        assert 16*sin2<=scale<=288*sin2
        low+=scale==16*sin2
        high+=scale==288*sin2
    print('pure stability',len(records),'rays',len(records)*(len(records)-1)//2,'pairs',low,'lower equalities',high,'upper equalities')
    delta=lambda a,b:sum(w*(x-y) for w,x,y in zip(weights,a,b))/3
    a=(F(1,2),0,0,F(1,2))
    b=(0,F(1,2),F(1,2),0)
    assert delta(a,b)==0 and all(x*y==0 for x,y in zip(a,b))
    assert sum(x*x for x in a)==sum(x*x for x in b)==F(1,2)
    print('orthogonal rank-two alias: same port 1/2, same purity 1/2')



def verify_commuting_clock_ports():
    """Read the four compatible pairs from the original signed quaternion gates."""
    from fractions import Fraction
    from itertools import product
    from math import lcm

    def gate(word, ray):
        digits = tuple(map(int, word))
        left = (1, *(2*(d//2)-1 for d in digits))
        right = (1, *(1-2*(d%2) for d in digits))
        return tuple(Fraction(x,4) for x in hamilton(hamilton(left,ray),right))

    def outcome(word, ray, sign, used):
        def follow(words, state):
            for w in words:
                state = gate(w,state)
                used.append(state)
            return state
        u = follow(('000',word),ray)
        v = follow((word,'000'),ray)
        joint = tuple((x+sign*y)/2 for x,y in zip(u,v))
        used.append(joint)
        return follow((word,word,'000','000'),joint)

    def squared(ray):
        return sum(x*x for x in ray)

    for d,c in ((2,1),(5,2),(12,5),(29,12)):
        ray = (d+c,c-d,d+c,d-c)
        scores = []
        used = []
        for a,b in product(('003','012'),('120','300')):
            expectation = 0
            mass = 0
            for s,t in product((1,-1),repeat=2):
                ab = outcome(b,outcome(a,ray,s,used),t,used)
                ba = outcome(a,outcome(b,ray,t,used),s,used)
                assert ab == ba
                probability = squared(ab)/squared(ray)
                mass += probability
                expectation += s*t*probability
            assert mass == 1
            scores.append(expectation)
        total = sum(scores[:3])-scores[3]
        assert total == Fraction(2*(d*d-c*c+2*d*c),d*d+c*c)
        guard = lcm(*(x.denominator for state in used for x in state))
        assert guard == 2
        print('joint native clock ports',ray,'correlations',*(str(q) for q in scores),
              'CHSH',total,'integer scale',guard)

    def signed(word, ray):
        plus = outcome(word,ray,1,[])
        minus = outcome(word,ray,-1,[])
        return tuple(p-m for p,m in zip(plus,minus))

    def controlled(control,target,ray):
        positive = outcome(control,ray,1,[])
        negative = signed(target,outcome(control,ray,-1,[]))
        return tuple(p+n for p,n in zip(positive,negative))

    def swap(ray):
        first = controlled('003','300',ray)
        second = controlled('120','012',first)
        return controlled('003','300',second)

    normal = (1,-1,-1,-1)
    for i in range(4):
        axis = tuple(int(i==j) for j in range(4))
        expected = tuple(x-Fraction(normal[i]*h,2) for x,h in zip(axis,normal))
        assert swap(axis)==expected
    origin = (1,-1,0,0)
    endpoint = swap(origin)
    midpoint = tuple(i+j for i,j in zip(origin,endpoint))
    conjugate = (origin[0], *(-i for i in origin[1:]))
    double = hamilton(hamilton(midpoint,conjugate),midpoint)
    assert midpoint==(1,-1,1,1) and endpoint==(0,0,1,1)
    assert double==tuple(squared(midpoint)*j for j in endpoint)
    print('observer swap midpoint',*(int(i) for i in midpoint),'ternary double',*(int(i) for i in double))

    def transport(a, b, c):
        inv = (b[0], *(-v for v in b[1:]))
        return hamilton(hamilton(a, inv), c)

    start, anchor, direction = (1,1,0,0), (1,0,0,0), (0,0,1,0)
    transported = swap(transport(start, anchor, direction))
    reverse = transport(swap(direction), swap(anchor), swap(start))
    forward = transport(swap(start), swap(anchor), swap(direction))
    def dot4(a, b):
        return sum(x*y for x,y in zip(a,b))
    assert dot4(transported,reverse)**2 == squared(transported)*squared(reverse) > 0
    assert squared(forward) > 0 and dot4(transported,forward) == 0

    def pair_statistics(scale):
        ray = (scale,-1,scale,1)
        assert all(dot4(ray,signed(word,ray)) == 0 for word in ('003','012','120','300'))
        def correlation(word):
            return dot4(ray,signed('003',signed(word,ray)))/squared(ray)
        agreement = (1+correlation('300'))/2
        assert agreement == scale**2/(1+scale**2)
        return agreement,correlation('120')

    marks = tuple(map(Fraction,(1,'9/8','5/4')))
    (p0,z0),(pm,zm),(p1,z1) = map(pair_statistics,marks)
    mix = (pm-p0)/(p1-p0)
    assert (1-mix)*z0+mix*z1 < zm
    a,b = marks[0],marks[-1]
    fidelity = (1+a*b)**2/((1+a*a)*(1+b*b))
    assert fidelity == (1+a*b)**2*(1-p0)*(1-p1) == Fraction(81,82)
    print('observer parity agreements',p0,pm,p1,'fidelity',fidelity,
          'mixture and single-mark second correlation',(1-mix)*z0+mix*z1,zm)


    from flint import acb
    G = (arb(16385)/16384)**4096
    length = G.log()
    slope = 4*(1+2*G-G*G)/(1+G*G)**2
    def excess_transform(s):
        def integrand(v, analytic):
            g = v.exp()
            return (s*v).exp()*4*(g-1)/(1+g*g)
        return acb.integral(integrand,0,length)
    for index in (1,10,100,1000):
        root = acb.zeta_zeros(index,1)[0]
        gamma = root.imag
        lower = slope*(length-(gamma*length).sin()/gamma)/gamma
        response = abs(excess_transform(root))
        assert response > lower > 0
        print('native positive window zero',index,'response',response.str(14),'lower',lower.str(14))


def axis_volume(g):
    s=(1+2*g-g*g)/(1+g*g)
    return s*(3-s*s)/2

def certify_axis_volume():
    with ctx.workprec(144):
        from flint import acb
        G=(arb(16385)/16384)**4096
        L=G.log()
        assert L < arb(1)/4 and G < arb(13)/10
        mean=acb.integral(lambda g,analytic:axis_volume(g),1,G).real/(G-1)
        A=1-mean
        B=axis_volume(G)-mean
        delta=G.sqrt()*abs(B)-abs(A)
        assert A>0 and B<0 and delta>0
        # Twice integrate in log g. |f′|≤3, f′(0)=0 and |f′′|≤18.
        tail=3*G+18*G*L
        T=int((tail/delta).ceil().unique_fmpz())+1
        slope=G*L*abs(B)+3*G*L*L/2
        def response(s):
            def derivative(t,analytic):
                z=1/t.cosh()
                v=t.tanh()
                S=z-v
                return (s*t).exp()*(-3*(1-S*S)*z*(v+z)/2)
            return (s*L).exp()*B-A-acb.integral(derivative,0,L)
        def box(a,b,c,d,depth):
            radius=(arb(b-a)**2+arb(d-c)**2).sqrt()/2
            lower=abs(response(acb((a+b)/2,(c+d)/2)))-slope*radius
            if lower>0:
                return 1,lower.lower(),depth
            if depth==24:
                raise ArithmeticError((a,b,c,d))
            if b-a>d-c:
                m=(a+b)/2
                one,two=box(a,m,c,d,depth+1),box(m,b,c,d,depth+1)
            else:
                m=(c+d)/2
                one,two=box(a,b,c,m,depth+1),box(a,b,m,d,depth+1)
            return one[0]+two[0],min(one[1],two[1]),max(one[2],two[2])
        parts=[box(.5,1.,float(a),float(min(a+2,T)),0) for a in range(12,T,2)]
        print('signed Hopf volume gap',delta.str(14),'high cutoff',T,
              'accepted boxes',sum(p[0] for p in parts),'minimum lower bound',
              min(p[1] for p in parts).str(14),'maximum depth',max(p[2] for p in parts),flush=True)
        return mean


def octant_native_three_slots(ham, word):
    def conj(q):
        return (q[0],*(-v for v in q[1:]))
    def signed_axis(q):
        r=ham(ham(q,(0,1,0,0)),conj(q))
        n=sum(a*a for a in q)
        hits=[(j,r[j]//n) for j in range(1,4) if r[j]]
        assert len(hits)==1 and abs(hits[0][1])==1 and abs(r[hits[0][0]])==n
        return hits[0]
    h=(1,1,1,1)
    left=(1,*(2*(j//2)-1 for j in word))
    right=(1,*(1-2*(j%2) for j in word))
    return [signed_axis(ham(ham(left,q),right)) for q in ((1,0,0,0),h,conj(h))]


def octant_dense_paulis(table):
    from flint import fmpz_mat
    raw=[[0]*64 for _ in range(64)]
    for key,coeff in table.items():
        if not coeff:continue
        phase=key.count(2)%4
        assert phase in (0,2)
        for col in range(64):
            row=col
            sign=1 if phase==0 else -1
            for i,k in enumerate(key):
                bit=1<<(5-i)
                if k in (1,2):row^=bit
                if k in (2,3) and (col&bit):sign=-sign
            raw[row][col]+=sign*coeff
    return fmpz_mat(raw)


def certify_two_native(ham):
    from collections import Counter
    from fractions import Fraction as F
    from itertools import product
    from flint import fmpz_mat

    paulis=[Counter(),Counter()]
    for word in product(range(4),repeat=3):
        a,b,c=octant_native_three_slots(ham,word)
        for tag,rays in enumerate(((a,b,c),(a,c,b))):
            for choice in product((0,1),repeat=6):
                key=tuple(r[0]*v for r,v in zip(rays*2,choice))
                val=1
                for r,v in zip(rays*2,choice):
                    if v:val*=r[1]
                paulis[tag][key]+=val
    f,r=map(octant_dense_paulis,paulis)
    assert f.transpose()==f and r.transpose()==r
    assert sum(int(f[i,i]) for i in range(64))==sum(int(r[i,i]) for i in range(64))==4096
    poly=(f-r).charpoly().factor()
    print('native two-triple scale 4096 difference factors',poly)
    identity=fmpz_mat([[int(i==j) for j in range(64)] for i in range(64)])
    eigen=(0,128,256,384)
    assert f*r==r*f
    def spectral(matrix,value):
        poly=identity
        denom=1
        for u in eigen:
            if u!=value:
                poly=poly*(matrix-u*identity)
                denom*=value-u
        return poly,denom
    for state in (f,r):
        polynomial=identity
        for val in eigen:
            polynomial=polynomial*(state-val*identity)
        assert polynomial==0*identity
    left=[spectral(f,v) for v in eigen]
    right=[spectral(r,v) for v in eigen]
    joint={}
    for e,(a,da) in zip(eigen,left):
        for v,(b,db) in zip(eigen,right):
            block=a*b
            tr=F(sum(int(block[k,k]) for k in range(64)),da*db)
            assert tr.denominator==1 and tr>=0
            if tr:joint[e,v]=int(tr)
    norm=sum(n*abs(x-y) for (x,y),n in joint.items())
    success=F(1,2)+F(norm,4*4096)
    conclusive=F(sum(n*(x+y) for (x,y),n in joint.items() if not x*y),2*4096)
    assert sum(joint.values())==64 and success==F(11,16) and conclusive==F(1,4)
    print('native joint multiplicities',joint)
    print('native two-triple optimized accuracy',success,'unambiguous conclusive',conclusive)
    return f,r


def tetrahedral_test():
    from collections import defaultdict
    from fractions import Fraction as F
    from itertools import product
    from math import prod

    outcomes=[a for a in product((-1,1),repeat=3) if prod(a)==-1]
    def cycle(a):return a[2],a[0],a[1]
    def law(direction):
        return [F(1+sum(b*x*x for b,x in zip(bell,direction)),4) for bell in outcomes]
    def distribution(u,reverse):
        v,w=cycle(u),cycle(cycle(u))
        if reverse:v,w=w,v
        result=defaultdict(F)
        for a,pa in zip(outcomes,law(u)):
            for b,pb in zip(outcomes,law(v)):
                for c,pc in zip(outcomes,law(w)):
                    val=sum(a[i]*(b[(i+1)%3]-c[(i+1)%3]) for i in range(3))
                    result[val]+=pa*pb*pc
        assert set(result)=={-4,0,4} and sum(result.values())==1
        return dict(sorted(result.items()))
    for a,b,c,d in ((1,0,0,1),(2,2,1,3),(6,6,7,11),(12,-5,0,13)):
        u=tuple(F(v,d) for v in (a,b,c))
        law_f,law_r=distribution(u,False),distribution(u,True)
        r=[x*x for x in u]
        J=sum((r[i]-r[(i+1)%3])**2 for i in range(3))/2
        assert J>=F(1,4*d*d)
        assert sum(k*p for k,p in law_f.items())==J
        assert all(law_r[-k]==p for k,p in law_f.items())
        print('tetrahedral Bell readout',a,b,c,d,'signed mean',J,'positive/negative',law_f[4],law_f[-4])

def certify_program_window():
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        L=G.log()
        def f(g):
            return 2*g*(g*g-1)/(1+g*g)**2
        mean=(((G*G+1)/2).log()+2/(G*G+1)-1)/(G-1)
        B=f(G)-mean
        sigma=(mean/B).log()/L
        radius=arb(1)/100
        assert sigma-radius>arb(1)/2 and sigma+radius<1
        infimum=mean*(1+2*radius*L-(radius*L).exp())
        tail=G+1+5*G*L/4
        height=1001*arb.pi()/L
        assert infimum>tail/(height-radius)
        print('program kernel column',sigma.str(16),'first certified center height',height.str(16),
              'disk radius 1/100, endpoint lower',infimum.str(11),'tail upper',(tail/(height-radius)).str(11))
        return mean


def calibrate_split_rotors():
    from fractions import Fraction as F
    left, right, both, neither = F(1,3), F(1,4), F(1,6), F(1,4)
    intercept = both + left/2
    slope = 3*both + left/2
    cycle = right + both
    g = F(5,4)
    z = 2*g/(1+g*g)
    v = (g*g-1)/(1+g*g)
    H = (z*v)**2
    assert H == F(129600,2825761)
    # Bernoulli's lower bound is exactly 5/4, with strict inequality at order 2.
    assert 1 + 4096*F(1,16384) == g
    w_reference = intercept
    w_second = intercept-slope*H
    recovered_slope = (w_reference-w_second)/H
    p_both = (recovered_slope-w_reference)/2
    p_left = 3*w_reference-recovered_slope
    assert (p_left, cycle-p_both, p_both, 1-cycle-p_left) == (left,right,both,neither)
    print('side calibration H, W(0), W(H), T(0), slope', H,w_reference,w_second,cycle,recovered_slope)
    print('worst absolute slope error per unit mean error',2/H)
    print('prime contrast ratio T/W',3*cycle/slope)

def signed_quadrature(g):
    z=2*g/(1+g*g)
    v=(g*g-1)/(1+g*g)
    return 4*z*v*(z*z-v*v)

def certify_quadrature():
    from flint import acb
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        L=G.log()
        assert L<arb(1)/4
        mean=acb.integral(lambda g,analytic:signed_quadrature(g),1,G).real/(G-1)
        end=signed_quadrature(G)-mean
        gap=mean-G*end
        assert gap>0 and end>0
        cutoff=int((4*(1+G)/gap).ceil().unique_fmpz())+1
        lip=G*L*(end+signed_quadrature(G))
        def response(s):
            def integrand(t,analytic):
                z=1/t.cosh()
                v=t.tanh()
                return (s*t).exp()*4*z*(1-8*(z*v)**2)
            return (s*L).exp()*end+mean-acb.integral(integrand,0,L)
        def cover(x1,x2,y1,y2,depth):
            x=(x1+x2)/2
            y=(y1+y2)/2
            radius=(arb(x2-x1)**2+arb(y2-y1)**2).sqrt()/2
            lo=abs(response(acb(x,y)))-lip*radius
            if lo>0:
                return 1,lo.lower(),depth
            assert depth<22,(x1,x2,y1,y2)
            if x2-x1 >= y2-y1:
                left,right=cover(x1,x,y1,y2,depth+1),cover(x,x2,y1,y2,depth+1)
            else:
                left,right=cover(x1,x2,y1,y,depth+1),cover(x1,x2,y,y2,depth+1)
            return left[0]+right[0],min(left[1],right[1]),max(left[2],right[2])
        boxes=[cover(.5,1.,float(a),float(min(a+2,cutoff)),0) for a in range(12,cutoff,2)]
        assert boxes and min(o[1] for o in boxes)>0
        print('imaginary-quadrature gap',gap.str(14),'cutoff',cutoff,'boxes',sum(o[0] for o in boxes),
              'minimum lower',min(o[1] for o in boxes).str(14),'max depth',max(o[2] for o in boxes),flush=True)
        return mean

def rational_phase(g):
    z=2*g/(1+g*g);v=(g*g-1)/(1+g*g)
    def square(pair):
        a,b=pair
        return a*a-b*b,2*a*b
    return square(square((z,v)))

def power(pair,n):
    a,b=pair
    x,y=Fraction(1),Fraction(0)
    for _ in range(n):
        x,y=a*x-b*y,b*x+a*y
    return x,y

def certify_acceptance_kernel():
    import math
    from flint import acb
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096; L=G.log()
        zg=2*G/(1+G*G);vg=(G*G-1)/(1+G*G)
        C=zg*zg-vg*vg;S=2*zg*vg
        def angle_data(z,v):
            return 1-8*(z*v)**2,4*z*v*(z*z-v*v)
        def accept(g):
            z=2*g/(1+g*g);v=(g*g-1)/(1+g*g)
            cp,sp=angle_data(z,v)
            return (1+C*cp+S*sp)/3
        mean=acb.integral(lambda g,a:accept(g),1,G).real/(G-1)
        endpoint=(1+C)/3-mean
        assert endpoint<0 and 0<L<arb(1)/4 and C>arb(4)/5
        spread=(1-C)/3
        gap=(G.sqrt()-1)*abs(endpoint)
        deriv0=4*S/3; absolute_end=deriv0*zg
        cutoff=int(((deriv0+G*absolute_end+G*(deriv0+absolute_end))/gap).ceil().unique_fmpz())+1
        lip=G*L*(abs(endpoint)+2*spread)
        # For low frequencies remove the exact zero analytically before enclosing the strip.
        degree=20
        coef=[acb.integral(lambda g,a:(accept(g)-mean)*g.log()**(j+1),1,G).real/math.factorial(j+1) for j in range(degree+1)]
        abs_w=arb(13)
        remainder=(G-1)*spread*L*(abs_w*L)**(degree+1)*(abs_w*L).exp()/math.factorial(degree+2)
        def low_bound(a,b,c,d):
            w=acb(arb((a+b)/2,(b-a)/2)-1,arb((c+d)/2,(d-c)/2))
            val=acb(coef[-1])
            for x in reversed(coef[:-1]):
                val=val*w+x
            return abs(val)-remainder
        def middle_bound(a,b,c,d):
            w=acb((a+b)/2,(c+d)/2)
            def fun(t,analytic):
                z,v=1/t.cosh(),t.tanh()
                cp,sp=angle_data(z,v)
                return (t*w).exp()*4*z*(S*cp-C*sp)/3
            value=((L*w).exp()-1)*endpoint-acb.integral(fun,0,L)
            radius=(arb(b-a)**2+arb(d-c)**2).sqrt()/2
            return abs(value)-lip*radius
        def box(a,b,c,d,depth,bound):
            lo=bound(a,b,c,d)
            if lo>0:return 1,lo.lower(),depth
            assert depth<23,(a,b,c,d)
            if b-a>d-c:
                m=(a+b)/2
                left,right=box(a,m,c,d,depth+1,bound),box(m,b,c,d,depth+1,bound)
            else:
                m=(c+d)/2
                left,right=box(a,b,c,m,depth+1,bound),box(a,b,m,d,depth+1,bound)
            return left[0]+right[0],min(left[1],right[1]),max(left[2],right[2])
        low=box(.5,1.,0.,12.,0,low_bound)
        print('low J boxes',low[0],'minimum',low[1].str(14),'depth',low[2],'Taylor remainder',remainder.str(12),flush=True)
        boxes=[box(.5,1.,float(y),float(min(y+2,cutoff)),0,middle_bound) for y in range(12,cutoff,2)]
        print('acceptance gap',gap.str(14),'high cutoff',cutoff,'middle boxes',sum(b[0] for b in boxes),
              'minimum',min(b[1] for b in boxes).str(14),'max depth',max(b[2] for b in boxes),flush=True)
        return mean

def verify_program_rates():
    from math import comb
    for m in range(1,13):
        masses=[Fraction(comb(m,j),2**m) for j in range(m+1)]
        rate=sum(min(a,b) for a,b in zip(masses,masses[1:]))
        assert rate==1-max(masses)
        if m<=4:
            print('identical programs, uniform success',m,rate)
    for depth in range(1,9):
        failed=0
        for k in range(depth):
            assert failed+2**k==1
            failed-=2**k
        assert failed==1-2**depth
    print('binary-power program all-failure exponent at depth 8',failed)

def verify_exposure():
    from fractions import Fraction as F
    nominal_clock = F(4,5)
    center_mean = (F(24,25),F(1,25))
    # This example lies in the convex hull of the centered aperture.
    balanced = [(F(1),F(0)),(F(-3,5),F(4,5)),(F(-3,5),F(-4,5))]
    bright = [(F(1),F(0)),(F(12,13),F(5,13)),(F(12,13),F(-5,13))]
    for tag,settings in [('balanced',balanced),('bright',bright)]:
        u,v=center_mean
        rates=[nominal_clock*(1+a*u+b*v)/3 for a,b in settings]
        c,s=settings[1]
        weights=(-3*c/(1-c),3/(2*(1-c)),3/(2*(1-c)))
        recovered=sum(w*f for w,f in zip(weights,rates))
        assert recovered==nominal_clock and (3*rates[0]-recovered)/recovered==u
        assert 3*(rates[1]-rates[2])/(2*s*recovered)==v
        print(tag,'sharp lapse-rate amplification',sum(map(abs,weights)),'example rates',*rates)
    one=[(F(1,2),F(4,5),0),(F(1,2),F(4,5),1)]
    two=[(F(2,5),F(1),0),(F(1,10),F(1),1),(F(1,2),F(3,5),1)]
    for law in (one,two):
        by_mark=[sum(w*a for w,a,b in law if b==tag) for tag in (0,1)]
        assert by_mark==[F(2,5),F(2,5)]
        print('coordinate/time-weighted fractions of B',sum(w*b for w,a,b in law),by_mark[1]/sum(by_mark))
def check_conditional_counts():
    from fractions import Fraction as F
    from math import factorial
    u,v = F(24,25),F(1,25)
    probs=(F(3,8)*(1+u),F(5,16)*(1-F(3,5)*u+F(4,5)*v),F(5,16)*(1-F(3,5)*u-F(4,5)*v))
    assert sum(probs)==1 and min(probs)>0
    for n in (1,4,9):
        moments=[F(0)]*6
        for a in range(n+1):
            for b in range(n-a+1):
                c=n-a-b
                prob=F(factorial(n),factorial(a)*factorial(b)*factorial(c))*probs[0]**a*probs[1]**b*probs[2]**c
                x=F(8*a,3*n)-1
                y=F(2*(b-c),n)
                for i,term in enumerate((1,x,y,x*x,y*y,x*y)):
                    moments[i]+=prob*term
        assert moments[:3]==[1,u,v]
        assert n*(moments[3]-u*u)==(1+u)*(F(5,3)-u)
        assert n*(moments[4]-v*v)==F(5,2)-F(3,2)*u-v*v
        assert n*(moments[5]-u*v)==-(1+u)*v
        print('conditional clock label moments exact',n)
def verify_path_exposure():
    from fractions import Fraction as F
    from math import comb

    for amps in (((F(4,5),F(3,5),20),),((F(1),F(0),7),(F(3,5),F(4,5),15))):
        temporal=sum(a*m for a,b,m in amps)
        transverse=sum(b*m for a,b,m in amps)
        assert (temporal,transverse)==(16,12)
        mass=sum(m for a,b,m in amps)
        assert temporal**2+transverse**2<=mass**2 and mass<=temporal+transverse/2
        print('arc exposure M,T,S',mass,temporal,transverse)
    l,h=F(3,5),F(1)
    for law in (((F(4,5),64),),((l,27),(h,35))):
        plus=sum(a*m for a,m in law);minus=sum(m/a for a,m in law)
        mass=sum(m for a,m in law)
        assert (plus,minus)==(F(256,5),80)
        assert (plus+l*h*minus)/(l+h)<=mass and mass**2<=plus*minus
        print('reciprocal exposure M,+,-',mass,plus,minus)
    for m in (0,1,4,10):
        t=1-l*l
        c=[F(comb(2*j,j),4**j) for j in range(m+2)]
        for j in range(m+1):
            assert sum(c[:j+1])==(2*j+1)*c[j] and (2*j+1)*c[j]**2<=1
        capped=sum(c[j]*t**j for j in range(m+1))
        direct=sum(l*l*t**j*sum(c[:j+1]) for j in range(m))+t**m*sum(c[:m+1])
        assert direct==capped
        d=1-l*capped
        assert l*c[m+1]*t**(m+1)<=d<=c[m+1]*t**(m+1)/l
        print('cap',m,'worst residual',str(d) if m<=4 else float(d))
def verify_purity_gates():
    from collections import Counter
    from fractions import Fraction as F
    from itertools import product


    def multiply(p, q):
        a, b, c, d = p
        w, x, y, z = q
        return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
                a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


    def conjugate(q):
        w, x, y, z = q
        return w, -x, -y, -z


    def verify():
        signs = tuple(product((-1, 1), repeat=3))
        fast = frozenset(x for x in signs if x.count(-1) == 1)
        rotors = [tuple(F(c, 2) for c in (1, *x)) for x in signs]
        real_unit = (1, 0, 0, 0)

        def image(q):
            return frozenset(multiply(multiply(q, (0, *x)), conjugate(q))[1:] for x in fast)

        def weight(x, selected):
            return F(1) if x in selected else F(3, 5)

        attempts = {x: F(1, 8) for x in signs}
        success = sum(attempts[x]*weight(x, fast)**2 for x in signs)
        probabilities = {x: attempts[x]*weight(x, fast)**2/success for x in signs}
        assert success == F(3, 5)
        assert sum(probabilities[x] for x in fast) == F(5, 8)
        assert sum(abs(probabilities[x]-attempts[x]) for x in signs)/2 == F(1, 4)
        assert sum(p*p for p in probabilities.values()) == F(19, 120)
        for eta in [F(0), F(1, 3), F(1)]:
            def purity(measure):
                diagonal = sum(p*p for p in measure.values())
                return diagonal + (1-eta)**2*(1-diagonal)
            assert purity(probabilities)-purity(attempts) == eta*(2-eta)/30

        def verify_clock_parity():
            mul, conj = multiply, conjugate
            signs = tuple(product((-1,1),repeat=3))
            def parity(x):
                return x[0]*x[1]*x[2]
            classes = {p:{x for x in signs if parity(x)==p} for p in (-1,1)}
            rotations = [tuple(F(c,2) for c in (1,*s)) for s in signs]
            for x in signs:
                images = {mul(mul(q,(0,*x)),conj(q))[1:] for q in rotations}
                assert images == classes[parity(x)]
            passed = 0
            for e,f in product(signs,repeat=2):
                raw = mul((1,*e),conj((1,*f)))
                integral = all(c%4==0 for c in raw)
                assert integral==(parity(e)==parity(f))
                passed += integral
            assert passed==32
            probs = [F(25,136)]*4+[F(9,136)]*4
            assert sum(probs)==1 and sum(probs[:4])-F(1,2)==F(4,17)
            assert sum(p*p for p in probs)==F(353,2312)
            for eta in (F(0),F(1,3),F(1)):
                diagonal=(4-3*eta)/17
                mixing=-(1-eta)/17
                assert diagonal**2+mixing**2==((4-3*eta)**2+(1-eta)**2)/289
                assert diagonal+3*eta/17==F(4,17)
            print('orbit sizes', [len(c) for c in classes.values()], 'passing pairs',passed,'fast share',sum(probs[:4]),'dephased purity',sum(p*p for p in probs))


        verify_clock_parity()

        masks = [image(q) for q in rotors]
        assert sorted(Counter(masks).values()) == [2]*4
        tally = Counter()
        for L, R in product(rotors, repeat=2):
            anchor = multiply(L, conjugate(R))
            left_mask, right_mask = image(R), image(L)
            fixed = anchor[1:] == (0, 0, 0)
            assert fixed == (L == R)
            for sign in signs:
                state = (0, *sign)
                output = multiply(multiply(L, state), conjugate(R))
                assert multiply(conjugate(anchor), output) == multiply(multiply(R, state), conjugate(R))
                assert multiply(output, conjugate(anchor)) == multiply(multiply(L, state), conjugate(L))
            tally['fixed plane'] += fixed
            tally['fixed plane and clock'] += fixed and left_mask == fast
            tally['left convention'] += left_mask == fast
            tally['right convention'] += right_mask == fast
            tally['both preserve clock'] += left_mask == right_mask == fast
            tally['same transported mask'] += left_mask == right_mask
        assert list(tally.values()) == [8, 2, 16, 16, 4, 16]
        for changed in set(masks)-{fast}:
            assert len(changed & fast) == 2
            tv = sum(abs(weight(x, changed)**2-weight(x, fast)**2) for x in signs)/(16*success)
            overlap = sum(weight(x, fast)*weight(x, changed) for x in signs)/(8*success)
            assert (tv, overlap) == (F(2, 15), F(29, 30))
        print('success', success, 'fast-group increase', F(1, 4), 'dephased purity', F(19, 120))
        for label, count in tally.items():
            print(label, count)
        print('changed masks: total variation', tv, 'pure overlap', overlap)
    verify()


def verify_two_cuts():
    from fractions import Fraction as F
    def rotate(p):
        x,y,z=p
        return x,-z,y


    def fidelity(p,q):
        return (1+sum(x*y for x,y in zip(p,q)))/2


    def verify():
        first = tuple(F(a,49) for a in (31,12,36))
        second = tuple(F(a,49) for a in (41,12,24))
        assert fidelity(first,first)==fidelity(second,second)==1
        x,y=first,second
        for times in range(1,5):
            x=rotate(x)
            y=rotate(rotate(y))
            reads = fidelity(first,x),fidelity(second,y)
            if times == 1:
                assert reads == (F(1681,2401),)*2
            if times == 2:
                assert reads == (F(961,2401),1)
            print(times, *reads)


    verify()


def verify_axis_height():
    from fractions import Fraction as F
    from math import gcd, isqrt
    def best_cuts(bounds):
        limit=max(bounds)
        candidates=[]
        for m in range(2,isqrt(limit)+1):
            for n in range(1,m):
                if (m-n)%2==0 or gcd(m,n)>1:
                    continue
                leg1,leg2=m*m-n*n,2*m*n
                q, p=leg1+leg2,abs(leg1-leg2)
                if q>limit:
                    continue
                candidates.append((F(p,q),q,m*m+n*n))
        candidates.sort()
        for bound in bounds:
            for c,q,s in candidates:
                if q>bound:
                    continue
                p=c.numerator
                assert c.denominator==q and 2*s*s==p*p+q*q
                residual=q*q-p*p
                # Order both transverse coordinates to avoid checking a pair twice.
                for y in range(isqrt(residual//2)+1):
                    z=isqrt(residual-y*y)
                    if y*y+z*z!=residual:
                        continue
                    assert (y+z)%2==0
                    first=(p,y,z)
                    second=(s,(y+z)//2,(z-y)//2)
                    assert sum(a*a for a in first)==sum(a*a for a in second)==q*q
                    yield bound,q,first,second
                    break
                else:
                    continue
                break
            else:
                yield bound,1,(1,0,0),(1,0,0)


    def verify_axes():
        for bound,q,first,second in best_cuts((48,49,128,256,512,1024,4096,16384)):
            c,d=F(first[0],q),F(second[0],q)
            assert (1+c*c)/2==d*d
            print('axis height',bound,'q',q,'first',first,'second',second,'e',float(1-c*c))


    verify_axes()


def verify_two_cycle_power():
    from flint import acb

    with ctx.workprec(192):
        edge=(arb(16385)/16384)**4096
        def H(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        reference=acb.integral(lambda g,analytic:H(g),1,edge).real/(edge-1)
        def trials(p,q):
            # Use the Hellinger deficit in noncancelling rationalized form.
            deficit=(p-q)**2/2*(1/(p.sqrt()+q.sqrt())**2
                                  +1/((1-p).sqrt()+(1-q).sqrt())**2)
            log_affinity=(-deficit).log1p()
            d=arb(1)/20
            lower=((4*d*(1-d)).log()/(2*log_affinity)).ceil().unique_fmpz()
            upper=((2*d).log()/log_affinity).ceil().unique_fmpz()
            assert lower is not None and upper is not None
            return lower,upper
        for X in (4096,65536):
            mass,weighted=arb(0),arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*edge)):
                mass+=n*w
                weighted+=n*w*H(arb(n)/X)
            target=weighted/mass
            t=(1+2*target)/4
            ts=(1+2*reference)/4
            threshold=(ts-t)/(ts+t)
            assert 0 < threshold < arb(18769)/18720-1
            print('differential relative-gain tolerance',X,threshold.str(14))
            for den,num,A,B in ((49,31,9,5),(49,31,16,0),(137,7,16,0)):
                e=1-(arb(num)/den)**2
                p=e*(B+(A-B)*t)/16
                q=e*(B+(A-B)*ts)/16
                lower,upper=trials(p,q)
                assert p<q
                print('return power',X,den,A,B,'rates',p.str(15),q.str(15),
                      'signed gap',(p-q).str(13),'necessary/sufficient at .05',lower,upper)
            for n,d,num,den in ((1440,2401,900,1861),(18720,18769,11700,11749)):
                eta=arb(n)/d
                assert (5*eta/(8-3*eta)-arb(num)/den).contains(0)
                assert eta*(1-t)/(1-eta*t)>arb(num)/den
            no_loss_lower,no_loss_upper=trials(t,ts)
            print('direct four-sign benchmark',X,no_loss_lower,no_loss_upper)


def verify_native_cycles():
    from fractions import Fraction as F
    from itertools import product
    from collections import Counter
    def mul(p, q):
        a,b,c,d=p
        w,x,y,z=q
        return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
                a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


    def conj(q):
        return (q[0],-q[1],-q[2],-q[3])


    def dot(p,q):
        return sum(a*b for a,b in zip(p,q))


    def verify_native_word():
        signs=list(product((1,-1),repeat=3))
        H=[tuple(F(x,2) for x in (1,*t)) for t in signs]
        one=(F(1),F(0),F(0),F(0))
        # Pick the first native word with left pure coordinate and right nonreal scalar-half rotor.
        for a,b in product(range(8),repeat=2):
            L=mul(H[a],H[b])
            if L[0]==0:
                break
        R=mul(H[0],H[0])
        assert abs(R[0])==F(1,2)
        def apply(q):
            return mul(mul(L,q),conj(R))
        q1=apply(one)
        q2=apply(q1)
        q4=apply(apply(q2))
        c=dot(q1,q2)
        b4=dot(q2,q4)
        assert dot(q1,q4)==0 and abs(c)==abs(b4)==F(1,2)
        # Residual of q4 after removing the components along q1 and q2.
        v=tuple(x-b4*(z-c*y)/(1-c*c) for x,y,z in zip(q4,q1,q2))
        assert dot(v,q1)==dot(v,q2)==0 and dot(v,v)==F(2,3)
        assert dot(v,q4)**2/dot(v,v)==F(2,3)
        print('native left pair indices, in + then - lexicographic order',a,b,'right',0,0)
        print('word rotors',tuple(map(str,L)),tuple(map(str,R)))
        for name,vector in [('q1',q1),('q2',q2),('q4',q4),('analyzer ray',v)]:
            print(name,' '.join(map(str,vector)))
        print('return-bit probabilities 0 0 0',F(2,3))



    def verify_orbits():
        H=[tuple(F(x,2) for x in (1,*s)) for s in product((1,-1),repeat=3)]
        one=(F(1),F(0),F(0),F(0))
        word=Counter(mul(L,R) for L,R in product(H,repeat=2))
        def strength(L,R,q):
            states=[q]
            for _ in range(4):
                states.append(mul(mul(L,states[-1]),conj(R)))
            q1,q2,q4=states[1],states[2],states[4]
            norm=dot(q,q)
            x,y,z=dot(q1,q2)/norm,dot(q2,q4)/norm,dot(q1,q4)/norm
            if abs(x)==1:
                return 1-z*z
            return 1-(z*z+y*y-2*x*y*z)/(1-x*x)
        counts=Counter()
        for L,w1 in word.items():
            for R,w2 in word.items():
                counts[strength(L,R,one)]+=w1*w2
        assert set(counts)=={0,F(2,3)} and sum(counts.values())==4096
        print('native words, unit-seed null probability',sorted(counts.items()))
        L,R=mul(H[0],H[1]),mul(H[0],H[0])
        C,A=1,0
        for _ in range(6):
            C,A=3*C+4*A,2*C+3*A
            q=tuple(map(F,(A,0,0,A+C)))
            S=dot(q,q)
            value=strength(L,R,q)
            assert F(3,4)-value==1/(16*S*S-4)
            print('native word seed',int(A),int(A+C),'squared norm',S,'positive',value)



    def verify_integral():
        H=[(1,*v) for v in product((1,-1),repeat=3)]
        def push(L,R,state):
            raw=mul(mul(L,state),conj(R))
            assert all(q%4==0 for q in raw)
            return tuple(q//4 for q in raw)
        for seed in [(1,0,1,0),(2,5,2,5),(12,29,12,29)]:
            from math import gcd
            S=dot(seed,seed)
            assert S%4==2 and gcd(*seed)==1
            for L,R in product(H,repeat=2):
                out=push(L,R,seed)
                assert dot(out,out)==S and gcd(*out)==1
            record=[seed]
            for _ in range(4):
                q=push(H[1],H[0],record[-1])
                q=push(H[0],H[0],q)
                assert dot(q,q)==S and gcd(*q)==1
                record.append(q)
            q1,q2,q4=record[1],record[2],record[4]
            if S==2:
                analyzer=(1,1,3,-1)
                assert dot(analyzer,q1)==dot(analyzer,q2)==0
                value=F(dot(analyzer,q4)**2,S*dot(analyzer,analyzer))
                assert value==F(2,3)
            else:
                c=F(dot(q1,q2),S)
                assert abs(c)==F(1,S) and dot(q1,q4)==0
                value=1-F(dot(q2,q4)**2,S**2)/(1-c*c)
                assert F(3,4)-value==F(1,4*(S*S-1))
            print('integrally admitted seed',seed,'S',S,'two-cycle positive',value)



    def verify_anonymous_paths():
        H=[tuple(F(x,2) for x in (1,*s)) for s in product((1,-1),repeat=3)]
        law=Counter(mul(a,b) for a,b in product(H,repeat=2))
        q=tuple(map(F,(1,0,1,0)))
        v=(1,1,3,-1)
        def orbit(L,R):
            states=[q]
            for _ in range(4):
                states.append(mul(mul(L,states[-1]),conj(R)))
            return states
        def ray(p):
            first=next(x for x in p if x)
            return p if first>0 else tuple(-x for x in p)
        second,fourth=Counter(),Counter()
        distribution=Counter()
        accepted=0
        positive=0
        for L,wL in law.items():
            for R,wR in law.items():
                multiplicity=wL*wR
                s=orbit(L,R)
                def response(k):
                    return dot(v,s[k])**2/(dot(v,v)*dot(q,q))
                triple=tuple(s[k][0]**2/dot(q,q) for k in (1,2,4))
                distribution[triple]+=multiplicity
                unit_flag=(mul(L,conj(R))[0] in (-1,0,1))
                second[unit_flag,ray(s[2])]+=multiplicity
                fourth[unit_flag,ray(s[4])]+=multiplicity
                if response(1)==response(2)==0 and response(4)>0:
                    accepted+=multiplicity
                    positive+=multiplicity*response(4)
        assert second==fourth and sum(second.values())==4096
        half=F(1,2)
        assert (accepted,positive/4096)==(128,F(1,48))
        assert distribution[(0,0,half)]==distribution[(0,half,half)]==512
        assert distribution[(half,0,half)]==768
        assert F(distribution[(0,0,half)],4096)*half==F(1,16)
        assert sum(n*max(0,c-a) for (a,bb,c),n in distribution.items())/4096==F(1,8)
        print('uniform native words',4096,'flagged',accepted,'all-trial second-cycle success',positive/4096)
        print('conditional positive given flag',positive/accepted)



    def verify_coherent_phase():
        H=[tuple(F(i,2) for i in (1,*s)) for s in product((1,-1),repeat=3)]
        products=Counter(mul(a,b) for a,b in product(H,repeat=2))
        scalar=Counter()
        for q,w in products.items():
            scalar[q[0]]+=w
        assert scalar=={1:8,0:24,F(1,2):24,F(-1,2):8}
        for t,expected in ((1,0),(2,0),(4,F(9,16))):
            powers={}
            for q in products:
                p=(F(1),0,0,0)
                for _ in range(t):
                    p=mul(q,p)
                powers[q]=p
            def phase(u):
                return -1 if u[0] in (0,1,-1) else 1
            for axis in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]:
                output=[F(0) for _ in range(4)]
                for l,wl in products.items():
                    for r,wr in products.items():
                        moved=mul(mul(powers[l],axis),conj(powers[r]))
                        factor=F(wl*wr*phase(l)*phase(r),4096)
                        for i in range(4):
                            output[i]+=factor*moved[i]
                assert tuple(output)==tuple(expected*x for x in axis)
            print('coherent class-phase power',t,'amplitude',expected,'probability',expected**2)



    def verify_path_dephasing():
        H=[tuple(F(i,2) for i in (1,*s)) for s in product((1,-1),repeat=3)]
        for t in (1,2,4):
            def signed(left,right):
                q=mul(left,right)
                sign=-1 if q[0].denominator==1 else 1
                p=(1,0,0,0)
                for _ in range(t):
                    p=mul(q,p)
                return [sign*x for x in p]
            conditional=[]
            for fixed in H:
                rows=[signed(fixed,q) for q in H]
                conditional.append(tuple(sum(row[i] for row in rows)/8 for i in range(4)))
            mean=tuple(sum(row[i] for row in conditional)/8 for i in range(4))
            def norm(q):
                return sum(x*x for x in q)
            right=norm(mean)
            pure=right**2
            tags=[norm(q) for q in conditional]
            assert len(set(tags))==1
            one_split=right*sum(tags)/64
            left_full=right/64
            mixed2=(sum(tags)/64)**2
            if t in (1,2):
                assert pure==one_split==left_full==0
            else:
                assert pure==F(81,256)
            print('native phase decoherence',t,'pure',pure,'dephase left tag',one_split,
                  'dephase left composite address',left_full,'one tag per side',mixed2,'all tags',F(1,4096),
                  'single tag norm',tags[0])



    def verify_address_effect():
        H=[tuple(F(x,2) for x in (1,*sg)) for sg in product((1,-1),repeat=3)]
        vectors={t:[[] for _ in range(4)] for t in (1,2,4)}
        for a,b in product(H,repeat=2):
            word=mul(a,b)
            value=(1,0,0,0)
            for t in range(1,5):
                value=mul(word,value)
                if t in vectors:
                    for i in range(4):
                        vectors[t][i].append(value[i])
        def gram(t,u,i,j):
            return sum(a*b for a,b in zip(vectors[t][i],vectors[u][j]))/64
        for t,u in product(vectors,repeat=2):
            for i,j in product(range(4),repeat=2):
                if i!=j:
                    assert gram(t,u,i,j)==0
        classes=[]
        total=F(0)
        for i,j,repeats in ((0,0,1),(0,1,6),(1,1,9)):
            def entry(t,u):
                return gram(t,u,i,i)*gram(t,u,j,j)
            a,b,c=entry(1,1),entry(1,2),entry(2,2)
            y,z=entry(1,4),entry(2,4)
            d=a*c-b*b
            assert d>0
            residual=entry(4,4)-(c*y*y-2*b*y*z+a*z*z)/d
            total+=repeats*residual
            classes.append(residual)
        assert total==F(1139397,1360216) and F(207,256)<total<F(15,16)
        print('address-only residual classes',*classes,'total',total,float(total))



    def verify_curve():
        for eta in [F(0),F(1,8),F(1,2),F(1)]:
            R=1-F(7,8)*eta
            purity=F(1,8)+F(7,8)*(1-eta)**2
            assert purity==F(1,8)+(8*R-1)**2/56
            print('one-tag purity/relative contrast',eta,purity,R)



    def hadamard(values):
        out=list(values)
        step=1
        while step<len(out):
            for block in range(0,len(out),2*step):
                for i in range(block,block+step):
                    a,b=out[i],out[i+step]
                    out[i],out[i+step]=a+b,a-b
            step*=2
        return out


    def side_spectrum(mul):
        H=[tuple(F(x,2) for x in (1,*signs)) for signs in product((1,-1),repeat=3)]
        words=[mul(a,b) for a,b in product(H,repeat=2)]
        output={}
        for power in (1,2,4):
            values=[]
            for word in words:
                q=(1,0,0,0)
                for _ in range(power):
                    q=mul(q,word)
                values.append(q)
            transformed=list(map(hadamard,zip(*values)))
            masses=[sum(c*c for c in coeffs)/4096 for coeffs in zip(*transformed)]
            assert sum(masses)==1
            output[power]=masses
        return output


    def verify_path_walsh():
        spectrum=side_spectrum(mul)
        for power,vals in spectrum.items():
            print('side spectrum',power,sorted(Counter(vals).items()))
        laws={t:[a*b for a,b in product(vals,repeat=2)] for t,vals in spectrum.items()}
        mask=[i for i in range(4096) if laws[1][i]==laws[2][i]==0 and laws[4][i]>0]
        assert laws[4][4095]==F(81,256) and 4095 in mask
        assert len(mask)==51 and all(i//64==63 or i%64==63 for i in mask)
        assert all(spectrum[4][i]<=spectrum[2][i] for i in range(63))
        assert sum(laws[4][i] for i in mask)==F(207,256)
        maximum=max(laws[4][i] for i in mask)
        total=sum(laws[4][i] for i in mask)
        print('Walsh dark outcomes',len(mask),'largest peak',maximum,'total click',total)
        print('unrestricted two-cycle TV',sum(abs(x-y) for x,y in zip(laws[2],laws[4]))/2)
        print('first-cycle TV',sum(abs(x-y) for x,y in zip(laws[1],laws[2]))/2)
        print('side masses jointly',sorted(Counter(zip(*spectrum.values())).items()))



    def verify_reflection_orbits():
        from collections import defaultdict
        def project(q):
            return q if next(x for x in q if x)>0 else tuple(-x for x in q)
        trigrams=[tuple(F(j,2) for j in (1,*s)) for s in product((1,-1),repeat=3)]
        group=sorted({project(mul(L,R)) for L,R in product(trigrams,repeat=2)})
        assert len(group)==12
        one=(1,0,0,0)
        def cls(x):
            return x[0] in (0,1)
        for seed in [(1,0,0,0),(1,0,1,0),(2,5,2,5),(1,2,3,4)]:
            q=tuple(map(F,seed))
            def action(x,L,R):
                return project(mul(mul(L,x),conj(R)))
            orbit=defaultdict(list)
            for L,R in product(group,repeat=2):
                orbit[action(q,L,R)].append((L,R))
            stabilizer=orbit[project(q)]
            has_order3=any(not cls(L) for L,R in stabilizer)
            print('reflection orbit',seed,'size',len(orbit),'stabilizer',len(stabilizer),
                  'contains three-cycle',has_order3)
            matrix={x:Counter(action(x,L,R) for L,R in product(trigrams,repeat=2)) for x in orbit}
            assert all(sum(row.values())==64 for row in matrix.values())
            assert all(matrix[x][y]==matrix[y][x] for x in orbit for y in orbit)
            if not has_order3:
                sign={}
                for x,reps in orbit.items():
                    values={2 if cls(L) else -1 for L,R in reps}
                    assert len(values)==1
                    sign[x]=values.pop()
                assert sum(sign.values())==0
                assert all(sum(count*sign[y] for y,count in row.items())==-32*sign[x] for x,row in matrix.items())
                print('negative reflection form normalized',F(-sum(t*t for t in sign.values()),2*len(orbit)))
            if len(orbit)==12:
                def same(x,y):
                    L,R=orbit[x][0]
                    L2,R2=orbit[y][0]
                    # Compare relative cosets via the actual transition mass below.
                    return matrix[x][y]==8
                for x,row in matrix.items():
                    assert Counter(row.values())=={8:4,4:8}
                    high={y for y in orbit if same(x,y)}
                    assert len(high)==4
                    assert all({w for w in orbit if same(y,w)}==high for y in high)
                print('positive transfer spectra',(1,1),(F(1,4),2),(0,9))

    def verify_holding():
        eigen=[F(1),F(1,4),F(0),F(-1,2)]
        for alpha in (F(0),F(1,4),F(1,3),F(1,2),F(1)):
            smallest=min(alpha+(1-alpha)*x for x in eigen)
            assert smallest==(3*alpha-1)/2 and (smallest>=0)==(alpha>=F(1,3))
        print('minimum holding fraction',F(1,3),'negative eigenvalue after two steps',F(1,4))

    def verify_positive_pell():
        from math import gcd
        H=[tuple(F(x,2) for x in (1,*s)) for s in product((1,-1),repeat=3)]
        def ray(q):
            return q if next(x for x in q if x)>0 else tuple(-x for x in q)
        group={ray(mul(u,v)) for u,v in product(H,repeat=2)}
        def action(l,r,q):
            return mul(mul(l,q),conj(r))
        R=mul(H[0],H[0])
        L=mul(H[0],H[1])
        a,b=2,1
        for i in range(4):
            q=tuple(map(F,(a+b,2*b,a-b,0)))
            assert abs(a*a-5*b*b)==1 and gcd(*(int(x) for x in q))==1
            S=dot(q,q)
            assert S%4==2
            stabilizer=[(l,r) for l,r in product(group,repeat=2) if ray(action(l,r,q))==ray(q)]
            assert any(l[0]==F(1,2) for l,r in stabilizer)
            q1=action(L,R,q);q2=action(L,R,q1);q4=action(L,R,action(L,R,q2))
            c=dot(q1,q2)/S
            assert abs(c)==1/S and dot(q1,q4)==0 and abs(dot(q2,q4))==S/2
            s=1-F(1,4)/(1-c*c)
            assert F(3,4)-s==F(1,4)/(S*S-1)
            if i==0:
                assert s==F(146,195) and len(stabilizer)==3
            print('link-positive Pell seed',a,b,'S',S,'orbit',144//len(stabilizer),'positive-event',s)
            a,b=9*a+20*b,4*a+9*b

    def verify_transfer_traces():
        def ray(q):
            return q if next(v for v in q if v)>0 else tuple(-v for v in q)
        trigrams=[tuple(F(v,2) for v in (1,*s)) for s in product((1,-1),repeat=3)]
        group={ray(mul(a,b)) for a,b in product(trigrams,repeat=2)}
        def images(q,letters):
            return Counter(ray(mul(mul(a,q),conj(b))) for a,b in product(letters,repeat=2))
        for seed,expected in (((3,2,1,0),(48,0,2)),((2,5,2,5),(72,4,4))):
            orbit=images(seed,group)
            rows={q:images(q,trigrams) for q in orbit}
            count=len(rows)
            assert all(row[r]==rows[r][q] for q,row in rows.items() for r in rows)
            tr1=sum(F(row[q],64) for q,row in rows.items())
            tr2=sum(F(v*v,64**2) for row in rows.values() for v in row.values())
            # The one-dimensional stationary space and the allowed eigenvalues are proved via the two subgroup averages.
            minus=(16*tr2-4*tr1-12)/6
            plus=4*(tr1-1)+2*minus
            assert (count,minus,plus)==expected
            print('orbit and multiplicities of 1, -1/2, 1/4, 0',count,1,minus,plus,count-1-minus-plus)
            for x in (F(0),F(207,10000),F(1,4)):
                a=F(207,10000)
                if count==48:
                    t=F(1,4)+x/2
                    assert ((1-t)*tr1+t*tr2)/count==F(15,512)-x/256
                else:
                    p=F(2,3)+(x-a)/6
                    spectrum=(F(1),F(-1,2),F(1,4),F(0))
                    def timed(lam,depth):
                        return (1-depth)*lam+depth*lam**2
                    repaired=max(p,F(2,3))
                    distance=max(abs(timed(lam,p)-timed(lam,repaired)) for lam in spectrum)
                    assert min(timed(lam,repaired) for lam in spectrum)>=0
                    assert distance==max(F(0),a-x)/8
                    assert timed(F(1,4),p)==F(1,8)-(x-a)/32

    def verify_octants():
        def ray(q):
            return q if next(x for x in q if x)>0 else tuple(-x for x in q)
        seed=(1,2,4,9)
        H=[tuple(F(x,2) for x in (1,*s)) for s in product((1,-1),repeat=3)]
        G={ray(mul(a,b)) for a,b in product(H,repeat=2)}
        def act(q,a,b):
            return ray(mul(mul(a,q),conj(b)))
        flag={act(seed,a,b):int(a[0] in (0,1)) for a,b in product(G,repeat=2)}
        assert len(flag)==144 and sum(flag.values())==48
        def slot(q):
            assert 0 not in q and q[0]>0
            return sum((v>0)*2**i for i,v in enumerate(q[1:]))
        def high(slot_id):
            return bin(slot_id).count('1')%2
        kernel={}
        for q in flag:
            s=slot(q)
            row=Counter()
            negative=0
            for a,b in product(H,repeat=2):
                y=act(q,a,b)
                row[slot(y)]+=1
                negative+=3*flag[y]-1
            assert negative==-32*(3*flag[q]-1)
            assert sum(row.values())==64
            if s in kernel: assert kernel[s]==row
            kernel[s]=row
            for j in range(8):
                want=8 if not high(s) else (12 if high(j) else 4)
                assert row[j]==want
        pi=Counter(slot(q) for q in flag)
        assert all(pi[j]==12+12*high(j) for j in range(8))
        for i,j in product(range(8),repeat=2):
            assert pi[i]*kernel[i][j]==pi[j]*kernel[j][i]
        def ret(steps):
            ans=F(0)
            for i in range(8):
                if steps==1:
                    val=F(kernel[i][i],64)
                else:
                    val=sum(F(kernel[i][j]*kernel[j][i],4096) for j in range(8))
                ans+=F(pi[i],144)*val
            return ans
        assert (ret(1),ret(2))==(F(1,6),F(7,48))
        a=F(207,10000)
        for x in (F(0),a,F(1,4)):
            p=F(2,3)+(x-a)/6
            assert (1-p)*ret(1)+p*ret(2)==F(11,72)-(x-a)/288
            assert (1-p)*F(-1,2)+p*F(1,4)==(x-a)/8
        print('144 full states, sign-slot class counts and row weights',
              [(i,pi[i],tuple(kernel[i][j] for j in range(8))) for i in (0,1)])
        print('one-step and two-step slot returns',ret(1),ret(2),'calibrated slope',F(-1,288))
        print('refined normalized one-step mode',F(-1,2),'extra-bit frequency',F(sum(flag.values()),144))

    def verify_slot_purity():
        def high(i):
            return bin(i).count('1')%2
        pi=[F(1+high(i),12) for i in range(8)]
        base=[[F(8 if not high(i) else (12 if high(j) else 4),64) for j in range(8)] for i in range(8)]
        def mul(A,B):
            return [[sum(u*v for u,v in zip(row,col)) for col in zip(*B)] for row in A]
        sq=mul(base,base)
        floor=sum(u*u for u in pi)
        assert floor==F(5,36) and floor-F(1,8)==sum((u-F(1,8))**2 for u in pi)==F(1,72)
        for eta in (F(0),F(1,3),F(1)):
            val=sum(pi[i]*pi[j]*(1 if i==j else (1-eta)**2) for i in range(8) for j in range(8))
            assert val==floor+(1-floor)*(1-eta)**2
        a=F(207,10000)
        for x in (F(0),a,F(1,4)):
            p=F(2,3)+(x-a)/6
            K=[[(1-p)*u+p*v for u,v in zip(r,s)] for r,s in zip(base,sq)]
            step=K
            l=F(1,8)-(x-a)/32
            ret=[]
            for k in range(1,6):
                ret.append(sum(pi[i]*step[i][i] for i in range(8)))
                assert ret[-1]==floor+l**k/9
                step=mul(step,K)
            assert a+4-32*(ret[2]-ret[1])/(ret[1]-ret[0])==x
        print('joint purity floor, maximal loss for this preparation, gap to equiprobable loss:',floor,1-floor,floor-F(1,8))
        print('one- to five-lag stationary returns and three-lag inversion verified')

    def verify_quartic():
        from math import prod
        one=(1,0,0,0)
        z=(F(1,2),)*4
        powers=[one,z,mul(z,z)]
        axes=[tuple(int(i==j) for i in range(4)) for j in range(4)]
        polynomials=[]
        for power in powers:
            matrix=list(zip(*(mul(power,e) for e in axes)))
            coeff=Counter()
            for choices in product(range(4),repeat=4):
                val=prod(matrix[i][j] for i,j in enumerate(choices))
                coeff[tuple(sorted(choices))]+=val
            polynomials.append(coeff)
        monomials=set.union(*(set(p) for p in polynomials))
        assert len(monomials)==35
        assert all(sum(p[m] for p in polynomials)==0 for m in monomials)
        print('quartic P(q)+P(zq)+P(z²q) coefficients checked',len(monomials))
        trigrams=[(F(1,2),*(F(i,2) for i in v)) for v in product((1,-1),repeat=3)]
        def canon(q):
            return q if next(x for x in q if x)>0 else tuple(-u for u in q)
        group={canon(mul(l,r)) for l,r in product(trigrams,repeat=2)}
        V=[u for u in group if u[0] in (0,1)]
        for v,e in product(V,axes):
            assert sum(abs(x) for x in mul(v,e))==1
        for seed in ((1,2,4,9),(1,2,3,5),(1,0,1,0)):
            q=tuple(map(F,seed))
            for v in V:
                assert prod(mul(v,q))==prod(mul(q,v))==prod(q)
            assert prod(mul(mul(z,q),conj(z)))==prod(q)
            ps=[prod(mul(v,q)) for v in powers]
            assert sum(ps)==0
            print('three signed products',seed,ps)

    def verify_rotated_cut():
        def ray(q):
            return q if next(x for x in q if x)>0 else tuple(-x for x in q)
        H=[tuple(F(v,2) for v in (1,*s)) for s in product((1,-1),repeat=3)]
        G={ray(mul(a,b)) for a,b in product(H,repeat=2)}
        seed=(1,2,4,9)
        def act(x,a,b):
            return ray(mul(mul(a,x),conj(b)))
        orbit={act(seed,a,b) for a,b in product(G,repeat=2)}
        def event(x):
            u=act(x,(1,0,0,2),(1,0,0,1))
            assert 0 not in u and sum(j*j for j in u)==10*sum(j*j for j in x)
            return all(j<0 for j in u[1:])
        I={x:int(event(x)) for x in orbit}
        count={x:sum(I[act(x,a,b)] for a,b in product(H,repeat=2)) for x in orbit}
        mu=F(sum(I.values()),len(orbit))
        joint=sum(I[q]*count[q] for q in orbit)
        c1=F(joint,144*64)-mu**2
        c2=sum((F(n,64)-mu)**2 for n in count.values())/144
        assert len(orbit)==144 and sum(I.values())==14 and joint==80
        assert c1==F(-1,1296) and c2>0
        assert c2==F(5,5184) and -c1/(c2-c1)==F(4,9)
        a=F(207,10000)
        ta=F(1,4)+a/2
        for x in (F(0),a,F(1,4)):
            t=F(1,4)+x/2
            p=(1-t)*(F(4,9)-ta/3)+t*(F(7,9)-ta/3)
            assert (1-p)*c1+p*c2==(x-a)/3456
        print('rotated sign-slot mass, joint event pairs, link forms at lags 1 and 2',mu,joint,c1,c2)
        print('minimal two-step fraction for this single witness',-c1/(c2-c1))

    def verify_matched():
        H=[tuple(F(v,2) for v in (1,*s)) for s in product((1,-1),repeat=3)]
        axes=[tuple(F(a==j+1) for a in range(4)) for j in range(3)]
        def push(h,u):
            return mul(mul(h,u),conj(h))
        def determinant(a,b,c):
            return dot(mul(a,b),c)
        for g in H:
            splits=[]
            for h,k in product(H,repeat=2):
                p=mul(k,h)
                sign=2*int(p==g)-1
                if p==tuple(sign*a for a in g):
                    splits.append((h,k,sign))
            assert len(splits)==4 and sorted(s for _,_,s in splits)==[-1,1,1,1]
            for u in axes:
                v=push(g,u)
                entries=Counter()
                for h,k,s in splits:
                    z=push(h,u)
                    assert push(k,z)==v
                    assert dot(u,v)==dot(v,z)==dot(z,u)==0
                    orientation=determinant(u,z,v)
                    assert abs(orientation)==1
                    entries[orientation,s]+=1
                if g==H[0]:
                    print('direct',g,'initial axis',u[1:],'detour orientation and lift sign',
                          sorted(entries.items()))
                unique=next((h,k) for h,k,s in splits if s==-1)
                assert unique==(conj(g),conj(g))
                distinguished=determinant(u,push(conj(g),u),v)
                assert entries=={(distinguished,-1):1,(distinguished,1):1,(-distinguished,1):2}
        basis=[(1,0,0,0)]+axes
        seed=(1,2,4,9)
        sides=[(h,k,1 if mul(k,h)==H[0] else -1) for h,k in product(H,repeat=2) if mul(k,h) in (H[0],tuple(-x for x in H[0]))]
        pairs=Counter()
        for (h,k,sl),(a,b,sr) in product(sides,repeat=2):
            first=mul(mul(h,seed),conj(a))
            target=mul(mul(H[0],seed),conj(H[0]))
            last=mul(mul(k,first),conj(b))
            assert last==tuple(sl*sr*t for t in target)
            assert all(z.denominator==1 for z in first+last)
            pairs[sl*sr]+=1
        assert pairs=={1:10,-1:6}
        print('bilateral exact central signs per fixed target',pairs,'dark event',F(pairs[-1],16))

    def verify_axis_twists():
        trigrams=[tuple(F(v,2) for v in (1,*s)) for s in product((1,-1),repeat=3)]
        axes=[tuple(s*int(j==i+1) for j in range(4)) for i,s in product(range(3),(1,-1))]
        def push(h,x):
            return mul(mul(h,x),conj(h))
        def turn(t,sgn=1):
            return (1,*(sgn*c for c in t[1:]))
        def cross(u,v):
            vec=mul(u,v)
            assert vec[0]==0
            return vec
        def scaled(q,s):
            return tuple(s*x for x in q)
        def decompose(h,u):
            v=push(h,u)
            assert dot(u,v)==0
            s=2*dot(h,u)
            Fnum=turn(cross(u,v))
            assert s in (-1,1) and mul(Fnum,turn(u,s))==scaled(h,2)
            return v,s,Fnum
        hist=Counter()
        for g,u in product(trigrams,axes):
            v,sg,Fdirect=decompose(g,u)
            for h,k in product(trigrams,repeat=2):
                kh=mul(k,h)
                if kh not in (g,scaled(g,-1)):continue
                z,s1,F1=decompose(h,u)
                final,s2,F2=decompose(k,z)
                assert final==v
                sig=dot(cross(u,z),v)
                assert sig in (-1,1)
                assert mul(conj(Fdirect),mul(F2,F1))==scaled(turn(u,sig),2)
                winding=sig+s1+s2-sg
                sign=1 if kh==g else -1
                assert winding in (-4,0,4) and sign==(1 if winding==0 else -1)
                hist[int(winding),sign]+=1
        assert sum(hist.values())==8*6*4
        print('four quarter-spinor angles, exponent and sign over all targets and initial directions',sorted(hist.items()))

    def verify_gate_gauge():
        H=[tuple(F(v,2) for v in (1,*s)) for s in product((1,-1),repeat=3)]
        signwords=[]
        for i,h in enumerate(H):
            for j,k in enumerate(H):
                val=mul(k,h)
                for s in (1,-1):
                    g=tuple(s*x for x in val)
                    if g in H:signwords.append((i,j,H.index(g),s))
        assert len(signwords)==32
        weights=Counter()
        strat=Counter()
        for eps in product((1,-1),repeat=8):
            neg=sum(s*eps[i]*eps[j]*eps[k]<0 for i,j,k,s in signwords)
            weights[neg]+=1
            by=[sum(s*eps[i]*eps[j]*eps[k]<0 for i,j,k,s in signwords if k==dest) for dest in range(8)]
            strat[tuple(sorted(by))]+=1
        print('negative signs among 32 matched factorizations, global lift counts',sorted(weights.items()))
        print('target histograms',sorted(strat.items()))

    def verify_matched_visibility():
        H=[tuple(F(v,2) for v in (1,*s)) for s in product((1,-1),repeat=3)]
        blocks=[[h for h in H if (h[1]*h[2]*h[3]>0)==p] for p in (False,True)]
        def inner(a,b):
            return sum(x*y for x,y in zip(a,b))
        basis=[tuple(int(j==k) for j in range(4)) for k in range(4)]
        def operator(l,r):
            return [mul(mul(l,q),conj(r)) for q in basis]
        def flat(M):
            return [v for col in M for v in col]
        for left,right in product(range(2),repeat=2):
            letters=list(product(blocks[left],blocks[right]))
            targets=list(product(blocks[1-left],blocks[1-right]))
            operators=[flat(operator(l,r)) for l,r in letters]
            assert all(inner(a,b)==4*int(i==j) for i,a in enumerate(operators) for j,b in enumerate(operators))
            for case,phases in enumerate((
                    [1]*16,
                    [(1 if j//4<2 else 1j)*(1 if j%4<2 else 1j) for j in range(16)],
                    [(1,-1,1j,-1j)[j//4] for j in range(16)])):
                # Use integer-valued Gaussian numerators. Only small dyadic intermediates occur.
                totals=[0j]*16
                lifts=[[] for _ in range(16)]
                for i,(l,r) in enumerate(letters):
                    for j,(a,b) in enumerate(letters):
                        u,v=mul(a,l),mul(b,r)
                        eps=(1 if u[0]>0 else -1)*(1 if v[0]>0 else -1)
                        dest=(tuple(x if u[0]>0 else -x for x in u),tuple(x if v[0]>0 else -x for x in v))
                        k=targets.index(dest)
                        phase=eps*phases[i]*phases[j]
                        lifts[k].append(phase)
                        totals[k]+=phase
                squares=[F(int(z.real)**2+int(z.imag)**2,16**2) for z in totals]
                assert sum(squares)<=4
                assert all(len(group)==16 for group in lifts)
                dark=sum(F(1-int((u*v.conjugate()).real),2)
                         for group in lifts for u in group for v in group)/(16**3)
                assert dark==(1-sum(squares)/16)/2 and dark==(F(15,32),F(3,8),F(1,2))[case]
                if case==1:
                    assert set(squares)=={F(1,4)}
                else:
                    assert set(totals)==({4+0j} if case==0 else {0j})
        print('four target blocks, each 16 orthogonal gates; canonical mean sign 1/4')
        print('arbitrary stable per-gate U(1) phases: average visibility at most 1/2; attained for all targets with a factorized phase table')

    def verify_matched_commutator():
        H=[tuple(F(c,2) for c in (1,*s)) for s in product((1,-1),repeat=3)]
        I=(1,0,0,0)
        left=[]
        for target in [(0,1,0,0),(0,0,1,0)]:
            pair=next((h,k) for h,k in product(H,repeat=2) if mul(k,h)==target)
            left.append(pair)
        def word(pair):
            return ((pair[0],H[0]),(pair[1],conj(H[0])))
        A,B=map(word,left)
        def sides(path):
            l=r=I
            for k,h in path:
                l,r=mul(k,l),mul(h,r)
            return l,r
        r1,r2=sides(A+B),sides(B+A)
        assert r1[1]==r2[1]==I and r1[0]==tuple(-v for v in r2[0])
        assert sorted(A+B)==sorted(B+A)
        print('two native two-letter blocks as left/right trigram indices',
              [[(H.index(l),H.index(r)) for l,r in path] for path in (A,B)])
        print('four-step words give relative sign -1 independent of per-letter scalar phases')
        for U,V in product(left,repeat=2):
            paths=word(U)+word(V),word(V)+word(U)
            s,t=map(sides,paths)
            assert s[0]==tuple((1 if U==V else -1)*c for c in t[0])

    verify_native_word()
    verify_matched()
    verify_axis_twists()
    verify_gate_gauge()
    verify_matched_visibility()
    verify_matched_commutator()
    verify_reflection_orbits()
    verify_holding()
    verify_positive_pell()
    verify_transfer_traces()
    verify_octants()
    verify_slot_purity()
    verify_quartic()
    verify_rotated_cut()
    verify_anonymous_paths()
    verify_coherent_phase()
    verify_path_dephasing()
    verify_curve()
    verify_path_walsh()
    verify_address_effect()
    verify_orbits()
    verify_integral()


def verify_hidden_prime():
    from flint import acb

    with ctx.workprec(144):
        edge=(arb(16385)/16384)**4096
        def score(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        smooth=acb.integral(lambda g,analytic:score(g),1,edge).real/(edge-1)
        for X in (4096,65536):
            mass,weighted=arb(0),arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*edge)):
                mass+=n*w
                weighted+=n*w*score(arb(n)/X)
            mean=weighted/mass
            for label,num,den in [('phase',81,256),('one-tag loss',81,2048),('Walsh OR',207,256),
                                  ('all address effects',1139397,1360216),('joint',15,16)]:
                strength=arb(num)/den
                p=strength*(1+2*mean)/4
                r=strength*(1+2*smooth)/4
                assert p<r and (p-r-strength*(mean-smooth)/2).contains(0)
                print('native path sum',X,label,p.str(15),r.str(15),'gap',(p-r).str(13))


def verify_reflection_prime():
    from flint import acb
    with ctx.workprec(144):
        edge=(arb(16385)/16384)**4096
        def mark(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        flat=acb.integral(lambda g,analytic:mark(g),1,edge).real/(edge-1)
        separator=arb(207)/10000
        for X in (4096,65536):
            mass,weighted=arb(0),arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*edge)):
                mass+=n*w
                weighted+=n*w*mark(arb(n)/X)
            x=weighted/mass
            t=(1+2*x)/4
            ret=(1+2*((1-t)/4+t/16))/48
            assert (ret-(arb(15)/512-x/256)).contains(0)
            def calibrated(y):
                td=(1+2*separator)/4
                ty=(1+2*y)/4
                p=(1-ty)*(2-td)/3+ty*(3-td)/3
                eigen=-(1-p)/2+p/4
                assert (eigen-(y-separator)/8).contains(0)
                return eigen
            ep,ef=calibrated(x),calibrated(flat)
            if X==4096:
                assert ep<0<ef
            print('prime link',X,'48-state return',ret.str(15),'gap',((flat-x)/256).str(13),
                  '72-state eigen',ep.str(15),'reference',ef.str(15))

def verify_octant_source():
    from flint import acb
    with ctx.workprec(144):
        edge=(arb(16385)/16384)**4096
        def mark(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        flat=acb.integral(lambda g,analytic:mark(g),1,edge).real/(edge-1)
        a=arb(207)/10000
        for X in (4096,65536):
            atoms=prime_power_atoms(X,floor_certified(X*edge))
            mass,value=arb(0),arb(0)
            for n,w in atoms:
                mass+=n*w
                value+=n*w*mark(arb(n)/X)
            x=value/mass
            def returns(z):
                lam=arb(1)/8-(z-a)/32
                c=[arb(5)/36+lam**k/9 for k in (1,2,3)]
                zhat=a+4-32*(c[2]-c[1])/(c[1]-c[0])
                assert (zhat-z).contains(0) and (zhat-z).abs_upper()<arb('1e-30')
                return c
            cp,cf=returns(x),returns(flat)
            assert ((cp[0]-cf[0])-(flat-x)/288).contains(0)
            assert cp[0]>cf[0]
            if X==4096:
                assert (x-a)/8<0<(flat-a)/8
            print('eight-slot prime',X,'lag one',cp[0].str(16),'reference',cf[0].str(16),
                  'gap',(cp[0]-cf[0]).str(12),'lag two gap',(cp[1]-cf[1]).str(12))

def verify_stationary_clock():
    from fractions import Fraction as F
    states=list(product(range(3),repeat=2))
    def tr(f):
        return {a:sum(f[b] for b in states if b[0]!=a[0] and b[1]!=a[1])/4 for a in states}
    u={a:F(3*(a[0]==0)-1) for a in states}
    v={a:F(3*(a[0]==a[1])-1) for a in states}
    f={a:(u[a]+2*v[a])/6 for a in states}
    def inner(f,h):
        return sum(f[a]*h[a] for a in states)/9
    assert inner(u,v)==0 and inner(u,u)==inner(v,v)==2
    assert all(tr(u)[a]==-u[a]/2 and tr(v)[a]==v[a]/4 for a in states)
    assert set(f.values())=={F(-1,2),F(0),F(1,2),F(1)}
    assert sum(f.values())==0
    h=f.copy();cs=[]
    for depth in range(1,5):
        h=tr(h);cs.append(inner(f,h))
    assert cs[0]==cs[1]==F(1,36) and cs[3]==F(5,1152)
    assert cs[1]-cs[3]==F(3,128)
    for power in (1,2,4):
        h=f.copy()
        for _ in range(power):h=tr(h)
        for L,R in product((-1,1),repeat=2):
            mass=sum((1+L*f[a])*(1+R*h[a]) for a in states)/36
            assert mass==(1+L*R*cs[power-1])/4
    print('bounded clock correlations at 1,2,4 gates',cs[0],cs[1],cs[3])
    print('second-interval all-trial same-bit gap',(cs[1]-cs[3])/2)

def verify_optimal_stationary():
    from fractions import Fraction as F
    from collections import Counter
    cells=list(product(range(3),repeat=2))
    def tr(f):
        return [sum(y for (a,b),y in zip(cells,f) if i!=a and j!=b)/4 for i,j in cells]
    freq=Counter()
    top=[]
    for mask in range(512):
        f=[F((mask>>i)&1) for i in range(9)]
        m=sum(f)/9
        row=[sum(f[3*i+r] for r in range(3))/3 for i in range(3)]
        col=[sum(f[3*r+j] for r in range(3))/3 for j in range(3)]
        u=[row[i]+col[j]-2*m for i,j in cells]
        A=sum(v*v for v in u)/9
        B=sum((v-m-w)**2 for v,w in zip(f,u))/9
        if B!=4*A: continue
        h=f[:]
        joint=[]
        for t in range(4):
            h=tr(h)
            joint.append(sum((1-p)*(1-q)+p*q for p,q in zip(f,h))/9)
        assert joint[0]==joint[1]
        gap=joint[1]-joint[3]
        assert gap==F(27,32)*A and gap<=F(1,24)
        if gap==F(1,24): top.append(mask)
        freq[int(9*m),gap]+=1
    witness=sum(1<<k for k in (0,1,3,8))
    assert witness in top and max(g for _,g in freq)==F(1,24)
    k=F(5,9);b=F(37,72)
    assert k-b==F(1,24)
    print('qualifying patterns by count and same-bit gap',sorted(freq.items()))
    print('optimal 3x3 bit mask',witness,'all optimal labeled masks',len(top),
          'common first interval',k,'double clock at second interval',b)

def verify_stationary_clock_prime():
    from flint import acb
    with ctx.workprec(144):
        edge=(arb(16385)/16384)**4096
        def mark(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        flat=acb.integral(lambda g,analytic:mark(g),1,edge).real/(edge-1)
        for X in (4096,65536):
            mass,weighted=arb(0),arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*edge)):
                mass+=n*w
                weighted+=n*w*mark(arb(n)/X)
            x=weighted/mass
            def same(x):
                t=(1+2*x)/4
                direct=(1-t)*arb(5)/9+t*arb(37)/72
                assert (direct-(arb(157)/288-x/48)).contains(0)
                return direct
            observed=same(x)-same(flat)
            assert (observed-(flat-x)/48).contains(0) and observed>0
            print('stationary clock prime',X,'same bit',same(x).str(15),'reference',same(flat).str(15),'gap',observed.str(12))

def verify_matched_prime():
    from flint import acb
    with ctx.workprec(144):
        edge=(arb(16385)/16384)**4096
        def mark(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        flat=acb.integral(lambda g,analytic:mark(g),1,edge).real/(edge-1)
        for X in (4096,65536):
            norm,weighted=arb(0),arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*edge)):
                norm+=n*w
                weighted+=n*w*mark(arb(n)/X)
            prime=weighted/norm
            gap=flat-prime
            assert gap>0
            def tag(z):
                return arb(1)/4+z/2
            direct=(tag(flat)-tag(prime))*3/8
            paired=(tag(flat)-tag(prime))*15/32
            assert (direct-3*gap/16).contains(0) and (paired-15*gap/64).contains(0)
            assert 3*gap/16<paired<gap/4
            print('matched perpendicular prime',X,'paired dark',(15*tag(prime)/32).str(15),
                  'smooth',(15*tag(flat)/32).str(15),'smooth minus prime',paired.str(13),
                  'all-phase gap range', (3*gap/16).str(12),(gap/4).str(12))

def verify_rational_clock_refinements():
    # Pairs are (speed, local clock), in units of one fifth.
    alphabet = ((0, 5), (3, 4), (4, 3), (5, 0))
    assert all(speed**2 + clock**2 == 25 for speed, clock in alphabet)

    def totals(counts):
        return tuple(sum(n * pair[k] for n, pair in zip(counts, alphabet))
                     for k in (0, 1))

    direct = (39, 0, 0, 25)
    first_leg = (0, 4, 27, 1)
    other_leg = (0, 3, 29, 0)
    assert sum(direct) == 64 and sum(first_leg) == sum(other_leg) == 32
    assert totals(direct) == (125, 195)
    assert totals(first_leg) == (125, 97) and totals(other_leg) == (125, 99)
    displacements = (totals(first_leg)[0], totals(other_leg)[0])
    assert displacements == (125, 125)
    for blocks in (1, 2, 3, 4, 17, 64, 257):
        ticks = 64 * blocks
        for high in {blocks // 2, (blocks + 1) // 2}:
            low = blocks - high
            direct_clock = totals(direct)[1] * blocks
            detour_clock = totals(first_leg)[1] * blocks + totals(first_leg)[1] * low + totals(other_leg)[1] * high
            deficit = Fraction(detour_clock - direct_clock, 5 * ticks)
            assert deficit == Fraction(2 * high - blocks, 5 * ticks)
            assert abs(deficit) == Fraction(blocks % 2, 5 * ticks)
    print('64 ticks, detour minus direct = -1/320 or +1/320; 128 ticks = 0; odd J gives 1/(320 J) in the denominator-five alphabet.')


def clock_curve_add(p, q):
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    u, v = q
    if x == u:
        if y == -v:
            return None
        slope = (3*x*x + 4*x - 2499)/(2*y)
    else:
        slope = (v-y)/(u-x)
    w = slope*slope-2-x-u
    return w, slope*(x-w)-y


def clock_curve_speeds(point):
    x, y = point
    assert y*y == x*(x-49)*(x+51) and x < 0
    square = -x/49
    k = Fraction(isqrt(square.numerator),isqrt(square.denominator))
    assert k*k == square and k != 0
    t = abs(y/(49*k))/(5*(1+k*k))
    s = Fraction(7,5)
    pair = (((s+t*k)/2, (t-s*k)/2), ((s-t*k)/2, (t+s*k)/2))
    assert sum(v for v,c in pair) == s and sum(c for v,c in pair) == t
    assert all(v*v+c*c == 1 for v,c in pair)
    return t, pair


def verify_clock_elliptic_curve():
    p = (Fraction(-1),Fraction(-50))
    twice = clock_curve_add(p,p)
    four = clock_curve_add(twice,twice)
    assert twice == (625,-15600)
    assert (9*four[0]+6).denominator != 1
    target=Fraction(57,40)
    assert (4-Fraction(7,5)**2-target**2)/(Fraction(7,5)**2+target**2)==Fraction(3,1277)
    # Eight identical adjustable pairs, four inside each of the two detour legs.
    q = p
    samples = []
    for n in range(1,40,2):
        t,pair=clock_curve_speeds(q)
        if all(0<=v<=1 and 0<=c<=1 for v,c in pair):
            difference=(8*t-8*target)/64
            samples.append((n,float(difference)))
        q = clock_curve_add(q,twice)
    print('2P',twice,'4P short-form X',9*four[0]+6)
    print('target pair clock sum 57/40; irrational slope squared 3/1277; sample odd multiples',samples)


def verify_rational_clock_prime_window(prime_power_atoms, floor_certified):
    with ctx.workprec(148):
        ratio = (arb(16385) / 16384) ** 4096
        threshold = arb(207) / 10000
        for scale in (4096, 65536):
            mass, marked, signed = arb(0), arb(0), arb(0)
            for atom, source in prime_power_atoms(scale, floor_certified(scale * ratio)):
                weight = atom * source
                t = arb(atom) / scale
                marker = (2 * t * (t*t - 1) / (1 + t*t)**2)**2
                higher_clock = (1 + (marker - threshold) / 2) / 2
                assert 0 < higher_clock < 1
                mass += weight
                marked += weight * marker
                signed += weight * (higher_clock - (1 - higher_clock)) / 320
            clock = signed / mass
            delta = clock - (marked / mass - threshold) / 640
            assert delta.contains(0) and delta.abs_upper() < arb('1e-38')
            assert (clock < 0 if scale == 4096 else clock > 0)
            print('Rational detour signed clock',scale,clock.str(13),'absolute discrepancy 1/320')


def verify_octarcon_purity_settings():
    labels = [8*a+b for a in range(8) for b in range(8)
              if bin(a & b).count('1') % 2 == 0]
    def transform(label, x):
        a, b = divmod(label, 8)
        return x ^ a, (-1) ** bin(b & x).count('1')

    def signal(label, matrix):
        return sum(sign * matrix[x][target] for x in range(8)
                   for target, sign in [transform(label, x)])

    def purity(matrix):
        return sum(value**2 for row in matrix for value in row)

    for eta in (Fraction(0), Fraction(2, 5), Fraction(1)):
        matrix = [[(1 if i == j else 1-eta) / Fraction(8)
                   for i in range(8)] for j in range(8)]
        clocks = [signal(label, matrix) / 320 for label in labels if label]
        assert (1+320**2*sum(value**2 for value in clocks))/8 == purity(matrix)
        assert purity(matrix) == (1+7*(1-eta)**2)/8
    for label in labels[1:]:
        matrix = [[Fraction(i == j, 8) for i in range(8)] for j in range(8)]
        for x in range(8):
            target, sign = transform(label,x)
            matrix[target][x] += Fraction(sign,16)
        assert purity(matrix) == Fraction(5,32)
        assert all(signal(other,matrix)==Fraction(label==other,2) for other in labels[1:])

    from itertools import combinations
    bits = {label: 1 << i for i,label in enumerate(labels[1:])}
    contexts = set()
    for x,y,z in combinations(bits,3):
        span = tuple(sorted({x,y,z,x^y,x^z,y^z,x^y^z}))
        if len(span) == 7 and all(v in bits for v in span):
            contexts.add(span)
    contexts = sorted(contexts)
    masks = [sum(bits[v] for v in context) for context in contexts]
    assert len(contexts) == 30 and len(bits) == 35
    coverage = max(bin(a|b|c|d|e).count('1') for a,b,c,d,e in combinations(masks,5))
    chosen = [contexts[i] for i in (0,4,8,13,27,29)]
    assert coverage == 31 and set().union(*chosen) == set(bits)
    print('Octarcon real purity: 35 clock means, 7 diagonal and 28 off-diagonal. Within 30 Pauli contexts, five cover at most 31; six cover all 35.')


def verify_octant_dephasing():
    from fractions import Fraction as Q
    from itertools import product
    from flint import fmpq_mat

    signs=[(1,)+v for v in product((-1,1),repeat=3)]
    frame=fmpq_mat(signs)
    proj=frame*frame.transpose()/8
    assert proj*proj==proj
    def diagonal(v):
        return fmpq_mat([[t if i==j else 0 for j in range(len(v))] for i,t in enumerate(v)])
    def trace(m):
        return sum(m[i,i] for i in range(m.nrows()))
    def test_symmetric(sigma):
        rho=frame*sigma*frame.transpose()/8
        diag=diagonal([rho[i,i] for i in range(8)])
        compressed=frame.transpose()*diag*frame/8
        expected=fmpq_mat([[trace(sigma)/8 if i==j else sigma[i,j]/4 for j in range(4)] for i in range(4)])
        assert compressed==expected and trace(compressed)==trace(sigma)/2
        assert trace(proj*diag)==trace(sigma)/2 and trace(proj*rho)==trace(sigma)
        d=trace(diag*diag)
        assert d==trace(sigma)**2/8+sum(sigma[i,j]**2 for i in range(4) for j in range(i))/2
        return diag,d
    # An oriented rational Berry pivot [2:2:1] gives quaternion rays [7:±1:0:0].
    from math import gcd
    for a in range(2,65):
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            norm=a*a+b*b
            odd=norm//2 if norm%2==0 else norm
            excess=Q(2*a*a*b*b*(a*a-b*b)**2,norm**4)
            probability=Q(1,8)+excess
            assert excess.denominator==odd**4 and excess.numerator%8==0
            assert probability.denominator==8*odd**4
    assert Q(1,8)+Q(64800,41**4)==Q(3344161,22606088)
    populations=[]
    for rotation in (-1,1):
        ray=fmpq_mat([[7],[rotation],[0],[0]])
        diag,_=test_symmetric(ray*ray.transpose()/50)
        populations.append([diag[s,s] for s in range(8)])
    tv=sum(abs(a-b) for a,b in zip(*populations))/2
    assert str((1+tv)/2)=='16/25'
    assert str((1+tv*(1-1))/2)=='1/2'
    for i in range(4):
        for j in range(i+1):
            basis=fmpq_mat([[int((k,l) in {(i,j),(j,i)}) for l in range(4)] for k in range(4)])
            test_symmetric(basis)
    for i in range(4):
        for j in range(i):
            skew=fmpq_mat([[int((k,l)==(i,j))-int((k,l)==(j,i)) for l in range(4)] for k in range(4)])
            matrix=frame*skew*frame.transpose()
            assert all(matrix[k,k]==0 for k in range(8))
    for v,wanted in [((1,0,0,0),Q(1,8)),((1,1,1,1),Q(5,16)),((3,-4,0,0),Q(1,8)+Q(72,625))]:
        col=fmpq_mat([[a] for a in v])
        sigma=col*col.transpose()/sum(a*a for a in v)
        diag,value=test_symmetric(sigma)
        assert str(value)==str(wanted)
        if v==(1,1,1,1):
            assert sorted([8*diag[k,k] for k in range(8)])==[0,0,0,1,1,1,1,4]
    print('Octarcon dephasing: exact compression on 16 operator directions, leakage eta/2, extreme label purities 1/8 and 5/16.')


def verify_octant_label_collisions(prime_power_atoms,floor_certified):
    from flint import arb,ctx

    with ctx.workprec(156):
        aperture=(arb(16385)/16384)**4096
        for scale in (4096,65536):
            mass=moment=quadratic=collision=lossy=arb(0)
            for atom,form in prime_power_atoms(scale,floor_certified(scale*aperture)):
                weight=atom*form
                t=arb(atom)/scale
                c=(1-t*t)/(1+t*t)
                v=2*t/(1+t*t)
                m=c*v
                h=m*m
                high=(1+2*m)/8
                low=(1-2*m)/8
                d=4*(high*high+low*low)
                assert (d-(arb(1)/8+h/2)).contains(0)
                mass+=weight
                moment+=weight*m
                quadratic+=weight*h
                collision+=weight*d
                lossy+=weight*(arb(1)/8+arb(9)/25*h/2)
            same=collision/mass
            redrawn=arb(1)/8+(moment/mass)**2/2
            upstream=lossy/mass
            assert (same-redrawn-(quadratic/mass-(moment/mass)**2)/2).contains(0)
            assert upstream<redrawn<same
            print('Octarcon equality probability',scale,'same atom',same.str(13),'resampled',redrawn.str(13),'upstream coherence 3/5',upstream.str(13),'raw positive total',collision.str(13))


def verify_octant_orientation():
    from flint import fmpz_mat

    signs=[1]*4+[-1]*4
    # Build the realification of the two output densities' difference.
    # Coordinates below are divided by 8*k*f in physical normalization.
    for e,k in [(0,1),(1,3),(1,1)]:
        for a,c,f in [(1,0,1),(3,4,5),(0,1,1)]:
            real=[[((k-e)*(x+y)+2*e*x*int(i==j))*a for j,y in enumerate(signs)] for i,x in enumerate(signs)]
            imaginary=[[(k-e)*(x-y)*c for y in signs] for x in signs]
            block=fmpz_mat([row+[-v for v in other] for row,other in zip(real,imaginary)]+
                           [row+other for row,other in zip(imaginary,real)])
            # Normalization for b=1 is 8*k*f. The realification repeats every eigenvalue twice.
            from flint import fmpz_poly
            x=fmpz_poly([0,1])
            main=((8*k-6*e)*a)**2+((8*k-8*e)*c)**2
            transverse=(2*e*a)**2
            assert block.charpoly()==(x*x-main)**2*(x*x-transverse)**6
    print('Octarcon orientation: signed real coherence survives all downstream pinching; imaginary coherence decays by 1-eta. Block spectra checked at three phases and strengths.')


def verify_octarcon_quaternion_frame(hamilton):
    from collections import Counter
    from flint import fmpz_mat
    from itertools import combinations, product

    labels = tuple((1,)+s for s in product((-1,1), repeat=3))
    edges = tuple(combinations(range(4),2))
    def conjugate(q):
        return (q[0],-q[1],-q[2],-q[3])

    def symmetric_entries(a,b):
        return [a[k]*b[k] for k in range(4)] + [a[k]*b[l]+a[l]*b[k] for k,l in edges]

    def observations(ordered_rows, phase=(3,4)):
        records=[]
        for a,b in ordered_rows:
            diagonal = [x+y for x,y in zip(symmetric_entries(a,a),symmetric_entries(b,b))]
            fringe = [phase[0]*x for x in symmetric_entries(a,b)] + [-phase[1]*(a[k]*b[l]-a[l]*b[k]) for k,l in edges]
            records.extend((diagonal+[0]*6,fringe))
        return records

    def rank(rows,real=False):
        return fmpz_mat([row[:10] for row in rows] if real else rows).rank()

    assert all(sum(a[i]*a[j] for a in labels)==8*(i==j)
               for i in range(4) for j in range(4))
    before={}
    after={}
    second_phase={}
    integral=[]
    coordinates=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    for l,r in product(range(8),repeat=2):
        left,right=labels[l],labels[r]
        original=[tuple(4*x for x in a) for a in labels]
        rotated=[hamilton(hamilton(conjugate(left),a),right) for a in labels]
        before[l,r]=observations(zip(original,rotated))
        integer_gate=all(all(x%4==0 for x in hamilton(hamilton(left,e),conjugate(right))) for e in coordinates)
        if integer_gate:
            integral.append((l,r))
        if l==r:
            signed_rows=[]
            for a in labels:
                moved=hamilton(hamilton(conjugate(left),(0,)+a[1:]),right)
                signed_rows.append((a,(1,)+tuple(x//4 for x in moved[1:])))
            after[l]=observations(signed_rows)
            second_phase[l]=observations(signed_rows,(5,12))
            assert rank(after[l]+before[l,l])==rank(after[l])
    native_ranks=Counter((rank(rows,True),rank(rows)) for rows in before.values())
    assert native_ranks=={(10,12):32,(8,13):32}
    assert len(integral)==32 and all(rank(before[g],True)==10 for g in integral)
    strict_pair_ranks=Counter(rank(before[a]+before[b]) for a,b in combinations(integral,2))
    assert strict_pair_ranks=={14:144,15:256,16:96}
    assert rank(before[0,0]+before[1,2])==16
    assert [rank(after[i],True) for i in after]==[10]*8
    assert max(rank(after[a]+after[b]) for a,b in combinations(after,2))==15
    assert rank(after[3]+after[5]+after[6])==16
    assert rank(after[0]+second_phase[1])==16
    print('At different calibrated phases, label settings 0 and 1 already have rank 16.')
    print('At the same fixed phase, four quaternion coordinates: 1 resolved native setting for real states; complex states require 2 before encoding or 3 after encoding.')
    print('Among 496 pairs of universally integral coordinate-first gates the rank histogram is',sorted(strict_pair_ranks.items()))


def verify_frame_coherence():
    from fractions import Fraction as F
    from itertools import combinations, product
    signs=list(product((-1,1), repeat=3))
    # Establish the operator identity on every independent symmetric input.
    for k,l in [(i,j) for i in range(4) for j in range(i,4)]:
        sigma=[[F(int((i==k and j==l) or (i==l and j==k))) for j in range(4)] for i in range(4)]
        states=[(1,)+s for s in signs]
        perm=[signs.index((s[2],s[0],s[1])) for s in signs]
        rho=[[sum(x*m*y for x,row in zip(a,sigma) for m,y in zip(row,b))/8
               for b in states] for a in states]
        sums=[(rho[i][i]+rho[j][j])/2 for i,j in enumerate(perm)]
        diag=[sums[i]-sums[perm[i]]+sums[perm[perm[i]]] for i in range(8)]
        assert diag==[rho[i][i] for i in range(8)]
        output=[[F(0) for _ in range(4)] for _ in range(4)]
        for i,j in combinations(range(4),2):
            output[i][j]=output[j][i]=sum(v*a[i]*a[j] for a,v in zip(states,diag))/2
        leftovers=[]
        for i,j in enumerate(perm):
            a,b=states[i],states[j]
            leftovers.append(8*rho[i][j]-sum(x*d*y for x,row in zip(a,output) for d,y in zip(row,b)))
        for k in range(4):
            output[k][k]=sum(value*states[i][k]*states[j][k] for i,(j,value) in enumerate(zip(perm,leftovers)))/8
        assert output==sigma
    print('One cyclic native control reconstructs every real quaternion-state entry on all ten symmetric test operators.')


def verify_frame_phase_scores():
    from fractions import Fraction as F
    from itertools import product

    for t in (F(1),F(6,5),F(5,4),F(9,7)):
        c=(1-t*t)/(1+t*t)
        v=2*t/(1+t*t)
        j=c*c
        h=j*(1-j)
        for rz,iz in ((c*v,F(0)),(c*v/2,c*v/2),(F(0),c*v)):
            assert rz**2+iz**2<=h
            def port(sign1,sign2,a,b):
                diag1=F(1,8)*(1+2*sign1*rz)
                diag2=F(1,8)*(1+2*sign2*rz)
                cross=(j+sign1*sign2*(1-j)+(sign1+sign2)*rz)/8
                imaginary=(sign2-sign1)*iz/8
                total=(diag1+diag2)/2
                return total,(total+a*cross-b*imaginary)/2
            def marginal(a,b,class_):
                total=bright=F(0)
                for s in product((-1,1),repeat=3):
                    if (s[0]!=s[2])==class_:
                        m,p=port(s[0],s[2],a,b)
                        assert 0<=p<=m
                        total+=m
                        bright+=p
                assert total==F(1,2)
                return bright,total-bright
            for a,b in ((F(1),F(0)),(F(3,5),F(4,5)),(F(0),F(1))):
                for u,w in ((a,b),(-b,a),(a,-b)):
                    registers=[]
                    for class_ in (True,False):
                        discord=[]
                        for a1,b1,a2,b2 in ((a,b,u,w),(-b,a,-w,u)):
                            r1,k1=marginal(a1,b1,class_)
                            r2,k2=marginal(a2,b2,class_)
                            discord.append(2*(r1*k2+k1*r2))
                        registers.append(sum(discord)-F(1,4))
                    B,R=registers
                    assert R==(1-a*u-b*w)/4
                    assert B==h+(1-2*j)**2*R and B-R<=h<=B
                    assert rz*rz<=h
                    if R!=F(1,4):
                        assert (B-R)/(1-4*R)==h
    print('Octant frame: both paired-phase scores bracket the same mark, with exact recovery at zero relative drift and a singular mixed-phase reference at 1/4.')


def verify_one_copy_aperture():
    from flint import arb, ctx

    with ctx.workprec(160):
        dilation = (arb(16385)/16384)**4096
        endpoint = ((1-dilation**2)/(1+dilation**2))**2
        scale = 2*(1-endpoint)/(2-endpoint)
        error = endpoint/(2-endpoint)
        assert 0 < endpoint < 1 and 0 < scale < 1
        assert ((1-scale)-error).contains(0)
        assert (scale/(1-endpoint)-1-error).contains(0)
        print('Positive single-copy readout on the full aperture: optimal scale',scale.str(13),'unavoidable relative error',error.str(13))


def verify_quaternion_prime_bracket(prime_power_atoms,floor_certified):
    with ctx.workprec(148):
        dilation=(arb(16385)/16384)**4096
        for scale in (4096,65536):
            mass=lower=upper=mark=reference=loss=arb(0)
            recovered=arb(0)
            for atom,weight_per_atom in prime_power_atoms(scale,floor_certified(scale*dilation)):
                weight=atom*weight_per_atom
                t=arb(atom)/scale
                j=((1-t*t)/(1+t*t))**2
                h=j*(1-j)
                # Copy one has phase zero. The second has cosine 1-2j.
                # The state has real coherence 3*CV/5 and unchanged populations.
                r=j/2
                b=h+(1-4*h)*r
                assert b-r<=h<=b and h>=arb(9)*h/25
                mass+=weight
                mark+=weight*h
                lower+=weight*arb(9)*h/25
                reference+=weight*r
                upper+=weight*b
                loss+=weight*h*r
                recovered+=weight*(b-r)/(1-4*r)
            h,lo,hi,r,hr=[value/mass for value in (mark,lower,upper,reference,loss)]
            naive=(hi-r)/(1-4*r)
            assert (recovered/mass-h).contains(0)
            assert ((h-naive)-4*(hr-h*r)/(1-4*r)).contains(0)
            assert lo<hi-r<h<hi and naive<h
            print('Quaternion frame common-mark bounds',scale,'self-reference lower',(hi-r).str(13),'ideal',h.str(13),'upper',hi.str(13))
            print('Quaternion frame pooled ratio systematic underestimate',scale,(h-naive).str(13),'raw coherence lower',lo.str(13))


def verify_octarcon_native_returns(hamilton):
    from collections import Counter
    from itertools import combinations, product
    signs = tuple(product((-1,1), repeat=3))
    vertices = tuple((0,)+tuple(2*s for s in triple) for triple in signs)
    gates = tuple((1,)+triple for triple in signs)
    identity = (2,0,0,0)
    def conjugate(q):
        return (q[0],-q[1],-q[2],-q[3])
    def step(q,left,right):
        raw = hamilton(hamilton(left,q),conjugate(right))
        assert all(x % 4 == 0 for x in raw)
        return tuple(x//4 for x in raw)
    def side_product(left,right):
        raw=hamilton(left,right)
        assert all(x%2==0 for x in raw)
        return tuple(x//2 for x in raw)
    side_two = {side_product(l,r) for l,r in product(gates,repeat=2)}
    group = side_two | {(-2,0,0,0)}
    assert len(side_two)==23 and len(group)==24
    assert {side_product(l,r) for l,r in product(group,repeat=2)}==group
    def images(side):
        return {tuple(step(q,l,r) for q in vertices) for l,r in product(side,repeat=2)}
    one,two,all_words = (images(side) for side in (gates,side_two,group))
    assert len(all_words) == 288 and len({m[0] for m in all_words})==96
    def returns(collection):
        histogram=Counter(sum(q in vertices for q in m) for m in collection)
        assert set(histogram)=={0,8}
        kept={tuple(vertices.index(q) for q in m) for m in collection if m[0] in vertices}
        return histogram,kept
    assert returns(one)[0]=={0:56,8:8} and returns(two)[0]=={0:264,8:23}
    assert returns(all_words)[0]=={0:264,8:24}
    intermediate={m for m in one if all(all(x%2==0 for x in q) for q in m)}
    integral={}
    for first in intermediate:
        for li,left in enumerate(gates):
            for ri,right in enumerate(gates):
                m=tuple(step(q,left,right) for q in first)
                if m[0] in vertices:
                    assert all(q in vertices for q in m)
                    integral[tuple(vertices.index(q) for q in m)]=(first,li,ri)
    assert len(intermediate)==32 and len(integral)==23
    def compose(perm,other):
        return tuple(perm[x] for x in other)
    zero=tuple(range(8))
    opposite=tuple(vertices.index(tuple(-s for s in q)) for q in vertices)
    side=[a*b*c for a,b,c in signs]
    klein={p for p in integral if compose(p,p)==zero and all(side[x]==side[p[x]] for x in zero)}
    assert len(klein)==4
    rot=min(returns(one)[1])
    coset={compose(rot,p) for p in klein}
    assert len(coset)==4 and coset<=returns(one)[1]
    design=sorted((klein-{zero}) | {compose(opposite,p) for p in coset})
    assert len(design)==7 and all(p in integral for p in design)
    exposures=Counter((i,j) for p in design for i,j in enumerate(p))
    assert exposures=={(i,j):1 for i in zero for j in zero if i!=j}
    one_masks={frozenset(tuple(sorted((i,j))) for i,j in enumerate(p) if i!=j) for p in returns(one)[1]}
    all_pairs=set().union(*one_masks)
    assert len(all_pairs)==12
    assert max(len(a|b) for a,b in combinations(one_masks,2))<12
    assert max(len(a|b|c) for a,b,c in combinations(one_masks,3))==12
    masks={frozenset(tuple(sorted((i,j))) for i,j in enumerate(p) if i!=j) for p in returns(all_words)[1]}
    assert max(len(set().union(*combo)) for combo in combinations(masks,6))<28
    fg,sg = (7,1),(7,4)
    first = tuple(step(q,gates[fg[0]],gates[fg[1]]) for q in vertices)
    assert first in intermediate
    second = tuple(step(q,gates[sg[0]],gates[sg[1]]) for q in first)
    assert second[0]==vertices[7] and second[7]==vertices[0] and all(q in vertices for q in second)
    print('Octarcon return directions: 64 single gates, 8 full returns; 23 two-step full returns, all 23 have integral witnesses.')
    print('Seven integral two-step settings cover each ordered off-diagonal exactly once; antipode pair 0,7 uses native index pairs',fg,sg)
    print('3 resolved one-step settings cover the 12 real within-tetrahedron pairs; even six unrestricted return words miss at least one of the 28 pairs.')
    return design


def verify_octarcon_directed_phase(design):
    from fractions import Fraction as F
    phase_real,phase_imag = F(3,5),F(4,5)
    # An exact Hermitian sample from two rational integer vectors, normalized by its trace.
    amplitudes = [(i-3,(-1)**i*(i+1)) for i in range(8)]
    norm = sum(a*a+b*b for a,b in amplitudes)
    matrix = [[(F(a*c+b*d,norm),F(b*c-a*d,norm)) for c,d in amplitudes] for a,b in amplitudes]
    differences,sums={},{}
    for p in design:
        for i,j in enumerate(p):
            real,imag=matrix[i][j]
            differences[i,j] = phase_real*real-phase_imag*imag
            sums[i,j] = (matrix[i][i][0]+matrix[j][j][0])/2
    for i in range(8):
        j,k=(i+1)%8,(i+2)%8
        assert sums[i,j]+sums[i,k]-sums[j,k] == matrix[i][i][0]
        for j in range(i):
            u,w=differences[i,j],differences[j,i]
            assert ((u+w)/(2*phase_real),(w-u)/(2*phase_imag))==matrix[i][j]
    m,height=7,5
    for _ in range(6):
        k=(m-1)//2
        assert m*m-2*height*height == -1 and k*k+(k+1)**2==height*height
        m,height=3*m+4*height,2*m+3*height
    print('Seven calibrated native settings recovered every complex entry; sharp 3:4-reference worst error factor 5/3.')


def verify_octarcon_unresolved_purity():
    from fractions import Fraction as F
    from itertools import permutations, product
    axes=list(range(4))
    signs=[1,1,-1,-1]
    state=[1]*4+signs
    rho=[[F(a*b,8) for b in state] for a in state]
    mixture=[[value if (i<4)==(j<4) else F(0) for j,value in enumerate(row)] for i,row in enumerate(rho)]
    def purity(matrix):
        return sum(x*x for row in matrix for x in row)
    assert purity(rho)==1 and purity(mixture)==F(1,2)
    for perm in permutations(axes):
        if sum(perm[i]>perm[j] for i in axes for j in axes if i<j)%2:
            continue
        for flip in (0,1):
            action=[4*(e^flip)+perm[i] for e in range(2) for i in axes]
            assert sum(rho[i][j]-mixture[i][j] for i,j in enumerate(action))==0
    # On |00>,|01>,|10>,|11>, check 2SWAP=I+XX+YY+ZZ without any floats.
    for i,j in product(range(2),repeat=2):
        for k,l in product(range(2),repeat=2):
            same = int((k,l)==(i,j))
            exchanged = int((k,l)==(j,i))
            flipped = int((k,l)==(1-i,1-j))
            xx, yy = flipped,-((-1)**(i+j))*flipped
            zz = (-1)**(i+j)*same
            assert 2*exchanged == same+xx+yy+zz
    print('Max hidden purity 1/2 despite all pooled return words; calibrated opposite-label two-copy identity verified.')


def verify_octarcon_native_prime(prime_power_atoms, floor_certified):
    with ctx.workprec(148):
        dilation = (arb(16385)/16384)**4096
        for scale in (4096,65536):
            mass,linear,squared=arb(0),arb(0),arb(0)
            for n,source in prime_power_atoms(scale,floor_certified(scale*dilation)):
                w=n*source
                t=arb(n)/scale
                c=(1-t*t)/(1+t*t)
                v=2*t/(1+t*t)
                assert (c*c+v*v-1).contains(0)
                mass+=w
                linear+=w*c*v
                squared+=w*c*c*v*v
            mean=linear/mass
            x=squared/mass
            variance=x-mean*mean
            assert variance>0
            for eta in (arb(0),arb(1)/2,arb(1)):
                product=4*(1-eta)**2*x
                purity_loss=2*eta*(2-eta)*x
                assert (purity_loss+product/2-2*x).contains(0)
            print('Native octant clock at X',scale,'common atom',(x/80).str(13),
                  'independent atoms',(mean*mean/80).str(13),'pairing difference',(variance/80).str(13))
            print('Window average of the linear signed amplitude',scale,mean.str(14))


def verify_octarcon_prime_heights():
    from fractions import Fraction as F
    from math import gcd
    candidates = equalities = 0
    for b in range(1,130):
        for a in range(b+1,(4*b)//3+1):
            if gcd(a,b)!=1:
                continue
            g=gcd(a*a+b*b,2)
            h=(a*a+b*b)//g
            u,v=(a*a-b*b)//g,2*a*b//g
            single=F(2*u*v,h*h)
            double=single**2
            bound=F(4*(h-1)**2*(2*h-1),h**4)
            assert single.denominator==h*h and double.denominator==h**4
            assert double.numerator%64==0 and double>=bound
            assert (double==bound)==(a==b+1)
            candidates+=1
            equalities+=int(double==bound)
    assert min(candidates,equalities)>0
    print('Exact prime-clock heights:',candidates,'primitive rational inputs checked,',equalities,'sharp consecutive-numerator equality cases.')


def verify_octarcon_preserved_hopf(hamilton):
    from itertools import product
    signs = tuple(product((-1,1),repeat=3))
    gates = tuple((1,)+s for s in signs)
    vertices = tuple((0,)+tuple(2*x for x in s) for s in signs)
    identity = (2,0,0,0)
    axis = (0,2,0,0)
    def conjugate(p):
        return (p[0],-p[1],-p[2],-p[3])
    def mult(p,q):
        out=hamilton(p,q)
        assert all(x%2==0 for x in out)
        return tuple(x//2 for x in out)
    def rotate(l,p,r):
        return mult(mult(l,p),conjugate(r))
    def observer(r):
        return rotate(conjugate(r),axis,conjugate(r))
    def away(p):
        return tuple(-x for x in p)
    nat=[(l,r) for l in gates for r in gates]
    assert all(observer(r) not in (axis,away(axis)) for r in gates)
    assert sum(observer(mult(l,r)) in (axis,away(axis)) for l,r in nat)==32
    start=(identity,identity)
    frontier={start:()}
    antipode=tuple(map(away,vertices))
    best=None
    for depth in range(1,4):
        nxt={}
        for (left,right),word in frontier.items():
            for li,ri in product(range(8),repeat=2):
                x,y=mult(gates[li],left),mult(gates[ri],right)
                if x[0]<0 or (x[0]==0 and next(t for t in x if t)<0):
                    x,y=away(x),away(y)
                if (x,y) in nxt: continue
                image=tuple(rotate(x,p,y) for p in vertices)
                if any(t%2 for q in image for t in q): continue
                nxt[x,y]=word+((li,ri),)
        frontier=nxt
        perms=set()
        for (x,y),word in frontier.items():
            if observer(y) not in (axis,away(axis)):continue
            image=tuple(rotate(x,p,y) for p in vertices)
            if all(q in vertices for q in image):
                perms.add(tuple(vertices.index(q) for q in image))
                if image==antipode and best is None: best=word
        edges={(i,j) for p in perms for i,j in enumerate(p) if i<j}
        assert (len(perms),len(edges))==((0,0),(7,24),(8,28))[depth-1]
        print('Octarcon cube-return settings preserving the fixed Hopf fiber, depth',depth,'maps',len(perms),'pairs',len(edges))
    assert len(best)==3
    print('Strictly integral global antipode word',best)


def verify_octarcon_positive_loss(prime_power_atoms, floor_certified):
    with ctx.workprec(148):
        dilation = (arb(16385)/16384)**4096
        for scale in (4096,65536):
            atoms=[]
            for n,source in sorted(prime_power_atoms(scale,floor_certified(scale*dilation)),key=lambda entry:entry[0]):
                weight=n*source
                t=arb(n)/scale
                mark=(2*t*(t*t-1)/(1+t*t)**2)**2
                if atoms: assert mark>atoms[-1][2]
                atoms.append((n,weight,mark))
            mass=sum(w for _,w,_ in atoms)
            raw=sum(w*h for _,w,h in atoms)
            budget=raw/100
            used=hidden=arb(0)
            for n,weight,mark in atoms:
                if used+weight*mark<budget:
                    used+=weight*mark
                    hidden+=weight
                    continue
                fraction=(budget-used)/(weight*mark)
                assert 0<fraction<1
                lost=(hidden+weight*fraction)/mass
                assert ((used+weight*mark*fraction)/raw-arb(1)/100).contains(0)
                # Dual certificate: 1/h_* prices a unit of the weighted loss.
                dual=(budget/mark+sum(w*(1-h/mark) for k,w,h in atoms if k<n))/mass
                assert (lost-dual).contains(0) and (lost-dual).abs_upper()<arb('1e-35')
                print('One percent of the native mark may hide this source-mass fraction',scale,lost.str(13),'boundary atom',n,'fraction',fraction.str(12))
                break
            else:
                raise AssertionError('Window budget had no interior boundary atom')


def verify_octarcon_five_rational_bases():
    from itertools import combinations
    path = (0,7,1,6,2,5,3,4)
    pairs = tuple(combinations(range(8), 2))
    rows = []
    edges = set()
    for shift in range(4):
        order = [(label + shift) % 8 for label in path]
        basis = [[Fraction(i==j) for j in range(8)] for i in range(8)]
        for i,j in zip(order,order[1:]):
            edges.add(tuple(sorted((i,j))))
            row_i,row_j = basis[i],basis[j]
            basis[i] = [(3*x-4*y)/5 for x,y in zip(row_i,row_j)]
            basis[j] = [(4*x+3*y)/5 for x,y in zip(row_i,row_j)]
        columns = list(zip(*basis))
        assert all(sum(x*y for x,y in zip(columns[i],columns[j])) == (i==j)
                   for i in range(8) for j in range(8))
        rows.extend([[2*col[i]*col[j] for i,j in pairs] for col in columns[:7]])
    assert edges == set(pairs)
    prime = 101
    table = [[v.numerator*pow(v.denominator,-1,prime)%prime for v in row] for row in rows]
    det = 1
    for i in range(len(table)):
        pivot = next(j for j in range(i,len(table)) if table[j][i])
        if pivot != i:
            table[i],table[pivot] = table[pivot],table[i]
            det = -det
        value = table[i][i]
        det = det*value%prime
        for j in range(i+1,len(table)):
            factor = table[j][i]*pow(value,-1,prime)%prime
            table[j] = [(x-factor*y)%prime for x,y in zip(table[j],table[i])]
    assert det == 5
    print('Five real rational bases: the standard axes and 4 rotated paths give full rank; off-diagonal determinant mod',prime,'=',det)


def verify_crt_window():
    from math import gcd
    from fractions import Fraction as F
    units=[i for i in range(1,40) if gcd(i,40)==1]


    def predicate(u):
        return int((u%5==1)!=(u%8==1))


    def bank():
        return [[predicate(a*u) for u in units] for a in units]


    def verify_crt_bank():
        A=bank()
        dot=lambda x,y:sum(a*b for a,b in zip(x,y))
        H=[[1-2*w for w in row] for row in A]
        assert len(units)==16
        assert {u for u in units if predicate(u)}=={i for i in units if (i-1)%5==0 and (i-1)%8!=0 or (i-1)%5!=0 and (i-1)%8==0}
        for i,j in product(range(16),repeat=2):
            assert dot(A[i],A[j])==2+4*(i==j)
            assert dot(H[i],H[j])==16*(i==j)
        samples=[[int(i==j) for j in range(16)] for i in range(16)]+[list(range(16))]
        for w in samples:
            D=[dot(row,w) for row in A]
            M=sum(w)
            assert sum(D)==6*M
            for j in range(16):
                assert sum(row[j]*p for row,p in zip(A,D))-2*M==4*w[j]
        # The normalized Fourier expansion of an indicator of one residue on either four-element factor is 1/4 on each factor character.
        print('six residues giving a dark port',[u for u in units if predicate(u)])
        print('all 16 setting rows: row size 6, distinct-row intersections 2, signed Hadamard Gram 16I')


    verify_crt_bank()
    A=bank()
    with ctx.workprec(148):
        edge=(arb(16385)/16384)**4096
        for X in (4096,65536):
            w=[arb(0) for _ in units]
            marked=[arb(0) for _ in units]
            exceptional,total=arb(0),arb(0)
            excl_mark,all_mark=arb(0),arb(0)
            for k,mu in prime_power_atoms(X,floor_certified(X*edge)):
                weight=k*mu
                total+=weight
                v=arb(k)/X
                H=(2*v*(v*v-1)/(1+v*v)**2)**2
                all_mark+=weight*H
                if gcd(k,40)==1:
                    j=units.index(k%40)
                    w[j]+=weight
                    marked[j]+=weight*H
                else:
                    exceptional+=weight
                    excl_mark+=weight*H
            mass=sum(w)
            assert (total-mass-exceptional).contains(0)
            D=[sum(val*t for val,t in zip(row,w)) for row in A]
            errs=[]
            for i,value in enumerate(w):
                rec=(sum(row[i]*d for row,d in zip(A,D))-2*mass)/4
                errs.append((rec-value).abs_upper())
                assert (rec-value).contains(0) and (rec-value).abs_upper()<arb('1e-33')
            marked_ports=[sum(val*t for val,t in zip(row,marked)) for row in A]
            recovered=(sum(marked_ports)/6+excl_mark)/total
            assert (recovered-all_mark/total).contains(0) and (recovered-all_mark/total).abs_upper()<arb('1e-36')
            print('CRT classical pooled mark',X,recovered.str(16),'unit-only pooled dark mark',(sum(marked_ports)/(16*mass)).str(16))
            prob=D[0]/mass
            print('CRT matched detour',X,'unit-weight dark probability',prob.str(16),
                  'minus 3/8',(prob-arb(3)/8).str(12),'exceptional mass',exceptional.str(10))
            print('CRT max progression bias',max(abs(t/mass-arb(1)/16) for t in w).str(12),
                  'max certified absolute reconstruction error',max(errs).str(7))

def verify_native_cycle_prime():
    from flint import acb

    with ctx.workprec(144):
        edge=(arb(16385)/16384)**4096
        def mark(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        flat=acb.integral(lambda g,analytic:mark(g),1,edge).real/(edge-1)
        for scale in (4096,65536):
            mass,weighted=arb(0),arb(0)
            for n,w in prime_power_atoms(scale,floor_certified(scale*edge)):
                mass+=n*w
                weighted+=n*w*mark(arb(n)/scale)
            mean=weighted/mass
            for size,strength in ((2,arb(2)/3),(58,arb(2522)/3363)):
                prime=strength*(1+2*mean)/4
                smooth=strength*(1+2*flat)/4
                assert prime<smooth and (prime-smooth-strength*(mean-flat)/2).contains(0)
                print('native two-letter frame',scale,size,prime.str(15),smooth.str(15),
                      'gap',(prime-smooth).str(13))


def verify_binomial_exposure():
    from flint import acb
    def binomial_tail(total, cut, prob, tolerance):
        """Sum from cut up, enclosing the omitted upper tail by a geometric tail."""
        complement = 1-prob
        odds = prob/complement
        remaining = total-cut
        log_mass = ((arb(total+1).lgamma()-arb(cut+1).lgamma()-arb(remaining+1).lgamma())
                    + cut*prob.log()+remaining*complement.log())
        mass = log_mass.exp()
        result = arb(0)
        for k in range(cut, total+1):
            ratio = odds*(total-k)/(k+1)
            if (k-cut)%256==0:
                assert ratio < 1
                remainder = mass/(1-ratio)
                if remainder < tolerance:
                    return result.union(result+remainder)
            result += mass
            mass *= ratio
        return result


    def bayes_error(total, p, q):
        assert p<q
        cut = (total*((1-p)/(1-q)).log()/(q*(1-p)/(p*(1-q))).log()).ceil().unique_fmpz()
        assert cut is not None
        cut = int(cut)
        tolerance = arb(1)/10**20
        return (binomial_tail(total, cut, p, tolerance)
                +binomial_tail(total, total-cut+1, 1-q, tolerance))/2


    def verify_risk(search=False):
        with ctx.workprec(256):
            from fractions import Fraction as F
            from math import comb
            for n in (12,19):
                p0,q0=F(1,4),F(1,2)
                exact=sum(comb(n,k)*min(p0**k*(1-p0)**(n-k),q0**k*(1-q0)**(n-k))
                          for k in range(n+1))/2
                computed=bayes_error(n,arb(1)/4,arb(1)/2)
                assert computed.contains(arb(exact.numerator)/exact.denominator)
            edge = (arb(16385)/16384)**4096
            def mark(g):
                return (2*g*(g*g-1)/(1+g*g)**2)**2
            ref = acb.integral(lambda g,analytic: mark(g), 1, edge).real/(edge-1)
            mass, scored = arb(0), arb(0)
            X = 4096
            for n,w in prime_power_atoms(X,floor_certified(X*edge)):
                mass += n*w
                scored += n*w*mark(arb(n)/X)
            efficiency=arb(18720)/18769
            p,q=[efficiency*(1+2*mean)/4 for mean in (scored/mass,ref)]
            target=arb(1)/20
            # Search on demand; the published replay also verifies both boundary counts.
            low,high=(356000000,357000000) if search else (356451249,356451250)
            if search:
                while high-low>1:
                    mid=(low+high)//2
                    error=bayes_error(mid,p,q)
                    if error < target:
                        high=mid
                    elif error > target:
                        low=mid
                    else:
                        raise ArithmeticError('undecided comparison at '+str(mid))
            for number in (low,high):
                error=bayes_error(number,p,q)
                print('finite return risk',number,error.str(24),flush=True)
                assert (number==low and error>target) or (number==high and error<target)


    verify_risk()


def verify_prime_cut():
    from flint import acb

    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        def mark(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        def score(H):
            plus=arb(3)/4-H/2
            one=(5*plus+9*(1-plus))/16
            return 1440*one/2401
        flat=acb.integral(lambda g,analytic:mark(g),1,G).real/(G-1)
        for X in (4096,65536):
            mass,value=arb(0),arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*G)):
                mass+=n*w
                value+=n*w*mark(arb(n)/X)
            mean=value/mass
            gap=score(mean)-score(flat)
            assert (gap-180*(mean-flat)/2401).contains(0) and gap<0
            print('return test',X,'one-cycle gap 0','two-cycle orthogonal',score(mean).str(15),
                  'reference',score(flat).str(15),'gap',gap.str(15))


def verify_prime_port():
    from flint import acb

    with ctx.workprec(144):
        edge = (arb(16385)/16384)**4096
        def mark(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        def fast(mean):
            plus = arb(3)/4 - mean/2
            routed = (5*plus + 9*(1-plus))/16
            assert (routed - (3+mean)/8).contains(0)
            return routed
        def selected(p):
            return 25*p/(9+16*p)
        def changed(p):
            return (1+0*p)/5 + 7*p/15
        reference = acb.integral(lambda g, analytic: mark(g), 1, edge).real/(edge-1)
        for scale in (4096, 65536):
            weights = arb(0)
            marked = arb(0)
            for n, logp in prime_power_atoms(scale, floor_certified(scale*edge)):
                weighted_atom = n*logp
                weights += weighted_atom
                marked += weighted_atom*mark(arb(n)/scale)
            mean = marked/weights
            actual = selected(fast(mean))
            smooth = selected(fast(reference))
            gain = 1800/((120+16*mean)*(120+16*reference))
            assert (actual-smooth-gain*(mean-reference)).contains(0)
            assert ((120*actual-75)/(25-16*actual)-mean).contains(0)
            assert 1800/arb(124)**2 < gain < arb(1)/8
            moved = selected(changed(fast(mean)))-selected(changed(fast(reference)))
            assert actual < smooth and moved < 0
            print('clock fast', scale, 'prime', actual.str(15), 'smooth', smooth.str(15),
                  'gap', (actual-smooth).str(13), 'rotated gap', moved.str(13))


def verify_corrected_prime():
    from flint import acb

    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        def scores(g):
            z=2*g/(1+g*g)
            v=(g*g-1)/(g*g+1)
            H=(z*v)**2
            return z,H
        flat=acb.integral(lambda g,analytic:scores(g)[1],1,G).real/(G-1)
        for X in (4096,65536):
            mass,clock,raw,total,copies=[arb(0) for _ in range(5)]
            capMass={m:arb(0) for m in (1,4)}
            capTotal=dict(capMass)
            for n,w in prime_power_atoms(X,floor_certified(X*G)):
                g=arb(n)/X
                a,f=scores(g);weight=n*w
                mass+=weight;clock+=weight*a
                raw+=weight*a*f;total+=weight*f;copies+=weight/a
                t=1-a*a;power=arb(1);inverse=arb(1);c=arb(1)
                for m in range(1,5):
                    c*=arb(2*m-1)/(2*m);power*=t;inverse+=c*power
                    if m in capMass:
                        capMass[m]+=weight*a*inverse
                        capTotal[m]+=weight*a*inverse*f
            assert 1<copies/clock<arb(25)/9
            print('inverse path',X,'clock', (raw/clock).str(16),'coordinate',(total/mass).str(16),'flat',flat.str(16),
                  'conditional probe cost',(copies/clock).str(14))
            for m in capMass:
                print('capped path',X,m,(capTotal[m]/capMass[m]).str(16),'coordinate bias',(capTotal[m]/capMass[m]-total/mass).str(12))
def verify_clock_prime():
    from flint import acb
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        def s(g):return (2*g+acb(0,1)*(g*g-1))/(1+g*g)
        center=s(G)**2
        flat=acb.integral(lambda g,analytic:s(g)**4,1,G)/(G-1)
        for X in (4096,65536):
            mass=arb(0);total=acb(0)
            for k,w in prime_power_atoms(X,floor_certified(X*G)):
                mass+=k*w;total+=k*w*s(arb(k)/X)**4
            for name,mean in (('prime',total/mass),('flat',flat)):
                u,v=(mean/center).real,(mean/center).imag
                q0=3*(1+u)/8
                qp=(5-3*u+4*v)/16
                qm=(5-3*u-4*v)/16
                assert (q0+qp+qm-1).contains(0)
                assert ((acb(8*q0/3-1,2*(qp-qm))*center)-mean).contains(0)
                print(X,name,'conditional label vector',*(q.str(14) for q in (q0,qp,qm)))
def verify_program_counters():
    """Check mark selection, inversion from paired flags and the exact success instrument."""
    from flint import acb
    with ctx.workprec(144):
        G = (arb(16385)/16384)**4096
        def rotor(g):
            return (2*g+acb(0,1)*(g*g-1))/(1+g*g)
        center = rotor(acb(G))**2
        shift = acb(arb(12)/13,arb(5)/13)
        minimum = (1+center.real)/3
        paired_minimum = (1+(center*shift).real)/3
        assert arb('0.62667890') < minimum < arb('0.62667892')
        assert arb('0.54322852') < paired_minimum < arb('0.54322854')
        print('single and shifted guarantees',minimum.str(15),paired_minimum.str(15))
        # The two rows are normalized and supported on disjoint signal sectors.
        assert (abs(center)**2-1).contains(0)
        for mark in (1,arb(5)/4,G):
            y = rotor(acb(mark))**4
            ket0 = 2+2*y/center
            ket1 = 2*y+2*y*y/center
            assert (ket1-y*ket0).contains(0)
            assert (abs(ket0)**2/24-(1+(y/center).real)/3).contains(0)
        flat = [acb.integral(lambda g,analytic:rotor(g)**(4*q),1,G)/(G-1) for q in (1,2)]
        for X in (4096,65536):
            mass,success = arb(0),arb(0)
            first,second,retained = acb(0),acb(0),acb(0)
            for k,w in prime_power_atoms(X,floor_certified(X*G)):
                y = rotor(acb(arb(k)/X))**4
                weight = k*w
                p = (1+(y/center).real)/3
                mass += weight
                success += weight*p
                first += weight*y
                second += weight*y*y
                retained += weight*p*y
            for label,(a,b) in (('prime',(first/mass,second/mass)),('smooth',flat)):
                rate = (1+(a/center).real)/3
                biased = (a+(b/center+center)/2)/(3*rate)
                if label == 'prime':
                    assert (rate-success/mass).contains(0) and (biased-retained/success).contains(0)
                plus = (1+(a/(center*shift)).real)/3
                minus = (1+(a*shift/center).real)/3
                recovered = acb((3*(plus+minus)-2)/(2*shift.real),3*(plus-minus)/(2*shift.imag))*center
                assert (recovered-a).contains(0)
                print('program flags',X,label,'rate',rate.str(15),'postselected real',biased.real.str(15),
                      'raw real',a.real.str(15),'shifted',plus.str(15),minus.str(15))


def certify_handoff():
    with ctx.workprec(192):
        G=(arb(16385)/16384)**4096
        A=4*(2*G.atan()-arb.pi()/2)
        assert 2*arb.pi()/7 < A < 2*arb.pi()/6
        gstar=(arb.pi()/4+arb.pi()/28).tan()
        assert 1 < gstar < G
        print('aggregate phase aperture',A.str(17),'sevenfold alias center',gstar.str(17))
        for lev in (4,8,12):
            unit=10**lev
            num=int((unit*gstar).floor().unique_fmpz())
            u,v=rational_phase(Fraction(num,unit))
            r,s=power((u,v),7)
            def to_ball(x):
                return arb(x.numerator)/x.denominator
            inc=to_ball((1-u)**2+v*v).sqrt()
            outc=to_ball((1-r)**2+s*s).sqrt()
            print('mark',Fraction(num,unit),'input/output chord',inc.str(12),outc.str(12))
    assert Fraction(1,32)**2/2==Fraction(1,2048)
    print('selected-pair and raw-forward two-frame aligned success',Fraction(1,2),Fraction(1,2048))

def verify_prime_fusion():
    from flint import acb
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        def phase(g):
            z=2*g/(1+g*g)
            v=(g*g-1)/(1+g*g)
            return (z+acb(0,1)*v)**4
        mean=acb.integral(lambda g,analytic:phase(g),1,G)/(G-1)
        assert 0<abs(mean)<arb(63)/64
        print('uniform phase visibility modulus',abs(mean).str(16))
        for X in (4096,65536):
            mass=arb(0)
            total=acb(0)
            repeated=acb(0)
            for k,w in prime_power_atoms(X,floor_certified(X*G)):
                value=phase(arb(k)/X)
                mass+=k*w
                total+=k*w*value
                repeated+=k*w*value**2
            mu=total/mass
            print(X,'prime modulus',abs(mu).str(14),'independent two-frame real',(mu**2).real.str(14),
                  'repeated mark real',(repeated/mass).real.str(14),'real covariance',(repeated/mass-mu**2).real.str(14))
            for J in (2,7):
                assert ((mu**J-mean**J)-(mu-mean)*sum(mu**j*mean**(J-1-j) for j in range(J))).contains(0)
                print('fixed-depth complex discrepancy',X,J,abs(mu**J-mean**J).str(14))

def verify_phase_origin(designs):
    """Compare a shared Z phase with independent origins for the two triples."""
    from flint import fmpz_mat

    def weight(i):
        return bin(i).count('1')

    forward,reverse = designs[-1]
    delta = forward - reverse
    scale = 262144
    common = [weight(i) for i in range(64)]
    triples = [(weight(i>>3),weight(i&7)) for i in range(64)]
    for groups,rank,linear in ((common,26,{32:2,16:4}),(triples,50,{16:2,8:12})):
        def project(m):
            return fmpz_mat([[m[i,j] if groups[i] == groups[j] else 0 for j in range(64)] for i in range(64)])
        A,B = project(forward),project(reverse)
        assert A.rank() == B.rank() == (A+B).rank() == rank
        factors = (project(delta)/256).charpoly().factor()[1]
        nonzero = {tuple(map(int,poly.coeffs())):n for poly,n in factors if int(poly[0])}
        expected = {(-128,0,1):2}
        for val,n in linear.items():
            expected.update({(-val,1):n,(val,1):n})
        assert nonzero == expected
        print('uniform phase sectors',rank,'accuracy 9/16+sqrt(2)/128')
    a,b = int('110000',2),int('000110',2)
    assert common[a] == common[b] == 2 and triples[a] == (2,0) and triples[b] == (0,2)
    assert Fraction(int(forward[a,b]),scale) == Fraction(1,64)
    assert Fraction(int(reverse[a,b]),scale) == Fraction(1,128)
    for matrix,hit in ((forward,Fraction(1,32)),(reverse,Fraction(1,64))):
        assert all(Fraction(int(matrix[i,j]),scale) == hit/2 for i in (a,b) for j in (a,b))
    print('two-word hit probabilities forward/reverse 1/32, 1/64; conditional plus (1+Re(s^4))/2')
    z,v = Fraction(3,5),Fraction(4,5)
    assert (2*z*z-1)**2 == Fraction(49,625)
    assert 1-8*(z*v)**2 == 2*(2*z*z-1)**2-1 == Fraction(-527,625)
    print('paired simultaneous reference contrast coefficient',2*Fraction(1,128)*Fraction(1,64))
    mean_imag = certify_quadrature()
    with ctx.workprec(144):
        from flint import acb
        G = (arb(16385)/16384)**4096
        def real_response(g):
            return (1-8*(2*g*(g*g-1)/(1+g*g)**2)**2)/64
        real_flat = acb.integral(lambda g,analytic: real_response(g),1,G).real/(G-1)
        for X in (4096,65536):
            mass,real_total,imag_total = arb(0),arb(0),arb(0)
            for k,w in prime_power_atoms(X,floor_certified(X*G)):
                g = arb(k)/X
                mass += k*w
                real_total += k*w*real_response(g)
                imag_total += k*w*signed_quadrature(g)/64
            print('relative-phase contrast',X,'real prime/flat',(real_total/mass).str(16),real_flat.str(16),
                  'imaginary prime/flat',(imag_total/mass).str(16),(mean_imag/64).str(16))


def verify_dephased_observer(designs, spectral_blocks):
    """Apply local Z dephasing and verify fixed joint decisions on each visibility interval."""
    from flint import fmpz_mat
    from itertools import product

    def trace(matrix):
        return sum(int(matrix[i,i]) for i in range(64))

    scale = 262144
    shell_weights = ((0,0,0),(0,10,5),(0,0,5),(2,26,24))
    for (forward,reverse),expected in zip(designs,shell_weights):
        delta = forward - reverse
        support = {i for i in range(64) if forward[i,i] != 0}
        assert support == {i for i in range(64) if reverse[i,i] != 0}
        assert len(support) == (56 if expected[0] else 64)
        shells = [fmpz_mat([[int(delta[i,j]) if bin(i^j).count('1') == distance else 0
                             for j in range(64)] for i in range(64)]) for distance in (0,2,4)]
        assert sum(shells,0*delta) == delta
        norms = [Fraction(1024*trace(m*m),scale**2) for m in shells]
        assert tuple(norms) == expected
    # The last design reuses the whole word. Its three Hamming shells commute.
    A,B,C = (matrix/2048 for matrix in shells)
    assert A*B == B*A and A*C == C*A and B*C == C*B
    x_blocks,y_blocks,z_blocks = map(spectral_blocks,(A,B,C))
    joint = {}
    for (a,(P,p)),(b,(Q,q)) in product(x_blocks.items(),y_blocks.items()):
        PQ = P*Q
        for c,(R,r) in z_blocks.items():
            multiplicity = Fraction(trace(PQ*R),p*q*r)
            assert multiplicity.denominator == 1 and multiplicity >= 0
            if multiplicity:
                joint[a,b,c] = int(multiplicity)
    assert sum(joint.values()) == 64 and joint[0,0,0] == 24
    totals = [[0,0,0],[0,0,0]]
    crossers = {(1,-6,5),(1,-4,-5)}
    for key,k in joint.items():
        if next((x for x in key if x),0) <= 0:
            continue
        a,b,c = key
        assert joint[-a,-b,-c] == k
        if key in crossers:
            assert k == 1
        else:
            endpoints = [a,a+b+c]
            if c>0 and 0<Fraction(-b,2*c)<1:
                endpoints.append(Fraction(4*a*c-b*b,4*c))
            assert min(endpoints)>=0
        for j,coefficient in enumerate(key):
            totals[0][j] += k*coefficient
            totals[1][j] += (-1 if key in crossers else 1)*k*coefficient
    assert totals == [[16,16,0],[12,36,0]]
    print('whole gate accuracy in squared visibility u: (9+u)/16, (35+9u)/64; threshold 1/5')
    with ctx.workprec(144):
        from flint import acb
        G = (arb(16385)/16384)**4096
        assert G.log().tanh() < arb(1)/4
        def score(g):
            t = 2*g*(g*g-1)/(1+g*g)**2
            return (9+t*t)/16
        flat = acb.integral(lambda g,analytic: score(g),1,G).real/(G-1)
        for X in (4096,65536):
            mass = arb(0)
            total = arb(0)
            for k,w in prime_power_atoms(X,floor_certified(X*G)):
                mass += k*w
                total += k*w*score(arb(k)/X)
            print('dephased shared gate accuracy',X,(total/mass).str(18),flat.str(18))


def verify_split_rotors():
    """Distinguish traversal orders for four allocations of a bilateral gate."""
    from collections import Counter, defaultdict
    from flint import fmpz_mat
    from math import prod

    scale = 262144
    identity = fmpz_mat([[int(i == j) for j in range(64)] for i in range(64)])
    def trace(matrix):
        return sum(int(matrix[j, j]) for j in range(64))

    def spectral_blocks(state, *, positive=False):
        factors = state.charpoly().factor()[1]
        assert all(poly.degree() == 1 and poly[1] == 1 for poly, _ in factors)
        values = [-int(poly[0]) for poly, _ in factors]
        if positive:
            assert min(values) >= 0
        blocks = {}
        for value in values:
            numerator = identity
            denominator = 1
            for other in values:
                if other != value:
                    numerator = numerator * (state - other*identity)
                    denominator *= value - other
            assert state*numerator == value*numerator
            blocks[value] = numerator, denominator
        return blocks

    def three_slot_terms(rays):
        terms = {}
        for enabled in product((0, 1), repeat=3):
            key = tuple(axis*use for (axis, sign), use in zip(rays, enabled))
            terms[key] = prod(sign for (_, sign), use in zip(rays, enabled) if use)
        return terms

    words = []
    for word in product(range(4), repeat=3):
        left = tuple(digit//2 for digit in word)
        right = tuple(digit%2 for digit in word)
        a, b, c = octant_native_three_slots(hamilton, word)
        words.append((left, right, three_slot_terms((a,b,c)), three_slot_terms((a,c,b))))

    designs = (('none', False, False), ('L', True, False),
               ('R', False, True), ('LR', True, True))
    expected = ((Fraction(1,2),0), (Fraction(85,128),Fraction(1,8)),
                (Fraction(39,64),0), (Fraction(11,16),Fraction(1,4)))
    differences = []
    designs_and_densities = []
    for (name, use_left, use_right), target in zip(designs, expected):
        groups = defaultdict(lambda: (Counter(), Counter()))
        for left, right, forward, reverse in words:
            key = (left if use_left else None, right if use_right else None)
            groups[key][0].update(forward)
            groups[key][1].update(reverse)
        states = []
        for traversal in (0,1):
            paired = Counter()
            for factors in groups.values():
                terms = factors[traversal]
                for first, a in terms.items():
                    for second, b in terms.items():
                        paired[first+second] += len(groups)*a*b
            matrix = octant_dense_paulis(paired)
            assert matrix == matrix.transpose() and trace(matrix) == scale
            for i,j in product(range(8),repeat=2):
                target_entry = scale//8 if i == j else 0
                assert sum(matrix[8*i+k,8*j+k] for k in range(8)) == target_entry
                assert sum(matrix[8*k+i,8*k+j] for k in range(8)) == target_entry
            states.append(matrix)
        forward, reverse = states
        designs_and_densities.append((forward,reverse))
        assert forward*reverse == reverse*forward
        forward_blocks, reverse_blocks = (spectral_blocks(m,positive=True) for m in states)
        dimension = norm = unambiguous_mass = 0
        for x,(u,du) in forward_blocks.items():
            for y,(v,dv) in reverse_blocks.items():
                multiplicity = Fraction(trace(u*v),du*dv)
                assert multiplicity >= 0 and multiplicity.denominator == 1
                dimension += multiplicity
                norm += multiplicity*abs(x-y)
                if x*y == 0:
                    unambiguous_mass += multiplicity*(x+y)
        accuracy = Fraction(1,2) + norm/(4*scale)
        success = unambiguous_mass/(2*scale)
        assert dimension == 64 and (accuracy,success) == target
        print('shared rotor',name,'optimal accuracy',accuracy,'zero-error conclusive',success)
        purity = Fraction(trace(forward*forward), scale**2)
        distance = Fraction(trace((forward-reverse)*(forward-reverse)),scale**2)
        assert trace(forward*forward) == trace(reverse*reverse)
        print('joint purity and squared traversal distance',name,purity,distance)
        differences.append(forward-reverse)
    delta_l,delta_r = differences[1:3]
    assert (delta_l*delta_r - delta_r*delta_l).rank() == 40
    with ctx.workprec(144):
        norm = arb(0)
        for factor,multiplicity in (delta_l+delta_r).charpoly().factor()[1]:
            for root,order in factor.complex_roots():
                assert root.imag.contains(0)
                norm += abs(root.real)*order*multiplicity
        hidden = arb(1)/2 + norm/(8*scale)
        assert arb('0.586041313594800464') < hidden < arb('0.586041313594800466')
        print('unreported fair choice of L or R',hidden.str(18))
    calibrate_split_rotors()
    verify_dephased_observer(designs_and_densities, spectral_blocks)
    verify_phase_origin(designs_and_densities)
    certify_handoff()
    verify_prime_fusion()
    verify_program_rates()
    verify_program_counters()
    verify_exposure()
    check_conditional_counts()
    verify_clock_prime()
    verify_path_exposure()
    verify_corrected_prime()
    verify_purity_gates()
    verify_prime_port()
    verify_two_cuts()
    verify_prime_cut()
    verify_axis_height()
    verify_two_cycle_power()
    verify_binomial_exposure()
    verify_native_cycles()
    verify_native_cycle_prime()
    verify_crt_window()
    verify_rational_clock_refinements()
    verify_clock_elliptic_curve()
    verify_octarcon_purity_settings()
    verify_octarcon_five_rational_bases()
    octant_settings = verify_octarcon_native_returns(hamilton)
    verify_octarcon_directed_phase(octant_settings)
    verify_octarcon_unresolved_purity()
    verify_octarcon_prime_heights()
    verify_octarcon_preserved_hopf(hamilton)
    verify_octarcon_native_prime(prime_power_atoms, floor_certified)
    verify_octarcon_positive_loss(prime_power_atoms, floor_certified)
    verify_octarcon_quaternion_frame(hamilton)
    verify_frame_coherence()
    verify_frame_phase_scores()
    verify_one_copy_aperture()
    verify_quaternion_prime_bracket(prime_power_atoms, floor_certified)
    verify_octant_dephasing()
    verify_octant_orientation()
    verify_octant_label_collisions(prime_power_atoms, floor_certified)
    verify_rational_clock_prime_window(prime_power_atoms, floor_certified)
    verify_matched_prime()
    verify_stationary_clock()
    verify_optimal_stationary()
    verify_stationary_clock_prime()
    verify_reflection_prime()
    verify_octant_source()
    verify_hidden_prime()
    certify_acceptance_kernel()


def verify_native_compass():
    """Resolve the two-triple native spectrum and both calibrated prime readouts."""
    from flint import acb
    certify_two_native(hamilton)
    tetrahedral_test()
    mean=certify_program_window()
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        def f(g):
            return 2*g*(g*g-1)/(1+g*g)**2
        sq_mean=acb.integral(lambda g,analytic:f(g)**2,1,G).real/(G-1)
        for X in (4096,5000,65536):
            m=arb(0);one=arb(0);two=arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*G)):
                term=n*w
                x=f(arb(n)/X)
                m+=term
                one+=term*x
                two+=term*x*x
            print('scale',X,'program prime',((1+one/m)/6).str(15),'flat',((1+mean)/6).str(15),
                  'tetra Bell prime',(1-3*two/m).str(15),'flat',(1-3*sq_mean).str(15))


def verify_calibrated_octant_window():
    """Check the signed-volume window, its arithmetic counts, and two retry caps."""
    mean=certify_axis_volume()
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        for X in (4096,5000,65536,1048576):
            mass=arb(0)
            total=arb(0)
            for n,w in prime_power_atoms(X,floor_certified(X*G)):
                g=arb(n)/X
                mass+=n*w
                total+=n*w*axis_volume(g)
            print('scale',X,'prime ordered imaginary',(total/mass/4).str(18),
                  'smooth ordered imaginary',(mean/4).str(18),'difference',((total/mass-mean)/4).str(12),flush=True)

    assert 4096*9**15<=16**15 and 4096*9**14>16**14


def verify_octant_orientation_bit():
    """Certify the best binary gate record using swap-antisymmetric columns."""
    from collections import defaultdict

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    axis_i = (0,1,0,0)
    triangle = ((1,0,0,0),(1,1,1,1),(1,-1,-1,-1))
    def hopf(q):
        value = hamilton(hamilton(q,axis_i),(q[0],-q[1],-q[2],-q[3]))
        norm = dot(q,q)
        assert all(x%norm == 0 for x in value)
        return tuple(x//norm for x in value[1:])

    def columns(rays):
        # Integer coefficients of 8 times the forward/reverse density difference,
        # applied to |first> times the unnormalized antisymmetric qubit pair.
        a,b,c = [(1,*ray) for ray in rays]
        column = [0]*32
        for key in product(range(4),repeat=3):
            i,j,k = key
            coefficient = a[i]*(b[j]*c[k]-c[j]*b[k])
            if coefficient == 0:
                continue
            phase = key.count(2)%4
            for first,last in product((0,1),(1,2)):
                source = 4*first+last
                target = source
                sign = 1 if last==1 else -1
                for pos,pauli in enumerate(key):
                    bit = 1<<(2-pos)
                    if pauli in (1,2):
                        target ^= bit
                    if pauli in (2,3) and source&bit:
                        sign = -sign
                column[16*first+2*target+phase%2] += sign*coefficient*(1 if phase<2 else -1)
        return tuple(column)

    best_addresses = {2,4,5,6,7,8,10,11,12,17,19,21,22,23,26,28,
                      29,30,32,33,38,39,40,41,43,48,51,52,55,56,58,60}
    groups = defaultdict(list)
    diag_signs = []
    witness = [0]*32
    for address, word in enumerate(product(range(4),repeat=3)):
        left = (1,*(2*(k//2)-1 for k in word))
        right = (1,*(1-2*(k%2) for k in word))
        rays = [hopf(hamilton(hamilton(left,q),right)) for q in triangle]
        diagonal = rays[1][2]-rays[2][2]
        diag_signs.append(diagonal)
        block = columns(rays)
        groups[block].append(address)
        if address in best_addresses:
            witness = [a+b for a,b in zip(witness,block)]
    a,b = witness[:16],witness[16:]
    assert dot(a,a)==dot(b,b)==5120 and dot(a,b)==0
    assert sum(a[k]*b[k+1]-a[k+1]*b[k] for k in range(0,16,2))==0


    # Each diagonal difference is sign * (IZI-IIZ)/8 in this three-qubit basis.
    assert [diag_signs.count(k) for k in (-1,0,1)] == [24,16,24]
    diag_weight = sum(diag_signs[k] for k in best_addresses)
    assert diag_weight == 24
    populations = [0]*32
    for first in (0,1):
        for pair in (1,2):
            populations[16*first+2*(4*first+pair)] = 2*diag_weight
    coherence = [x-y for x,y in zip(witness,populations)]
    # Real and imaginary parts alternate. Check the constant and quadratic
    # Gram coefficients and that all mixed terms vanish for every real t.
    def inner(left,right):
        real = dot(left,right)
        imag = sum(left[k]*right[k+1]-left[k+1]*right[k] for k in range(0,16,2))
        return real,imag
    for j,k in product(range(2),repeat=2):
        pj,pk = populations[16*j:16*j+16],populations[16*k:16*k+16]
        cj,ck = coherence[16*j:16*j+16],coherence[16*k:16*k+16]
        assert inner(pj,pk) == ((4608 if j==k else 0),0)
        assert inner(cj,ck) == ((512 if j==k else 0),0)
        assert all(x+y==0 for x,y in zip(inner(pj,ck),inner(cj,pk)))
    print('eight-slot pinching: population classes 24 16 24; attaining Gram 4608 + 512 t^2')

    rows = [tuple(len(addresses)*x for x in block) for block,addresses in groups.items()]
    rows.sort(key=lambda row:-dot(row,row))
    assert len(rows)==24 and all(sum(c)==0 for c in zip(*rows))
    gram = [[dot(a,b) for b in rows] for a in rows]
    diagonal = sum(gram[i][i] for i in range(24))
    threshold = (4*10240-diagonal)//2
    rest = [sum(abs(gram[i][j]) for i in range(k,24) for j in range(i+1,24)) for k in range(25)]
    def certify(k,assigned,bias):
        if assigned+sum(map(abs,bias))+rest[k] <= threshold:
            return 1
        assert k<24, 'a feasible address partition exceeds the claimed bound'
        closed = 0
        for sign in ((1,) if k==0 else (-1,1)):
            tail = [x+sign*gram[k][j] for j,x in enumerate(bias[1:],start=k+1)]
            closed += certify(k+1,assigned+sign*bias[0],tail)
        return closed
    leaves = certify(0,0,[0]*24)
    print('one-bit octant orientation, closed branches',leaves,'trace upper bound',10240,
          'attained Gram eigenvalues',5120,5120)


def verify_hidden_arc_readout():
    """Verify the identical direction laws and their relational singlet probabilities."""
    from collections import Counter
    endpoints = ((1,0,0,0),(1,1,0,0),(0,1,0,0))
    probes = [Counter() for q in endpoints]
    for word in product(range(4), repeat=3):
        left = (1, *(2*(k//2)-1 for k in word))
        right = (1, *(1-2*(k%2) for k in word))
        images = []
        for counts,q in zip(probes,endpoints):
            v = hamilton(hamilton(left,q),right)
            norm = sum(x*x for x in v)
            h = hamilton(hamilton(v,(0,1,0,0)),(v[0],-v[1],-v[2],-v[3]))
            unit = tuple(Fraction(x,norm) for x in h[1:])
            counts[unit] += 1
            images.append(unit)
        def singlet(i,j):
            return (1-sum(x*y for x,y in zip(images[i],images[j])))/4
        assert (singlet(0,0),singlet(0,1),singlet(1,2),singlet(0,2)) == (
            0,Fraction(1,4),Fraction(1,4),Fraction(1,2))
    assert probes[0] == probes[1] == probes[2]
    print('hidden arc: equal laws on',len(probes[0]),'directions; paired singlet probabilities 0 1/4 1/4 1/2')
    aperture = (arb(16385)/16384)**4096
    marks = sorted({Fraction(a,b) for b in range(1,17) for a in range(b,floor_certified(aperture*b)+1)})
    def parameter(g):
        return (2*g*(g*g-1)/(1+g*g)**2)**2
    def eigenvalues(t):
        return ((5-2*t)/16,Fraction(1,4),(1+2*t)/8,(1+2*t)/8,(3-6*t)/16)
    def as_ball(q):
        return arb(q.numerator)/q.denominator
    gap, a, b = min((parameter(y)-parameter(x), x, y) for x,y in zip(marks, marks[1:])
                    if (x.numerator*x.denominator-y.numerator*y.denominator)%2)
    assert (a,b) == (Fraction(13,11), Fraction(19,16))
    first,second = eigenvalues(parameter(a)),eigenvalues(parameter(b))
    loss = sum((as_ball(x).sqrt()-as_ball(y).sqrt())**2 for x,y in zip(first,second))/2
    lower = ((arb(19)/100).log()/(2*(-loss).log1p())).ceil().unique_fmpz()
    upper = (8*arb(40).log()/as_ball(gap)**2).ceil().unique_fmpz()
    assert (lower,upper) == (1700308,13536668)
    print('four-copy hidden blocks at height 16',a,b,'necessary',lower,'sufficient',upper)
    # The three cells share a single gate. Trace the cyclic Bargmann invariant
    # using the scalar products and scalar triple product of the Hopf vectors.
    for a,b in ((1,1),(17,15),(9,8)):
        pairs = Counter()
        for word in product(range(4),repeat=3):
            left = (1,*(2*(k//2)-1 for k in word))
            right = (1,*(1-2*(k%2) for k in word))
            vectors = []
            for source in ((1,0,0,0),(1,1,1,1),(a,-b,a,b)):
                q = hamilton(hamilton(left,source),right)
                imaginary = hamilton(hamilton(q,(0,1,0,0)),(q[0],-q[1],-q[2],-q[3]))
                vectors.append(tuple(Fraction(x,sum(y*y for y in q)) for x in imaginary[1:]))
            x,y,z = vectors
            pair_sum = sum(x[i]*y[i]+y[i]*z[i]+z[i]*x[i] for i in range(3))
            volume = sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-y[(i+2)%3]*z[(i+1)%3]) for i in range(3))
            pairs[((1+pair_sum)/4,volume/4)] += 1
        real = Fraction(a*a,2*(a*a+b*b))
        imag = Fraction(a*b,2*(a*a+b*b))
        assert pairs == {(real,imag):32,(real,-imag):32}


def verify_transverse_window():
    """Compare a terminal Hopf read, a finite mark grid and two adjacent sources."""
    from collections import Counter

    def dot(a, b):
        return sum(x*y for x, y in zip(a,b))

    def hopf(q, axis):
        norm = dot(q,q)
        conjugate = (q[0], -q[1], -q[2], -q[3])
        return tuple(Fraction(x,norm) for x in hamilton(hamilton(q,axis),conjugate))

    axis_i, axis_j = (0,1,0,0), (0,0,1,0)
    gates = Counter(hopf((1,*s), axis_i) for s in product((-1,1), repeat=3))
    assert len(gates) == 4 and all(u[1] == 0 and count == 2 for u,count in gates.items())
    for a,b in ((1,1),(17,15),(9,8)):
        q = (a,-b,a,b)
        denom = a*a+b*b
        assert hopf(q,axis_i) == (0,0,0,-1)
        assert hopf(q,axis_j) == (0,Fraction(-2*a*b,denom),Fraction(a*a-b*b,denom),0)

    # Use the same hidden rotation in both preparations of each trial.
    words = list(product(range(4), repeat=3))
    def z_after_gate(ray,word):
        left = (1,*(2*(digit//2)-1 for digit in word))
        right = (1,*(1-2*(digit%2) for digit in word))
        return hopf(hamilton(hamilton(left,ray),right),axis_i)[3]

    reference = (1,-1,1,1)
    signs = [z_after_gate(reference,word) for word in words]
    for a,b in ((1,1),(17,15),(9,8)):
        q = (a,-b,a,b)
        correlation = sum(sign*z_after_gate(q,word) for sign,word in zip(signs,words))/64
        assert correlation == Fraction(a*b,a*a+b*b)

    aperture = (arb(16385)/16384)**4096
    x = 4096
    means = []
    shared = None
    for scale in (x,x+1):
        atoms = {n:n*w for n,w in prime_power_atoms(scale, floor_certified(scale*aperture))}
        if shared is None:
            shared = set(atoms)
        assert set(atoms) == shared and len(atoms) == 136 and all(n%2 for n in atoms)
        z_sum, v_sum = arb(0), arb(0)
        for n, weight in atoms.items():
            g = arb(n)/scale
            z_sum += weight*2*g/(1+g*g)
            v_sum += weight*(g*g-1)/(1+g*g)
        mass = sum(atoms.values())
        means.append((z_sum/mass, v_sum/mass))

    def lift(r):
        return (*r,(1-dot(r,r)).sqrt())

    delta = tuple(a-b for a,b in zip(*means))
    lifted_delta = tuple(a-b for a,b in zip(*(lift(r) for r in means)))
    fidelity = 1-dot(lifted_delta,lifted_delta)/4
    required = ((arb(19)/100).log()/fidelity.log()).ceil().unique_fmpz()
    sufficient = (8*arb(20).log()/delta[1]**2).ceil().unique_fmpz()
    assert (required,sufficient) == (114481764,419949536)
    print('adjacent prime windows, identical odd atoms',len(shared),'necessary joint copies',required,
          'sufficient native copies',sufficient)

    marks = sorted({Fraction(a,b) for b in range(1,17)
                    for a in range(b,floor_certified(aperture*b)+1)})
    def parity(mark):
        return (mark.numerator*mark.denominator)%2
    def gap(first,second):
        a,b = first.numerator,first.denominator
        c,d = second.numerator,second.denominator
        return Fraction((a*d-b*c)**2,(a*a+b*b)*(c*c+d*d))
    separation, first, second = min((gap(a,b),a,b) for a,b in zip(marks,marks[1:])
                                    if parity(a) != parity(b))
    assert (len(marks),first,second,separation) == (23,Fraction(19,15),Fraction(14,11),Fraction(1,185762))
    log_k = (1-arb(separation.numerator)/separation.denominator).log()
    needed = ((arb(19)/100).log()/log_k).ceil().unique_fmpz()
    enough = (2*(arb(1)/40).log()/log_k).ceil().unique_fmpz()
    assert (needed,enough) == (308500,1370504)
    print('height 16 hardest opposite flags',first,second,'necessary joint',needed,'sufficient eight-slot',enough)


def verify_native_endpoint_orbit():
    """Close the two projective endpoints under the 64 bilateral rotor gates."""
    from collections import Counter
    from math import gcd

    endpoints = ((1, 0, 0, 0), (0, 1, 0, 0))
    rows = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    gates = [((1, *(2*(d//2)-1 for d in word)), (1, *(1-2*(d%2) for d in word)))
             for word in product(range(4), repeat=3)]

    # Clearing the half-integral denominator gives a linear form mod 2 on each row.
    axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    integer_gate_count = 0
    for left, conjugate_right in gates:
        columns = [hamilton(hamilton(left, q), conjugate_right) for q in axes]
        residues = {abs(x)%4 for column in columns for x in column}
        if residues == {0}:
            assert all(sum(abs(x) for x in column) == 4 for column in columns)
            assert len({tuple(abs(x) for x in column) for column in columns}) == 4
            integer_gate_count += 1
        else:
            assert residues == {2}
            assert all(abs(x) == 2 for column in columns for x in column)
    assert integer_gate_count == 32

    # The last digit selects the signs of the left and conjugated right z entries.
    left, conjugate_right = (1, -1, -1, -1), (1, 1, 1, -1)
    def numerator(q):
        return hamilton(hamilton(left, q), conjugate_right)

    for a, b in ((1, 1), (17, 15), (9, 8), (11, 12)):
        first = numerator((a, -b, a, b))
        raw = tuple(x//4 for x in first)
        assert first == (0, 4*(a-b), 0, -4*(a+b))
        primitive = tuple(x//gcd(*raw) for x in raw)
        assert all(x%4 == 0 for x in numerator(raw))
        reject = any(x%4 != 0 for x in numerator(primitive))
        assert reject == (a%2 == b%2 == 1)
    assert Fraction((17*9+15*8)**2, (17**2+15**2)*(9**2+8**2)) == Fraction(74529, 74530)

    def projective(q):
        divisor = gcd(*q)
        if next(value for value in q if value) < 0:
            divisor = -divisor
        return tuple(value//divisor for value in q)

    def rotate(pair, left, conjugate_right):
        return tuple(projective(hamilton(hamilton(left, q), conjugate_right)) for q in pair)

    def probabilities(q):
        norm = sum(x*x for x in q)
        return [Fraction(sum(a*b for a, b in zip(row, q))**2, 8*norm) for row in rows]

    def common_mass(pair):
        a, b = map(probabilities, pair)
        assert all(x == y or x*y == 0 for x, y in zip(a, b))
        return sum(min(x, y) for x, y in zip(a, b))

    orbit = {endpoints}
    unexplored = [endpoints]
    while unexplored:
        pair = unexplored.pop()
        for gate in gates:
            image = rotate(pair, *gate)
            if image not in orbit:
                orbit.add(image)
                unexplored.append(image)
    half = Fraction(1, 2)
    first = Counter(common_mass(rotate(endpoints, *gate)) for gate in gates)
    closed = Counter(common_mass(pair) for pair in orbit)
    assert first == {1: 32, half: 32}
    assert closed == {1: 12, half: 24}
    print('octant endpoint single gates by common mass 1 and 1/2', first[1], first[half],
          'closed orbit by common mass', closed[1], closed[half])


def verify_signed_preparation_budget(delta_z, delta_v):
    """Certify the necessary and sufficient balanced sign counts at this aperture."""
    means = (delta_z/2, delta_v/2)
    distance_squared = sum(m*m for m in means)
    affinity = arb(1)
    for m in means:
        affinity *= ((1+m).sqrt()+(1-m).sqrt())/2
    necessary = ((arb(19)/100).log()/(2*affinity.log())).ceil().unique_fmpz()
    sufficient = (16*arb(80).log()/distance_squared).ceil().unique_fmpz()
    assert necessary is not None and sufficient is not None and 0 < necessary <= sufficient
    print('two native signs, samples per axis: necessary', necessary, 'sufficient', sufficient,
          'total sufficient preparations', 2*sufficient)


def verify_dephased_arc_readout():
    """Read both half legs and the doubled endpoint in the sign-slot basis."""
    rows = [(1, a, b, c) for a, b, c in product((-1, 1), repeat=3)]
    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))
    def slot_fidelity(a, b):
        overlap = sum(abs(dot(row, a)*dot(row, b)) for row in rows)
        return Fraction(overlap**2, 64*dot(a,a)*dot(b,b))
    q, m, r = (1,0,0,0), (1,1,0,0), (0,1,0,0)
    scores = [slot_fidelity(i,j) for i,j in ((q,m),(m,r),(q,r))]
    assert scores == [Fraction(1,2), Fraction(1,2), 1]
    print('dephased doubling, slot leg and endpoint fidelities', *scores)
    for g in (Fraction(1), Fraction(9,8), Fraction(5,4), Fraction(2)):
        ray = (g,-1,g,1)
        slot = [dot(row,ray)**2/(8*dot(ray,ray)) for row in rows]
        z, v = 2*g/(1+g*g), (g*g-1)/(1+g*g)
        assert sorted(slot) == sorted([0,0,(1+v)/8,(1+v)/8,(1-v)/8,(1-v)/8,(1+z)/4,(1-z)/4])
        assert sum(p*p for p in slot) == (3+v*v+2*z*z)/16


def verify_four_copy_mellin():
    from flint import acb
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        L=G.log()
        def score(g):
            return (2*g*(g*g-1)/(1+g*g)**2)**2
        def slope(t):
            v=t.tanh()
            return 2*v*(1-2*v*v)*(1-v*v)
        mean=acb.integral(lambda g,analytic:score(g),1,G).real/(G-1)
        A,B=-mean,score(G)-mean
        delta=G.sqrt()*B-abs(A)
        assert 0<L<arb(1)/4 and L.tanh()<arb(1)/4 and delta>0
        T=int((2*G*slope(L)/delta).ceil().unique_fmpz())+1
        lip=G*L*(abs(B)+score(G))
        def value(s):
            return (s*L).exp()*B-A-acb.integral(lambda t,analytic:(s*t).exp()*slope(t),0,L)
        def cover(x0,x1,y0,y1,depth=0):
            x=(x0+x1)/2
            y=(y0+y1)/2
            radius=(arb(x1-x0)**2+arb(y1-y0)**2).sqrt()/2
            lower=abs(value(acb(x,y)))-lip*radius
            if lower>0:
                return (1,lower.lower(),depth)
            assert depth<22,(x0,x1,y0,y1)
            if x1-x0>y1-y0:
                first,second=cover(x0,x,y0,y1,depth+1),cover(x,x1,y0,y1,depth+1)
            else:
                first,second=cover(x0,x1,y0,y,depth+1),cover(x0,x1,y,y1,depth+1)
            return first[0]+second[0],min(first[1],second[1]),max(first[2],second[2])
        boxes=[cover(.5,1.,float(y),float(min(y+2,T))) for y in range(12,T,2)]
        print('mean',mean.str(14),'positive endpoint gap',delta.str(14),'high cutoff',T,'Lipschitz',lip.str(10))
        print('middle rectangles',sum(e[0] for e in boxes),'minimum lower',min(e[1] for e in boxes).str(14),'max depth',max(e[2] for e in boxes))


def certify_single_native_port():
    """Exclude every off-line zero of each sensor multiplier on the closed half strip."""
    from flint import acb
    with ctx.workprec(144):
        G=(arb(16385)/16384)**4096
        L=G.log()
        W=G-1
        for tag,mean,a,b in [('z',((1+G**2)/2).log()/W,1,2*G/(1+G*G)),
                              ('v',1-2*(W/(G+1)).atan()/W,0,(G*G-1)/(G*G+1))]:
            A,B=a-mean,b-mean
            delta=G.sqrt()*abs(B)-abs(A)
            assert delta>0
            T=int((2*G/delta).ceil().unique_fmpz())+1
            slope=G*L*abs(B)+G*L**2/2
            def response(s):
                def diff(t,analytic):
                    z,v=1/t.cosh(),t.tanh()
                    return (s*t).exp()*(-z*v if tag=='z' else z*z)
                return (s*L).exp()*B-A-acb.integral(diff,0,L)
            def check(a,b,c,d,level=0):
                mid,ht=(a+b)/2,(c+d)/2
                radius=(arb(b-a)**2+arb(d-c)**2).sqrt()/2
                lower=abs(response(acb(mid,ht)))-slope*radius
                if lower>0:
                    return 1,lower.lower(),level
                if level>=26: raise ValueError((tag,a,b,c,d))
                if b-a>d-c:
                    left,right=check(a,mid,c,d,level+1),check(mid,b,c,d,level+1)
                else:
                    left,right=check(a,b,c,ht,level+1),check(a,b,ht,d,level+1)
                return left[0]+right[0],min(left[1],right[1]),max(left[2],right[2])
            stats=[check(0.5,1.0,float(start),float(min(T,start+2))) for start in range(12,T,2)]
            print(tag,'gap',delta.str(10),'high cutoff',T,'leaves',sum(v[0] for v in stats),
                  'min lower',min(v[1] for v in stats).str(10),'max depth',max(v[2] for v in stats),flush=True)


def verify_integer_clock_signs():
    """Clear prime valuation denominators and certify both clock readings by rational bounds."""
    from fractions import Fraction as F
    from math import lcm


    def floor_scaled(value, grid):
        return value.numerator*grid//value.denominator


    def enclose(value, grid):
        a=floor_scaled(value,grid)
        return F(a,grid),F(-floor_scaled(-value,grid),grid)


    def aperture(grid):
        lo=hi=F(16385,16384)
        for _ in range(12):
            lo=enclose(lo*lo,grid)[0]
            hi=enclose(hi*hi,grid)[1]
        return lo,hi


    def log_small(q, terms=22):
        t=(q-1)/(q+1)
        assert 0<=t<=F(1,3)
        lo=2*sum((t**(2*i+1)/(2*i+1) for i in range(terms)), F(0))
        return lo, lo+2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


    def angle(q,terms=9):
        lo=sum(((-1)**i*q**(2*i+1)/(2*i+1) for i in range(terms)),F(0))
        other=lo+(-1)**terms*q**(2*terms+1)/(2*terms+1)
        return min(lo,other),max(lo,other)


    def smooth(g):
        l,h=log_small((1+g*g)/2)
        a,b=angle((g-1)/(g+1))
        return ((l/(g-1),h/(g-1)),(1-2*b/(g-1),1-2*a/(g-1)))


    def atoms(x,upper):
        sieve=bytearray([1])*(upper+1)
        for p in range(2,upper+1):
            if not sieve[p]:
                continue
            sieve[p*p:upper+1:p]=bytes(len(range(p*p,upper+1,p)))
            power=p
            while power<=upper:
                if power>x:yield p,power
                power*=p


    def log_interval(p):
        base=p.bit_length()-1
        u,v=log_small(F(p,1<<base))
        return enclose(base*log2[0]+u,grid)[0],enclose(base*log2[1]+v,grid)[1]


    def row_evidence(values,anchor):
        coeff={p:sum((c-anchor for c in vals),F(0)) for p,vals in values.items()}
        common=lcm(*(q.denominator for q in coeff.values()))
        exps={p:int(q*common) for p,q in coeff.items() if q}
        lo,hi=0,0
        for p,e in exps.items():
            left,right=logs[p]
            lnum,rnum=int(left*grid),int(right*grid)
            lo+=min(e*lnum,e*rnum)
            hi+=max(e*lnum,e*rnum)
        lo,hi=F(lo,grid*common),F(hi,grid*common)
        sign=1 if lo>0 else -1 if hi<0 else 0
        return sign,lo,hi,common.bit_length(),max(abs(e).bit_length() for e in exps.values())

    grid=1<<48
    x=4096
    g0,g1=aperture(grid)
    top0,top1=floor_scaled(x*g0,1),floor_scaled(x*g1,1)
    assert top0==top1
    log2=log_small(F(2))
    values=[{},{}]
    count=0
    for p,n in atoms(x,top0):
        count+=1
        for byprime,t in zip(values,(F(2*n*x,n*n+x*x),F(n*n-x*x,n*n+x*x))):
            byprime.setdefault(p,[]).append(t)
    logs={p:log_interval(p) for p in values[0]}
    # Compare the fourth-moment prime average to the smooth one across a rational separator.
    def four_score(g):
        return (2*g*(g*g-1)/(1+g*g)**2)**2

    separator = F(207,10000)
    coordinates = {}
    for prime, mark in atoms(x,top0):
        coordinates.setdefault(prime,[]).append(four_score(F(mark,x)))
    witness = row_evidence(coordinates, separator)
    assert witness[0] == -1
    cells = 1024
    lower_grid_sum = sum(floor_scaled(four_score(1+(g0-1)*k/cells),grid) for k in range(cells))
    smooth_lower = F(lower_grid_sum,grid*cells)
    assert smooth_lower > separator
    print('four-copy valuation witness, separator',separator,'raw sign',witness[0],
          'common-denominator bits',witness[3],'maximum exponent bits',witness[4],
          'rational lower bound on smooth score',smooth_lower)

    s0,s1=smooth(g0),smooth(g1)
    bounds=[(s1[0][0],s0[0][1]),(s0[1][0],s1[1][1])]
    print('aperture brackets',str(g0),str(g1),'last integer',top0,'prime powers',count,'distinct bases',len(logs))
    for byprime,endpoints,expected in zip(values,bounds,(1,-1)):
        lower=enclose(endpoints[0],grid)[0]
        upper=enclose(endpoints[1],grid)[1]
        proof=[row_evidence(byprime,v) for v in (lower,upper)]
        assert all(row[0]==expected for row in proof)
        print('reference endpoints',lower,upper,'sign',expected,'raw score bounds',
              enclose(proof[1][1],grid)[0],enclose(proof[0][2],grid)[1],
              'maximum common-denominator bits',max(row[3] for row in proof),
              'maximum exponent bits',max(row[4] for row in proof))


def verify_centered_clock_residues(aperture, zmean, vmean):
    """Certify residues of the same centered means used by the decision test."""
    from flint import acb
    width = aperture-1
    log_end = aperture.log()
    def integrate(root):
        def component(t, real_axis):
            g=t.exp()
            coordinate=2*g/(1+g*g) if real_axis else (g*g-1)/(1+g*g)
            return (root*t).exp()*(coordinate-(zmean if real_axis else vmean))
        return tuple(acb.integral(lambda t, analytic: component(t,axis),0,log_end)
                     for axis in (True,False))

    assert all(value.contains(0) for value in integrate(acb(1)))
    squared_norm=arb(0)
    last_ordinate=arb(0)
    for index,root in enumerate(acb.zeta_zeros(1,16),1):
        assert root.imag > last_ordinate
        last_ordinate=root.imag
        kz,kv=integrate(root)
        squared_norm += 2*(abs(kz)**2+abs(kv)**2)
        if index==1:
            determinant=kz.real*kv.imag-kz.imag*kv.real
            assert abs(determinant)>arb('0.00000313678')
            print('first centered clock response determinant',determinant.str(14))
    lower=squared_norm.sqrt()/(2*width)
    assert lower>arb('0.0637483')
    print('32 centered zero modes, limsup of sqrt(X) times trace distance exceeds',lower.lower().str(14))


def verify_clock_sheets():
    """Compare two rational clocks on the same labelled eight-slot cell."""
    from fractions import Fraction
    from itertools import product
    scale = lambda value: Fraction(value)
    def state(g):
        v = (g*g-1)/(g*g+1)
        z = 2*g/(g*g+1)
        return v,z
    def slots(g):
        v,z = state(g)
        return [((v+b+c*z)**2/16, b, c)
                for a,b,c in product((-1,1),repeat=3)]
    for g in (scale(1),scale(2),scale(3)):
        v,z = state(g)
        record = slots(g)
        v_obs = sum(b*p for p,b,c in record)
        z_obs = sum(b*c*p for p,b,c in record)
        height = sum(c*p for p,b,c in record)/2
        purity = sum(p*p for p,b,c in record)
        assert (v_obs,z_obs) == (v,z) and g == (1+v_obs)/z_obs
        assert height == v*z/2 and purity == Fraction(1,4)+height**2/2
        assert 9-32*purity == (z*z-v*v)**2
        print('clock sheet',g,'space',v,'time',z,'purity',purity,'label (+,+,-)',record[6][0])
    first, second = state(scale(2)), state(scale(3))
    r = sum(a*b for a,b in zip(first,second))
    c = (1+r)/2
    fp = (first[0],0,scale(1),first[1])
    sp = (second[0],0,scale(1),second[1])
    proj = tuple(2*c*b-a for a,b in zip(fp,sp))
    plane = (2*r*second[0]-first[0],0,scale(1),2*r*second[1]-first[1])
    assert tuple(125*v for v in proj) == (121,0,120,47)
    assert tuple(125*v for v in plane) == (117,0,125,44)
    assert (1+plane[0])/plane[-1] == Fraction(11,2)
    assert sum(a*b for a,b in zip(proj,plane))/2 == Fraction(1249,1250)
    assert sorted(p for p,_,_ in slots(scale(2))) == sorted(p for p,_,_ in slots(scale(3)))
    print('planar double',(117,0,125,44),'projective double',(121,0,120,47),'signed overlap',Fraction(1249,1250))
    G=(arb(16385)/16384)**4096
    width=G-1
    zbar=((1+G*G)/2).log()/width
    vbar=1-2*((G-1)/(G+1)).atan()/width
    mingap=(1+2*G-G*G)/(1+G*G)
    print('uniform true clock', zbar.str(15),'mirror clock',vbar.str(15),'gap',(zbar-vbar).str(15),'smallest pointwise gap',mingap.str(15))
    from flint import arb_mat
    from math import prod
    certify_stability()
    verify_commuting_clock_ports()
    verify_centered_clock_residues(G,zbar,vbar)
    certify_single_native_port()
    verify_four_copy_mellin()
    verify_integer_clock_signs()
    verify_dephased_arc_readout()
    verify_native_endpoint_orbit()
    verify_transverse_window()
    verify_hidden_arc_readout()
    verify_octant_orientation_bit()
    verify_calibrated_octant_window()
    verify_native_compass()
    verify_split_rotors()
    turn = 2*(width/(G+1)).atan()
    z2bar = (turn+1-2*G/(1+G*G))/width
    vzbar = (((1+G*G)/2).log()+2/(1+G*G)-1)/width

    def arc_density(v, z, z2, vz):
        return arb_mat([[1-z2, v, vz], [v, 1, z], [vz, z, z2]])/2

    def frobenius(matrix):
        return sum((matrix[i,j]**2 for i in range(3) for j in range(3)),arb(0)).sqrt()

    limit = arc_density(vbar,zbar,z2bar,vzbar)
    assert limit.det()>0
    print('continuous prime density determinant',limit.det().str(12),'purity',(frobenius(limit)**2).str(12))
    def margin(x):
        error=(G*x).sqrt()*(G*x).log()**2/(8*arb.pi())
        return x*width/5-2*error
    assert margin(32156)<0<margin(32157)
    print('uniform three-interval mass threshold',32157,'margin',margin(32157).str(12))
    for x in (4096,65536,1048576):
        nmax=int((x*G).floor().unique_fmpz())
        zsum,vsum,psum,mass=[arb(0) for i in range(4)]
        z2sum, vzsum = arb(0), arb(0)
        pass_mass, pass_score = arb(0), arb(0)
        edges = [int((x*(1+width*i/5)).floor().unique_fmpz()) for i in range(6)]
        groups = [arb(0) for _ in range(3)]
        count=0
        for p,ok in enumerate(prime_table(nmax)):
            if not ok: continue
            n=p
            while n<=nmax:
                if n>x:
                    denom=n*n+x*x
                    z=arb(2*n*x)/denom
                    v=arb(n*n-x*x)/denom
                    weight=arb(p).log()
                    z2sum += weight*z*z
                    success = (1+v)/2
                    pass_mass += weight*success
                    pass_score += weight*success*2*(z+v)
                    vzsum += weight*v*z
                    for j in range(3):
                        if edges[2*j] < n <= edges[2*j+1]:
                            groups[j] += weight
                    assert z-v>=mingap and (z*z+v*v).contains(1)
                    purity=arb(1)/4+(z*v)**2/8
                    mass+=weight
                    zsum+=weight*z
                    vsum+=weight*v
                    psum+=weight*purity
                    count+=1
                n*=p
        E=(G*x).sqrt()*(G*x).log()**2/(8*arb.pi())
        assert abs(zsum-x*width*zbar)<2*E and abs(vsum-x*width*vbar)<2*E
        print('x', x, 'prime powers', count, 'clock',(zsum/mass).str(13),'mirror',(vsum/mass).str(13),'common purity',(psum/mass).str(13))
        rho = arc_density(vsum/mass,zsum/mass,z2sum/mass,vzsum/mass)
        actual = frobenius(rho-limit)
        bound = 2*turn*E/mass
        delta_z,delta_v=zsum/mass-zbar,vsum/mass-vbar
        verify_signed_preparation_budget(delta_z, delta_v)
        mean_z,mean_v=zsum/mass,vsum/mass
        walsh=(1+mean_v**2)/4
        smooth_walsh=(1+vbar**2)/4
        same_mark=(2-z2sum/mass)/4
        octant=(3+mean_v**2+2*mean_z**2)/16
        assert (8*octant+2*walsh-2-mean_z**2-mean_v**2).contains(0)
        assert same_mark>walsh and (walsh-smooth_walsh-(mean_v+vbar)*delta_v/4).contains(0)
        print('dephased clock collisions',x,'independent Walsh',walsh.str(14),
              'smooth Walsh',smooth_walsh.str(14),'same mark',same_mark.str(14),'octant',octant.str(14))
        distance=(delta_z**2+delta_v**2).sqrt()/2
        native_success=arb(1)/2+max(abs(delta_z),abs(delta_v))/4
        assert 0 < distance < turn*E/mass and native_success < (1+distance)/2
        print('source discrimination',x,'trace distance',distance.str(13),
              'explicit RH upper',(turn*E/mass).str(13),'single native success',native_success.str(13),
              'one-bit calibrated success',((1+distance)/2).str(14))
        rank_floor = 18*(width/(5*(1+G*G)))**6 * prod(y/mass for y in groups)
        assert rho.det() > rank_floor > 0 and actual < bound
        print('prime density',x,'determinant',rho.det().str(12),'three-interval lower',rank_floor.str(12),
              'Frobenius error',actual.str(12),'RH upper',bound.str(12),'purity',(frobenius(rho)**2).str(12))
        score = 2*(vsum+zsum)/mass
        smooth = 2*(vbar+zbar)
        span = 4*width/(1+G*G)
        assert 2 < score < pass_score/pass_mass and abs(score-smooth) < 2*span*E/mass
        print('intrinsic prime clock',x,'CHSH',score.str(13),'limit',smooth.str(13),
              'RH error bound',(2*span*E/mass).str(12),'pass fraction',(pass_mass/mass).str(12),
              'pooled successful CHSH',(pass_score/pass_mass).str(13))


def verify_rational_window():
    """Read a rational S arc and a fixed Chebyshev window on the same register."""
    from bisect import bisect_left
    from fractions import Fraction
    from flint import acb

    span = 4096
    denominator = 16384
    step = Fraction(denominator + 1, denominator)
    ratio = arb(step.numerator) / step.denominator
    parity = [(-1) ** j.bit_count() for j in range(span)]
    assert 2 + 2 * sum(a != b for a, b in zip(parity, parity[1:])) == 5462

    def decimal(value):
        return arb(value.numerator) / value.denominator

    def gate(word, q):
        left = (1, *(2 * (digit // 2) - 1 for digit in word))
        right = (1, *(1 - 2 * (digit % 2) for digit in word))
        return hamilton(hamilton(left, q), right)

    inverse = 1 / step
    a, b = (step + inverse)/2, (step - inverse)/2
    assert a*a - b*b == 1
    complement = [Fraction(k, step.numerator) for k in (128, 128, 1)]
    assert sum(v*v for v in complement) == 1 - inverse**2
    for j in (0, 1, 2, 3, 16, 64, 512, 4096):
        g = step**j
        height, radius = (g-1/g)/2, (g+1/g)/2
        assert a*height+b*radius == (g*step-1/(g*step))/2
        assert b*height+a*radius == (g*step+1/(g*step))/2
        # Integer homogeneous coordinates avoid repeated gcds on large fractions.
        top, bottom = g.numerator, g.denominator
        ray = (top*top-bottom*bottom, 0, top*top+bottom*bottom, 2*top*bottom)
        norm = sum(v*v for v in ray)
        def read(word):
            first = gate(word, gate((0,0,0), ray))
            second = gate((0,0,0), gate(word, ray))
            return Fraction(sum(x*y for x,y in zip(first,second)), 256*norm)
        u = (1 + read((3,0,0)))/2
        y = -read((2,1,0))/2
        sine, cosine = read((2,0,1)), read((0,2,1))
        assert (1+sine)/cosine == g and (u-Fraction(1,4))**2+y*y == Fraction(1,16)
        assert u == Fraction(ray[0]**2, norm) and y == Fraction(ray[0]*ray[3], norm)
        joint = (1+1/g**2)**2/4
        if j in (0,1,4096):
            speed = 1/(2*radius)
            print('S-arc step', j, 'scale', decimal(g).str(14), 'port', decimal(u).str(14),
                  'ordinate', decimal(y).str(14), 'joint pass', decimal(joint).str(14),
                  'arclength per log scale', decimal(speed).str(14))

    def kernel(s):
        z = (s*ratio.log()).exp()
        value = z - 1
        for _ in range(12):
            value *= 1 - z
            z *= z
        return value

    with ctx.workprec(384):
        main = kernel(arb(1))
        floor = abs(kernel(acb(arb(1)/2)))
        print('center coefficient', main.str(14), 'sharp critical-line multiplier floor', floor.str(15))
        for index in (1,10,100,1000):
            zero = acb.zeta_zeros(index,1)[0]
            gain = abs(kernel(zero))
            assert gain > floor > 0
            print('zero', index, 'absolute multiplier', gain.str(14))

    def read_bins(x, endpoints, prime_flags):
        masses = [arb(0) for _ in parity]
        for prime, is_prime in enumerate(prime_flags):
            if not is_prime:
                continue
            power = prime
            while power <= endpoints[-1]:
                if power > x:
                    slot = bisect_left(endpoints, power) - 1
                    masses[slot] += arb(prime).log()
                power *= prime
        total = sum(masses, arb(0))
        raw = sum((h*y for h,y in zip(parity,masses)), arb(0))
        assert abs(raw) <= total
        return total, raw, sum(not mass.is_zero() for mass in masses)

    for x in (4096,65536,1048576):
        # floor(x (16385/16384)^j) by integer multiplication and binary shifts.
        endpoints = [x]
        numerator = x
        for j in range(1, span+1):
            numerator *= step.numerator
            endpoints.append(numerator >> (14*j))
        flags = prime_table(endpoints[-1])
        total, raw, occupied = read_bins(x, endpoints, flags)
        print('multiplicative window', x, 'last integer', endpoints[-1], 'occupied', occupied,
              'total', total.str(12), 'raw', raw.str(12), 'contrast', (raw/total).str(12))
        if x == 4096:
            linear = [x*(denominator+j)//denominator for j in range(span+1)]
            lt, lr, _ = read_bins(x, linear, flags)
            print('linearized window', x, 'last integer', linear[-1], 'raw', lr.str(12),
                  'contrast', (lr/lt).str(12))
    defect = ratio**span - 1 - arb(span)/denominator
    lower = arb(span*(span-1))/(2*denominator**2)
    assert lower < defect < lower*(arb(span)/denominator).exp()
    print('window endpoint truncation', defect.str(14))


def verify_coherent_order(walsh):
    """Compare the two gate orders with an explicit phase reference."""
    from flint import arb_mat
    from fractions import Fraction
    from itertools import permutations
    from collections import Counter

    def dual_sign(x):return (x[0],-x[1],-x[2],-x[3])
    def labels(mul):
        units=[(1,*sign) for sign in product((-1,1),repeat=3)]
        # A normalized unit is h/2. The product of four unnormalized factors
        # has scale 16. Both lifted commutators lie on integral unit axes.
        def comm(a,b):
            v=mul(dual_sign(mul(b,a)),mul(a,b))
            assert all(x%16==0 for x in v)
            return tuple(x//16 for x in v)
        lifted=[[comm(a,b) for b in units] for a in units]
        print('one-side commutators',sorted(Counter(x for row in lifted for x in row).values()))
        gates=[]
        for word in product(range(4),repeat=3):
            gates.append((sum((x//2)<<(2-k) for k,x in enumerate(word)),
                          sum((x%2)<<(2-k) for k,x in enumerate(word))))
        return [(lifted[L][K],lifted[R][S]) for L,R in gates for K,S in gates]
    def classify(l,r):
        if l[0] and r[0]:return (0,0,1)
        if l[0] or r[0]:return (0,0,0)
        i=next(i for i,x in enumerate(l) if x)
        j=next(i for i,x in enumerate(r) if x)
        return i,j,l[i]*r[j]
    def entry(mul,i,j):
        basis=tuple(tuple(int(t==s) for t in range(4)) for s in range(4))
        return tuple(tuple(mul(mul(basis[i],basis[k]),dual_sign(basis[j]))[t] for k in range(4)) for t in range(4))
    def comparison(mul,walsh):
        coeffs=[classify(l,r) for l,r in labels(mul)]
        counts=Counter(coeffs)
        assert counts[(0,0,1)]==256 and counts[(0,0,0)]==1536
        assert all(counts[(i,j,s)]==128 for i,j,s in product(range(1,4),range(1,4),(-1,1)))
        E={(i,j):entry(mul,i,j) for i,j in product(range(1,4),repeat=2)}
        for key,A in E.items():
            for other,B in E.items():
                assert sum(A[i][j]*B[j][i] for i,j in product(range(4),repeat=2))==4*int(key==other)
            assert sum(A[i][i] for i in range(4))==0
        print('classification',counts[(0,0,1)],counts[(0,0,0)],sum(n for (i,j,s),n in counts.items() if i))
        native=[s if i==0 else s*E[i,j][0][0] for i,j,s in coeffs]
        print('identity-seed visibility counts',sorted(Counter(native).items()))
        readouts={}
        masks=set()
        for i,j in [(0,0),*E]:
            y=[s*int((a,b)==(i,j)) for a,b,s in coeffs]
            cols=sorted(set(sum(y[k::64]) for k in range(64)))
            rows=sorted(set(sum(y[64*k:64*k+64]) for k in range(64)))
            spec=walsh(y)
            degree=sorted(set((int(s//64).bit_count(),int(s%64).bit_count()) for s,x in enumerate(spec) if x and s))
            masks.update(s for s,x in enumerate(spec) if x and s)
            if i: readouts[i,j]=divmod(coeffs.index((i,j,1)),64)
            if i<=1: print('class',i,j,'row/col sums',rows,cols,'degrees',degree)
        print('nine state-tomography settings',readouts)
        print('combined Walsh degree support',sorted(set(((s//64).bit_count(),(s%64).bit_count()) for s in masks)))
        return coeffs,E,native

    def resolved_matrix(x,coeffs,E,prime_table):
        w=[arb(0) for _ in range(4096)]
        for p,prime in enumerate(prime_table(2*x)):
            if not prime:continue
            n=p
            while n<=2*x:
                if n>x:w[((n-x)*4096-1)//x]+=arb(p).log()
                n*=p
        total=sum(w)
        moment={(a,b):arb(0) for a,b,s in coeffs}
        for weight,(a,b,s) in zip(w,coeffs):
            moment[a,b]+=s*weight/total
        A=arb_mat([[moment[0,0]*int(i==j)+sum(moment[a,b]*m[i][j] for (a,b),m in E.items())
                    for j in range(4)] for i in range(4)])
        return A,moment
    def direct_lift_test(mul,coeffs,E):
        from itertools import product
        unit=((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))
        words=list(product(range(4),repeat=3))
        gates=[((1,*(2*(d//2)-1 for d in w)),(1,*(1-2*(d%2) for d in w))) for w in words]
        def act(g,q):
            l,r=g
            return mul(mul(l,q),r)
        # Four basis states and all six pairwise sums identify every symmetric matrix.
        tests=list(unit)+[tuple(x+y for x,y in zip(a,b)) for i,a in enumerate(unit) for b in unit[i+1:]]
        for q in tests:
            first=[act(g,q) for g in gates]
            ends=[act(g,t) for t in first for g in gates]
            for k,(a,b,s) in enumerate(coeffs):
                left,right=ends[k],ends[(k%64)*64+k//64]
                direct=sum(x*y for x,y in zip(left,right))
                expect=s*(sum(x*x for x in q) if not a else sum(q[i]*q[j]*E[a,b][i][j] for i,j in product(range(4),repeat=2)))
                assert direct==256*expect
    def ranks(coeffs,E,walsh):
        from math import comb
        m=(1,2,3,4)
        total=sum(x*x for x in m)
        vis=[s*(total if not a else sum(m[i]*m[j]*E[a,b][i][j] for i,j in product(range(4),repeat=2))) for a,b,s in coeffs]
        H=walsh(vis)
        degrees={((s//64).bit_count(),(s%64).bit_count()) for s,x in enumerate(H) if x and s}
        endpoint=set(product((2,3,4),repeat=2))
        def reach(a,depth):
            if not a:return [0]
            return range(max(1,a-depth),min(6,a+depth)+1)
        allr=[]
        for d in range(5):
            covered={(i,j) for a,b in degrees|endpoint for i in reach(a,d) for j in reach(b,d)}
            rank=sum(comb(6,i)*comb(6,j) for i,j in covered)
            allr.append(rank)
        print('rational seed',m,'endpoint + coherent-sign contrast ranks',allr)
        assert allr[2:]==[4081,4093,4095]
        return vis
    def prime_extrema(A):
        # Certify one distinct real root in each bracket by sign change.
        eye=arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
        def det(t):
            return (A-eye*t).det()
        def sign(x):
            if x>0:return 1
            if x<0:return -1
            raise ArithmeticError('unresolved determinant')
        bracket=[]
        previous=arb(-1)
        sig=sign(det(previous))
        for k in range(-999,1001):
            end=arb(k)/1000
            next_sign=sign(det(end))
            if sig!=next_sign:
                lo,hi=previous,end
                for _ in range(43):
                    mid=(lo+hi)/2
                    if sign(det(mid))==sig:lo=mid
                    else:hi=mid
                bracket.append((lo+1).union(hi+1)/2)
            previous,sig=end,next_sign
        assert len(bracket)==4
        return bracket
    def report(mul,walsh,prime_table,comparison):
        coeffs,E,_=comparison(mul,walsh)
        direct_lift_test(mul,coeffs,E)
        ranks(coeffs,E,walsh)
        for x in (4096,65536,1048576):
            A,_=resolved_matrix(x,coeffs,E,prime_table)
            p=(1+A[0,0])/2
            eigen=prime_extrema(A)
            print('x',x,'q0 coherent port',p.str(14),'pure port eigenvalues',[b.str(13) for b in eigen])

    def bridge(mul,coeffs,E,prime_table):
        e=E[1,1]
        assert e==((1,0,0,0),(0,1,0,0),(0,0,-1,0),(0,0,0,-1))
        def dot(q,r):return sum(x*y for x,y in zip(q,r))
        for q in ((2,0,1,0),(1,0,2,0),(1,0,1,0)):
            t=tuple(sum(x*y for x,y in zip(row,q)) for row in e)
            mid=tuple(x+y for x,y in zip(q,t))
            triad=mul(mul(mid,(q[0],-q[1],-q[2],-q[3])),mid)
            assert triad==tuple(dot(mid,mid)*z for z in t)
            k=Fraction(dot(q,mid)**2,dot(q,q)*dot(mid,mid))
            vis=Fraction(dot(q,t),dot(q,q))
            assert vis==2*k-1
            print('Clifford balance',q,'midpoint fidelity',k,'order visibility',vis,'order fidelity',vis**2)
        words=list(product(range(4),repeat=3))
        gates=[((1,*(2*(d//2)-1 for d in w)),(1,*(1-2*(d%2) for d in w))) for w in words]
        unit=tuple(tuple(int(t==k) for t in range(4)) for k in range(4))
        enabled=[]
        for l,r in gates:
            columns=[mul(mul(l,q),r) for q in unit]
            nums=[x for col in columns for x in col]
            is_monomial=all(x%4==0 for x in nums)
            assert (sorted(abs(x) for x in nums)==[0]*12+[4]*4 if is_monomial else all(abs(x)==2 for x in nums))
            enabled.append(is_monomial)
        assert sum(enabled)==32
        i1,i2=words.index((0,1,1)),words.index((0,1,2))
        def act(k,q):
            l,r=gates[k]
            p=mul(mul(l,q),r)
            assert all(x%4==0 for x in p)
            return tuple(x//4 for x in p)
        assert act(i2,act(i1,unit[0]))==(-1,0,0,0)
        assert act(i1,act(i2,unit[0]))==(1,0,0,0)
        x=4096
        mass=[arb(0) for _ in range(x)]
        for p,yes in enumerate(prime_table(2*x)):
            if not yes:continue
            n=p
            while n<=2*x:
                if n>x:mass[n-x-1]=arb(p).log()
                n*=p
        accepted=arb(0); vis=arb(0);counts={}
        for k,(i,j,s) in enumerate(coeffs):
            if enabled[k//64] and enabled[k%64]:
                overlap=s if not i else s*E[i,j][0][0]
                accepted+=mass[k];vis+=overlap*mass[k]
                counts[overlap]=counts.get(overlap,0)+1
        assert counts=={-1:96,0:768,1:160}
        print('Both integer orders accepted on unit seed',counts,'prime mass',(accepted/sum(mass)).str(13),'conditional positive port',((1+vis/accepted)/2).str(13))

    def second_moment(coeffs,E,prime_table):
        classes=[(a,b) if a else ('fixed',s) for a,b,s in coeffs]
        for x in (4096,65536,1048576):
            mass=[arb(0) for j in range(4096)]
            for p,yes in enumerate(prime_table(2*x)):
                if not yes:continue
                n=p
                while n<=2*x:
                    if n>x:mass[((n-x)*4096-1)//x]+=arb(p).log()
                    n*=p
            total=sum(mass)
            w={k:arb(0) for k in set(classes)}
            for key,z in zip(classes,mass):w[key]+=z/total
            assert all(weight>0 for weight in w.values())
            values=[(w['fixed',1]+sum(w[i,j] for i,j in enumerate(pi,1)),pi) for pi in permutations(range(1,4))]
            low,p1=min(values); high,p2=max(values)
            print('x',x,'sharp prime pure-state second moment',low.str(12),high.str(12),'at permutations',p1,p2)
            qa=(2,0,1,0);qb=(1,0,2,0)
            # Keep rational overlaps exact until conversion to a real interval.
            from fractions import Fraction
            def v(q,a,b,s):
                return s if not a else Fraction(s*sum(q[i]*q[j]*E[a,b][i][j] for i in range(4) for j in range(4)),sum(t*t for t in q))
            calibrated=arb(0)
            for z,(a,b,s),category in zip(mass,coeffs,classes):
                if not a and s==0:continue
                value=v(qa,a,b,s)*v(qb,a,b,s)
                calibrated+=(z/total)*(arb(value.numerator)/value.denominator)/(4*w[category])
            assert abs(calibrated-arb(16)/25)<arb('1e-40')
            print('cross-state calibrated fidelity',calibrated.str(12))

    report(hamilton,walsh,prime_table,comparison)
    verify_rational_window()
    verify_clock_sheets()
    keys=[classify(l,r) for l,r in labels(hamilton)]
    basis={(i,j): entry(hamilton,i,j) for i in range(1,4) for j in range(1,4)}
    bridge(hamilton,keys,basis,prime_table)
    second_moment(keys,basis,prime_table)


def verify_two_frame_observer(bases,canon):
    """Reconstruct interactions and sparse prime tables after the two-frame endpoint reading."""
    def walsh(values):
        transformed=list(values)
        stride=1
        while stride<len(transformed):
            for start in range(0,len(transformed),2*stride):
                for k in range(start,start+stride):
                    x,y=transformed[k],transformed[k+stride]
                    transformed[k],transformed[k+stride]=x+y,x-y
            stride*=2
        return transformed
    def two_frame_labels(bases,canonical,mul):
        gates=[]
        for word in product(range(4),repeat=3):
            left=(1,*(2*(v//2)-1 for v in word))
            right=(1,*(1-2*(v%2) for v in word))
            gates.append((left,right))
        classify={ray:(group,i) for group,basis in enumerate(bases) for i,ray in enumerate(basis)}
        def act(g,ray):
            l,r=g
            return canonical(mul(mul(l,ray),r))
        starts=[act(g,(1,0,0,0)) for g in gates]
        return [classify[act(g,ray)] for ray in starts for g in gates]
    def local_masks(mask,n):
        degree=mask.bit_count()
        if not degree:return {0}
        return {v for v in range(1,64) if abs(v.bit_count()-degree)<=n}
    def compare_memory(bases,canonical,mul):
        labels=two_frame_labels(bases,canonical,mul)
        for raw in (False,True):
            available=set()
            for group in range(int(raw),3):
                for k in range(3):
                    values=[int(label==(group,k))-int(label==(group,3)) for label in labels]
                    coeff=walsh(values)
                    available.update(i for i,x in enumerate(coeff) if x)
            assert all(s%64 and s//64 for s in available)
            degrees=sorted({((s//64).bit_count(),(s%64).bit_count()) for s in available})
            ranks=[]
            for n in range(3):
                reach=set()
                for a,b in degrees:
                    for l in local_masks((1<<a)-1,n):
                        for r in local_masks((1<<b)-1,n):
                            reach.add((l,r))
                ranks.append(len(reach))
            print('endpoint raw',raw,'Fourier support',len(available),'bidegrees',degrees,'one-frame-local depth 0,1,2',ranks)
        return labels

    def assignment(cost):
        """Shortest augmenting path algorithm for a square integer cost matrix."""
        n=len(cost)
        u=[0]*(n+1)
        v=[0]*(n+1)
        match=[0]*(n+1)
        pred=[0]*(n+1)
        for row in range(1,n+1):
            match[0]=row
            column=0
            remaining=[None]*(n+1)
            visited=set()
            while True:
                visited.add(column)
                i=match[column]
                for j in range(1,n+1):
                    if j in visited:
                        continue
                    price=cost[i-1][j-1]-u[i]-v[j]
                    if remaining[j] is None or price<remaining[j]:
                        remaining[j],pred[j]=price,column
                next_col=min((j for j in range(1,n+1) if j not in visited), key=remaining.__getitem__)
                delta=remaining[next_col]
                for j in visited:
                    u[match[j]]+=delta
                    v[j]-=delta
                for j in range(1,n+1):
                    if j not in visited:
                        remaining[j]-=delta
                column=next_col
                if match[column]==0:
                    break
            while column:
                previous=pred[column]
                match[column]=match[previous]
                column=previous
        result=[0]*n
        for j in range(1,n+1):
            result[match[j]-1]=j-1
        return result
    def arithmetic(x,prime_table):
        n=64
        bins=[arb(0) for _ in range(n*n)]
        expected=[1]*(n*n)
        for prime,is_prime in enumerate(prime_table(2*x)):
            if not is_prime:continue
            power=prime
            while power<=2*x:
                if power>x:
                    index=((power-x)*n*n-1)//x
                    bins[index]+=arb(prime).log()
                    if x==4096:expected[index]=prime
                power*=prime
        total=sum(bins)
        p=[m/total for m in bins]
        rows=[sum(p[i*n:(i+1)*n]) for i in range(n)]
        cols=[sum(p[j::n]) for j in range(n)]
        centered=[[p[i*n+j]-(rows[i]+cols[j])/n+arb(1)/(n*n) for j in range(n)] for i in range(n)]
        parent=sum((-1)**i.bit_count()*v for i,v in enumerate(rows))
        joint=sum((-1)**k.bit_count()*v for k,v in enumerate(p))
        zero=sum(z.is_zero() for z in p)
        print('x',x,'empty',zero,'parent parity',parent.str(13),'joint parity',joint.str(13))
        if x!=4096:
            # Transfer identical per-column mass from all other rows to the first one.
            scaled=rows[0]+n*sum(min(p[i*n:(i+1)*n]) for i in range(1,n))
            print('row zero actual',rows[0].str(12),'alternative mass with same ideal final readings',scaled.str(12))
            return
        # Search with centered observations only; arbitrary costs on ties yield valid proposals.
        costs=[[int(((centered[i][j]+centered[(i+1)%n][j])*10**14).mid().floor().unique_fmpz()) for j in range(n)] for i in range(n)]
        perm=assignment(costs)
        assert sorted(perm)==list(range(n))
        # For any compatible normalized nonnegative table each sum is fixed by the measured interactions.
        residuals=[sum(centered[(i+offset)%n][j] for i,j in enumerate(perm))+arb(1)/n for offset in (0,1)]
        assert all(r.contains(0) and abs(r)<arb('1e-44') for r in residuals)
        # Ground-truth check establishes the exact zero pattern of this finite arithmetic example.
        assert all(bins[((i+offset)%n)*n+j].is_zero() for i,j in enumerate(perm) for offset in (0,1))
        u=[arb(0)]
        for i,j in enumerate(perm[:-1]):
            u.append(u[-1]+centered[i][j]-centered[i+1][j])
        v=[arb(0)]*n
        for i,j in enumerate(perm):
            v[j]=-centered[i][j]-u[i]
        decoded=[centered[i][j]+u[i]+v[j] for i in range(n) for j in range(n)]
        assert all(abs(a-b)<arb('1e-43') for a,b in zip(decoded,p))
        # Each nonnegative edge is at most the sum of both matching masses. An open
        # path uses at most 63 row differences and one edge to set the column offset.
        uncertainty=65*sum(abs(r).abs_upper() for r in residuals)
        certified=[a+arb(0,uncertainty.abs_upper()) for a in decoded]
        read=[(arb(2).log()*a/certified[-1]).exp() for a in certified]
        assert all(z.unique_fmpz()==q and abs(z-q)<arb('1e-30') for z,q in zip(read,expected))
        print('cycle',perm,'edge sum bounds',[r.str(5) for r in residuals], 'occupied',sum(q>1 for q in expected))
        print('largest prime-base enclosure error',max(abs(z-q).abs_upper() for z,q in zip(read,expected)).str(6))

    def verify_transfer(labels,walsh,prime_table):
        # A sign-basis difference requires only raw eight-slot data.
        f=[int(v==(1,0))-int(v==(1,3)) for v in labels]
        native=walsh(f)
        target=next(s for s,v in enumerate(native) if v and (s>>6).bit_count()==4 and (s%64).bit_count()==4)
        def wire_to_full(mask,address):
            retained=next(bit for bit in range(6) if mask&(1<<bit))
            for bit in range(6):
                if not mask&(1<<bit):address^=((address>>bit)&1)<<retained
            return address
        def wire(index):
            return 64*wire_to_full(target>>6,index>>6)+wire_to_full(target%64,index%64)
        f=[f[wire(j)] for j in range(4096)]
        coeff=walsh(f)
        assert coeff[-1]==native[target]!=0
        x=4096
        weights=[arb(0) for _ in range(x)]
        for prime,yes in enumerate(prime_table(2*x)):
            if not yes:continue
            power=prime
            while power<=2*x:
                if power>x:weights[power-x-1]=arb(prime).log()
                power*=prime
        T=sum(weights)
        # Each of the 4096 addresses is translated by b before the two gates.
        # XOR correlation in the Walsh domain computes the complete translation experiment.
        transform=walsh(weights)
        readings=[v/(4096*T) for v in walsh([a*b for a,b in zip(transform,coeff)])]
        for b in (0,1,65,2048,4095):
            direct=sum(v*f[i^b] for i,v in enumerate(weights))/T
            assert abs(readings[b]-direct)<arb('1e-40')
        measured=sum(((-1)**b.bit_count())*v for b,v in enumerate(readings))/coeff[-1]
        assert abs(measured-transform[-1]/T)<arb('1e-40')
        print('Native raw mask',target,'coefficient',coeff[-1],'joint parity from translated final readings',measured.str(13))
        support={(a,b) for a in range(1,64) for b in range(1,64)}
        def cross(a,b,forward):
            if not forward:
                for y,x in cross(b,a,True):
                    yield x,y
                return
            for target_bit in range(6):
                if b&(1<<target_bit):
                    for ctrl in range(6):
                        yield a^(1<<ctrl),b
        forward=support|{v for a,b in support for v in cross(a,b,True)}
        reverse=support|{v for a,b in support for v in cross(a,b,False)}
        assert forward=={(a,b) for a in range(64) for b in range(1,64)}
        assert reverse=={(a,b) for a in range(1,64) for b in range(64)}
        print('Endpoint ranks, independent / forward / either direction',len(support),len(forward),len(forward|reverse))

    def marginal_fiber(x,prime_table):
        n=64
        bins=[arb(0) for _ in range(n*n)]
        for prime,is_prime in enumerate(prime_table(2*x)):
            if not is_prime:continue
            power=prime
            while power<=2*x:
                if power>x:bins[((power-x)*n*n-1)//x]+=arb(prime).log()
                power*=prime
        total=sum(bins)
        p=[v/total for v in bins]
        row=[sum(p[i*n:(i+1)*n]) for i in range(n)]
        col=[sum(p[j::n]) for j in range(n)]
        C=[[p[i*n+j]-(row[i]+col[j])/n+arb(1)/(n*n) for j in range(n)] for i in range(n)]
        # For every matching, adding arbitrary row and column potentials changes
        # its total cost by the same amount. Select solely from observed interactions.
        factor=10**16
        cost=[[int((v*factor).mid().floor().unique_fmpz()) for v in r] for r in C]
        pi=assignment(cost)
        null=all(bins[i*n+j].is_zero() for i,j in enumerate(pi))
        print('x',x,'zero matching',null,'empty',sum(b.is_zero() for b in bins),flush=True)
        if not null:return
        def reach(rev):
            seen={0}; path=[0]
            while path:
                i=path.pop()
                for k in range(n):
                    idx=k*n+pi[i] if rev else i*n+pi[k]
                    if k not in seen and bins[idx].is_zero():
                        seen.add(k);path.append(k)
            return sorted(seen)
        sizes=[len(reach(rev)) for rev in (False,True)]
        print('component reach',sizes,flush=True)
        D=[[C[k][pi[i]]-C[i][pi[i]] for i in range(n)] for k in range(n)]
        def dist(reverse):
            # Distances for rounded costs generate certificate paths. Evaluate
            # the selected paths with original interval costs and independent
            # reverse paths to bracket each potential without a floating minimizer.
            edges=[[int((D[i][j]*factor).mid().floor().unique_fmpz()) for j in range(n)] for i in range(n)]
            paths=[[0]]+[None]*(n-1); values=[0]+[None]*(n-1)
            for _ in range(n-1):
                next_paths=paths.copy(); next_values=values.copy();changed=False
                for i,path in enumerate(paths):
                    if path is None:continue
                    for j in range(n):
                        if j in path:continue
                        price=values[i]+(edges[j][i] if reverse else edges[i][j])
                        if next_values[j] is None or price<next_values[j]:
                            next_paths[j]=path+[j];next_values[j]=price;changed=True
                paths,values=next_paths,next_values
                if not changed:break
            return [sum((D[j][i] if reverse else D[i][j] for i,j in zip(path,path[1:])),arb(0)) for path in paths]
        high=dist(False); rev=dist(True)
        # For nonzero matching masses bounded by R, matching row errors along a
        # simple path have total at most R, since each row occurs at most once.
        R=abs(sum(C[i][j] for i,j in enumerate(pi))+arb(1)/n).abs_upper()
        interval=[hi.union(-r)+arb(0,R) for hi,r in zip(high,rev)]
        errors=[]
        for k in range(n):
            for i,j in enumerate(pi):
                q=D[k][i]+interval[k]-interval[i]+arb(0,R)
                assert q.overlaps(p[k*n+j])
                errors.append(abs(q-p[k*n+j]).abs_upper())
        print('width reconstruction error bound',max(errors).str(8))
        return sizes

    labels=compare_memory(bases,canon,hamilton)
    verify_coherent_order(walsh)
    verify_transfer(labels,walsh,prime_table)
    for x in (4096,1048576):
        arithmetic(x,prime_table)
    for x in (4096,65536):
        assert marginal_fiber(x,prime_table)==[64,64]


def verify_gate_tomography(spectral):
    """Compare Hurwitz frames and recover prime-power bins from scheduled gate readings."""
    from collections import Counter
    from hashlib import sha256
    from itertools import combinations
    from math import gcd
    from flint import acb, arb_mat, fmpq_mat, fmpz_mat
    from fractions import Fraction as F

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    def canon(v):
        factor=gcd(*v)*next(1 if x>0 else -1 for x in v if x)
        return tuple(x//factor for x in v)
    axes=tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
    symbols=tuple((1,)+a for a in product((-1,1),repeat=3))
    bases=(axes,tuple(v for v in symbols if v[1]*v[2]*v[3]==1),
                tuple(v for v in symbols if v[1]*v[2]*v[3]==-1))
    def label(v):
        v=canon(v)
        return next((k,b.index(v)) for k,b in enumerate(bases) if v in b)
    def gates():
        maps=[]
        for word in product(range(4),repeat=3):
            left=(1,*(2*(d//2)-1 for d in word))
            right=(1,*(1-2*(d%2) for d in word))
            def act(v):
                return label(hamilton(hamilton(left,v),right))
            perm=tuple(tuple(map(act,basis)) for basis in bases)
            pattern=tuple(b[0][0] for b in perm)
            assert all(len(set(labels))==4 and all(t[0]==pattern[k] for t in labels)
                       for k,labels in enumerate(perm))
            odd=sum(d in (1,2) for d in word)%2
            assert (pattern==(0,1,2))==(not odd)
            maps.append((word,pattern,perm[0][0]))
        assert Counter(row[1] for row in maps)=={(0,1,2):32,(1,2,0):16,(2,0,1):16}
        return maps

    def prime_bins(x):
        primes=prime_table(2*x)
        bins=[arb(0) for _ in range(64)]
        for p in range(2,2*x+1):
            if not primes[p]:
                continue
            value=p
            while value<=2*x:
                if value>x:
                    bins[(64*(value-x)-1)//x]+=arb(p).log()
                value*=p
        return bins
    def report(x,maps):
        bins=prime_bins(x)
        T=sum(bins)
        seq=[g[2] for g in maps]
        optimal=sorted(seq,key=lambda label:(label[1],label[0]))
        schedules=(seq,optimal,list(reversed(optimal)))
        for name,order in zip(('book','grouped','reversed'),schedules):
            weights=[[arb(0) for _ in range(4)] for _ in range(3)]
            for (i,j),mass in zip(order,bins):
                weights[i][j]+=mass/T
            excess=sum((a-sum(b)/4)**2 for b in weights for a in b)
            distances=Counter()
            for a,b in zip(order,order[1:]):
                if a!=b:
                    distances['same' if a[0]==b[0] else 'different']+=1
            print(x,name,dict(distances),'HS distance',excess.sqrt().str(14),'purity excess',excess.str(14))
            assert excess>0

    def endpoint_extrema():
        sign_masks=[]
        for value in range(1<<12):
            up=value&~(value<<1)
            down=~value&(value<<1)&4095
            changes=(up|down).bit_count()
            sign_masks.append((changes,up,down))
        sign_masks.sort(reverse=True)
        masks=[sum(1<<i for i in group) for group in combinations(range(12),4)]
        hist=Counter()
        witness=(0,0,0)
        minimum=49
        for first in masks:
            if not first&1:
                continue
            remaining=4095^first
            for second in masks:
                if first&second or not second&(remaining&-remaining):
                    continue
                groups=(first,second,remaining^second)
                best=0
                for changes,up,down in sign_masks:
                    if 4*changes<=best:
                        break
                    squared=4*changes-sum(((up&a).bit_count()-(down&a).bit_count())**2 for a in groups)
                    best=max(best,squared)
                hist[best]+=1
                if best<minimum:
                    minimum=best
                    witness=groups
        assert hist=={40:1220,43:3205,48:1350}
        print('Endpoint box squared norms',dict(sorted(hist.items())))
        return ''.join(str(next(k for k,m in enumerate(witness) if m&(1<<i))) for i in range(12))

    def schedule(seed,index):
        if index==0:return list(range(64))
        # Fixed permutations from a short public integer seed; ties ordered by address.
        return sorted(range(64),key=lambda j:(sha256(f'omega-gate/{seed}/{index}/{j}'.encode()).digest(),j))
    def operator(seed,k,raw):
        rows=[[1]*64]
        for index in range(k):
            images=[labels[i] for i in schedule(seed,index)]
            for basis in range(int(raw),3):
                for v in range(3):
                    rows.append([int(i==basis and j==v)-int(i==basis and j==3) for i,j in images])
        return fmpz_mat(rows)

    def zero_masses():
        height=16384
        q=16
        h=1/(arb(260)*q)
        def moment(s):
            return ((s*h).sinh()/(s*h))**q
        n=int(arb(height).zeta_nzeros().unique_fmpz())
        # All t*exp(U) inputs stay strictly inside the same integer gap.
        ts=[arb(k)+arb(1)/2 for k in range(64,129)]
        assert ts[-1]*((q*h).exp()-1)<arb(1)/2
        logt=[t.log() for t in ts]
        baseline=[]
        for t in ts:
            first=sum(t**(-2*j)*moment(arb(2*j))/(2*j) for j in range(1,5))
            ratio=((q*h).exp()/t)**2
            trivial=first+arb(0,ratio**5/(10*(1-ratio)))
            baseline.append(t*moment(arb(1))-(2*arb.pi()).log()+trivial)
        sums=[arb(0) for _ in ts]
        print('Cutoff',height,'positive zero count',n,flush=True)
        for start in range(1,n+1,256):
            zeros=acb.zeta_zeros(start,min(n+1-start,256))
            for z in zeros:
                assert z.real==arb(1)/2 and 0<z.imag<height
                coefficient=moment(z)/z
                for i,u in enumerate(logt):
                    sums[i]+=(coefficient*(z*u).exp()).real
            if start%4096==1:print('Processed through',start+len(zeros)-1,flush=True)
        # N(t)<=t log(t) at t>=height by the explicit zero-count estimate.
        tail=2*ts[-1].sqrt()*((h/2).cosh()/(height*h))**q*(q+1)*(arb(height).log()/q+arb(1)/q**2)
        counts=[v-2*w+arb(0,tail) for v,w in zip(baseline,sums)]
        weights=[b-a for a,b in zip(counts,counts[1:])]
        total=counts[-1]-counts[0]
        assert total>0
        rounded=[]
        for k,w in enumerate(weights,65):
            measured=w.exp()
            integer=measured.unique_fmpz()
            assert integer is not None and abs(measured-int(integer))<arb(1)/2,(k,measured)
            rounded.append(int(integer))
        print('Uniform psi endpoint tail',tail.str(16),'total',total.str(15))
        print('Spectral prime powers',[(i+65,b) for i,b in enumerate(rounded) if b>1])
        return weights,total,rounded

    maps=gates()
    labels=[r[2] for r in maps]
    if not spectral:
        verify_native_address_controls(labels, prime_bins)
        verify_two_frame_observer(bases,canon)
    word=endpoint_extrema()
    assert word=="000101121222"
    if not spectral:
        report(4096,maps)
        report(65536,maps)
    if spectral:
        masses,total,rounded=zero_masses()
        controls=prime_bins(64)
        assert all(v.overlaps(w) for v,w in zip(masses,controls))
    else:
        masses=prime_bins(64)
        total=sum(masses)
        rounded=[int(v.exp().unique_fmpz()) for v in masses]
    measure=arb_mat(64,1,[a/total for a in masses])
    for raw,k in ((False,7),(True,11)):
        D=fmpq_mat(operator(0,k,raw))
        gram=D.transpose()*D
        if raw:
            assert gram.det()==34095444888508614670166372122624
            inverse=gram.inv()*D.transpose()
        else:
            assert D.det()==7662320079601664
            inverse=D.inv()
        obs=arb_mat(D)*measure
        obs[0,0]=1
        decoded=arb_mat(inverse)*obs
        errors=[]
        for i,n in enumerate(rounded):
            base=(arb(2).log()*decoded[i,0]/decoded[63,0]).exp()
            assert base.unique_fmpz()==n and abs(base-n)<arb(1)/2
            errors.append(abs(base-n).abs_upper())
        if spectral:
            assert max(errors)<(arb("0.036") if raw else arb("0.073"))
        print(k,"gate schedules; recovered bases",[n for n in rounded if n>1])
        print("Maximum integer-readout error",max(errors).str(8))


def verify_quantum_prototile():
    """Check the minimum exact route, its addresses and eight-slot observations."""
    from fractions import Fraction as Q
    from functools import cache
    from math import gcd, isqrt, lcm
    from flint import fmpz
    A,B,C=(67,14,7),(19,4,2),(73,15,8)
    def dot(x,y):return sum(a*b for a,b in zip(x,y))
    def cross(x,y):return tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3))
    def pair(x,y):
        a,b=x;c,d=y
        return (a*c-2*b*d,a*d+b*c)
    @cache
    def prime_rep(p):
        if p==2:return 0,1
        assert p%8 in (1,3)
        t=int(fmpz(-2).sqrtmod(p))
        a,b=p,min(t,p-t)
        while b*b>p:a,b=b,a%b
        v=isqrt((p-b*b)//2)
        assert b*b+2*v*v==p
        return b,v
    @cache
    def norm_rep(n):
        out=(1,0)
        for p,e in fmpz(n).factor():
            p,e=int(p),int(e)
            if p%8 in (5,7):
                if e%2:return None
                out=pair(out,(p**(e//2),0))
            else:
                for _ in range(e):out=pair(out,prime_rep(p))
        assert out[0]**2+2*out[1]**2==n
        return out
    def residue_chain():
        M=53*1001**2
        first,last=1696*M,1719*M
        sites=[first]
        # A cubic rational estimate proposes the next site. Integer tests certify it.
        for i in range(1,324):
            t = Q(i, 324)
            h = Q(23, 1696)
            center = round(first*(1 + t*h + t*(t-1)*h*h/2 + t*(t-1)*(t-2)*h**3/6))
            for offset in range(1001):
                for v in ((center,) if offset==0 else (center-offset,center+offset)):
                    if norm_rep(v) is None or norm_rep(v-sites[-1]) is None:continue
                    if i==323 and norm_rep(last-v) is None:continue
                    sites.append(v)
                    break
                else:continue
                break
            else:raise ArithmeticError(('center',i))
        sites.append(last)
        assert len(sites)==325 and all(0<(v-u)*2140369<89*u for u,v in zip(sites,sites[1:]))
        return sites
    def reflected(x):
        u=(20,-38,8)  # C-(53,53,0)
        return tuple(Q(v)-Q(2*dot(x,u)*w,dot(u,u)) for v,w in zip(x,u))
    def primitive(x):
        d=lcm(*(v.denominator for v in x))
        ns=[int(d*v) for v in x]
        return tuple(v//gcd(*ns) for v in ns)
    def rays(sites):
        U,V=reflected((53,-53,0)),reflected((0,0,106))
        n=dot(C,C)
        assert reflected((53,53,0))==C and dot(U,U)==n and dot(V,V)==2*n
        J=tuple(b*10**6+a for a,b in zip(A,B))
        dx=dot(J,U)/dot(J,C);dy=dot(J,V)/(2*dot(J,C))
        for u,v in zip(sites,sites[1:]):
            a,b=norm_rep(v-u);c,d=norm_rep(u)
            x,y=map(lambda r:Q(r,u),pair((a,b),(c,-d)))
            if dx*x+2*dy*y<0:
                x,y=-x,-y
            radicand=(dx*dx+2*dy*dy)*(x*x+2*y*y)
            h=Q(isqrt((radicand.numerator << 192)//radicand.denominator),1<<96)
            t=((x*dy-y*dx)/(h+x*dx+2*y*dy)).limit_denominator(10**8)
            r=1+2*t*t
            x,y=pair((x,y),((1-2*t*t)/r,2*t/r))
            ray=primitive(tuple(c0+x*u0+y*v0 for c0,u0,v0 in zip(C,U,V)))
            assert all(dot(ray,cross(S,T))>0 for S,T in ((B,C),(C,A),(A,B)))
            assert dot(C,ray)>0 and dot(C,ray)**2*v==n*dot(ray,ray)*u
            yield ray
    def exact_trajectory():
        sites=residue_chain()
        legs=list(rays(sites))
        assert len(legs)==len(set(legs))==324
        product=Q(dot(A,C))
        for ray in legs:product*=Q(dot(C,ray)**2,dot(C,C)*dot(ray,ray))
        assert product==5088 and dot(A,A)*dot(C,C)==263*318**2
        from hashlib import sha256
        print('649 exact rational legs, 324 positive interior return rays; Q =',product)
        print('rational chain',sites[:4],sites[-4:],'unique waypoints',len(set(legs)))
        print('maximum coordinate digits',max(len(str(t)) for xyz in legs for t in xyz))
        print('sha256 ordered primitive rays',sha256(repr(legs).encode()).hexdigest())
        return sites,legs

    from collections import Counter
    def primitive_int(v):
        divisor=gcd(*v)
        return tuple(x//divisor for x in v)

    def encode(v):
        runs=[]
        while sum(x>0 for x in v)>1 and v!=(1,1,1):
            s=sum(v)
            i=next((i for i,x in enumerate(v) if x*2>=s),None)
            if i is None:
                v=primitive_int(tuple(s-2*x for x in v))
                runs.append((3,1))
            else:
                t=s-v[i];q=v[i]//t
                v=tuple(x-q*t if j==i else x for j,x in enumerate(v))
                runs.append((i,q))
        return runs,v
    def decode(runs,terminal):
        v=terminal
        for i,q in reversed(runs):
            if i==3:v=primitive_int(tuple(sum(v)-x for x in v))
            else:v=tuple(x+q*(sum(v)-x) if j==i else x for j,x in enumerate(v))
        return v
    def check_addresses(rays):
        results=[]
        for p in rays:
            local=primitive_int(tuple(dot(p,cross(u,v)) for u,v in ((B,C),(C,A),(A,B))))
            assert min(local)>0
            runs,term=encode(local)
            depth=sum(q for i,q in runs)
            padding=(-depth)%3
            # The central split retains the marker; a corner split retains its vertex.
            pad=3 if term==(1,1,1) else term.index(1)
            runs.extend([(pad,1)]*padding)
            assert decode(runs,term)==local
            native=primitive_int(tuple(sum(b[i]*v for b,v in zip((A,B,C),local)) for i in range(3)))
            assert native==p
            results.append((term,depth,(depth+padding)//3,len(runs)))
        print('Terminal counts',dict(Counter(r[0] for r in results)))
        print('Complete-frame min/max/total',min(r[2] for r in results),max(r[2] for r in results),sum(r[2] for r in results))
        print('Compressed inverse-run min/max',min(r[3] for r in results),max(r[3] for r in results))
        assert all(row[0]==(1,1,1) for row in results)
        assert (min(r[2] for r in results),max(r[2] for r in results),sum(r[2] for r in results))==(13439,21386,5437050)

    def threshold(first, last, vertices, target):
        # A path with k internal vertices has denominator H^k in this representation.
        norms = [dot(v, v) for v in vertices]
        multiple = lcm(*norms)
        factors = [multiple // n for n in norms]
        matrix = [[dot(v, w) * f for w in vertices] for v, f in zip(vertices, factors)]
        finish = [dot(v, last) * f for v, f in zip(vertices, factors)]
        state = [dot(first, v) for v in vertices]
        scale = 1
        assert dot(first, last) > target
        for legs in range(2, 10001):
            denominator = scale * multiple
            numerator = min(s * e for s, e in zip(state, finish))
            if numerator <= target * denominator:
                return legs, numerator < target * denominator
            state = [min(s * row[j] for s, row in zip(state, matrix)) for j in range(3)]
            scale = denominator
            divisor = gcd(scale, *state)
            scale //= divisor
            state = [s // divisor for s in state]
        raise ArithmeticError('no crossing in search range')

    signs=tuple(product((-1,1),repeat=3))
    rows=tuple((1,)+s for s in signs)
    def projector(q):
        v=[dot(row,q) for row in rows]
        return [[Q(t*u,8*dot(q,q)) for u in v] for t in v]
    def trace_product(P,Q):return sum(dot(row,col) for row,col in zip(P,zip(*Q)))
    def overlap(q,r):return Q(dot(q,r)**2,dot(q,q)*dot(r,r))
    def multiply(P,Q):return [[dot(row,col) for col in zip(*Q)] for row in P]
    def combine(P,Q,a,b):return [[a*x+b*y for x,y in zip(u,v)] for u,v in zip(P,Q)]
    def check_observations():
        assert all(sum(row[i]*row[j] for row in rows)==8*int(i==j) for i in range(4) for j in range(4))
        q0,q1,q2=(1,0,0,0),(1,1,0,0),(0,1,0,0)
        P0,P1,P2=map(projector,(q0,q1,q2))
        direct=trace_product(P0,P2)
        yes=multiply(multiply(P1,P0),P1)
        identity=[[int(i==j) for j in range(8)] for i in range(8)]
        complement=combine(identity,P1,1,-1)
        no=multiply(multiply(complement,P0),complement)
        block=combine(yes,no,1,1)
        address_diagonal=[[P0[i][j]*int(i==j) for j in range(8)] for i in range(8)]
        assert all(P0[i][i]==P2[i][i]==Q(1,8) for i in range(8))
        assert sorted(P1[i][i] for i in range(8))==[0]*4+[Q(1,4)]*4
        assert (direct,trace_product(yes,P2),trace_product(no,P2),trace_product(block,P2),
                trace_product(address_diagonal,P2))==(0,Q(1,4),Q(1,4),Q(1,2),Q(1,8))
        visibility=Q(256,263)
        print('Intermediate treatment: direct / yes and final / unread block / unread address basis:',
              direct,trace_product(yes,P2),trace_product(block,P2),trace_product(address_diagonal,P2))
        print('Partial cuts at prime visibility:',trace_product(P2,combine(P0,block,visibility,1-visibility)),
              trace_product(P2,combine(P0,address_diagonal,visibility,1-visibility)))
        c=(73,15,8)
        P=projector((0,)+c)
        for i,j in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)):
            moment=sum(row[i]*row[j]*P[k][k] for k,row in enumerate(rows))/2
            q=(0,)+c
            assert moment==Q(q[i]*q[j],dot(q,q))
        for q in (q0,q1,q2,(0,67,14,7),(1,1,1,1)):
            for r in (q0,q1,q2,(0,73,15,8),(1,-1,1,-1)):
                assert trace_product(projector(q),projector(r))==overlap(q,r)

    assert threshold(A,C,(A,B,C),5088)==(649,True)
    _,waypoints=exact_trajectory()
    check_addresses(waypoints)
    check_observations()

    def compare(q):
        n=sum(x*x for x in q)
        walsh=sum(Q(x*x,n)**2 for x in q)
        octant=0
        for signs in product((-1,1),repeat=3):
            amplitude=q[0]+sum(x*s for x,s in zip(q[1:],signs))
            octant+=Q(amplitude**2,8*n)**2
        assert 8*octant+2*walsh==3
        for eta in (Q(0),Q(7,263),Q(1,2),Q(1)):
            mixing=eta*(2-eta)
            p_o=1-mixing*(1-octant)
            p_w=1-mixing*(1-walsh)
            assert 8*(1-p_o)+2*(1-p_w)==7*mixing
        return octant,walsh

    for q in product(range(-2,3),repeat=4):
        if any(q):
            compare(q)
    print('Octant/Walsh relation 8 Po + 2 Pw = 3 on 624 signed inputs')


def verify_exact_prime_path(cells, children, gain):
    """Check the rational endpoint obstruction and an exact two-leg reference."""
    from collections import Counter
    from flint import acb
    def at(coefficients, m):
        u, v, w = coefficients
        return (u*m+v)*m+w

    families = Counter()
    for frame in cells.values():
        g = frame.transpose()*frame
        norms = [tuple(map(int, (9*g[1, 1], 6*g[i, 1], g[i, i]))) for i in (0, 2)]
        families[tuple(sorted(norms))] += 1
    assert len(families) == 36
    exclusions = Counter()
    for (first, last), count in families.items():
        roots = [any(at(poly, m) % 263 == 0 for m in range(263)) for poly in (first, last)]
        if first == last:
            exclusions["equal"] += count
        elif not any(roots):
            exclusions["263"] += count
        else:
            for modulus in (8, 16, 32):
                squares = {i*i % modulus for i in range(modulus)}
                if all(263*at(first, m)*at(last, m) % modulus not in squares for m in range(modulus)):
                    exclusions[str(modulus)] += count
                    break
            else:
                assert roots.count(True) == 1
                F, G = (first, last) if roots[0] else (last, first)
                if F == (189, 60, 5):
                    assert G == (189, 96, 13)
                    multipliers = (63, 18, -63, -6, 12)
                else:
                    assert (F, G) == ((45, 60, 21), (45, 48, 13))
                    multipliers = (-15, -6, 15, 10, 4)
                u, v, y, z, constant = multipliers
                # A cubic identity is certified by four distinct evaluations.
                assert all((u*m+v)*at(F,m)+(y*m+z)*at(G,m) == constant for m in range(4))
                assert all(at(G,m)%3 == 1 for m in range(3))
                assert {at(F,m)%4 for m in range(4)} == {1,2}
                exclusions["Bezout"] += count
    assert exclusions == {"equal":8, "263":24, "8":18, "16":8, "32":2, "Bezout":4}
    print("Repeated middle turns: all 64 endpoint square classes excluded.")

    # Without the middle-tail restriction, the third complete frame changes the square test.
    def compatible(frame):
        gram = frame.transpose()*frame
        product_norm = int(gram[0,0]*gram[2,2])
        return product_norm % 263 == 0 and isqrt(product_norm//263)**2 == product_norm//263

    assert not any(compatible(frame) for frame in cells.values())
    totals = [0, 0]
    for first in cells.values():
        for second in cells.values():
            prefix = first*second
            totals[0] += compatible(prefix)
            totals[1] += sum(compatible(prefix*third) for third in cells.values())
    assert totals == [0, 12]

    def column(matrix, j):
        return tuple(int(matrix[i,j]) for i in range(3))

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    leaf = cells[0,0,0]*cells[1,2,0]*cells[1,1,1]
    A, C = column(leaf, 0), column(leaf, 2)
    address = ((0,0,0),(1,1,0),(0,0,0),(0,3,0),(0,0,0),(0,0,0),(2,1,2),(0,0,0),(0,2,2))
    location = cells[address[0]]
    for frame_word in address[1:]:
        location = location*cells[frame_word]
    B = column(location, 2)
    assert (A,B,C) == ((67,14,7), (17095,4799,202), (73,15,8))
    assert dot(A,A)*dot(C,C) == 263*318**2

    def intermediate_quotient(v):
        return Fraction(dot(A,v)*dot(v,C), dot(v,v))

    assert intermediate_quotient(B) == 16*318 == 5088
    prefix = cells[0,0,0]*children[1]
    assert min(intermediate_quotient(column(prefix,j)) for j in range(3)) == 5031
    prefix = prefix*children[2]
    assert min(intermediate_quotient(column(prefix,j)) for j in range(3)) == Fraction(195003,38) > 5088
    print("Native two-leg clock equals log(2) through prefix 0001; the 00012 minimum is 195003/38.")

    def delay(r):
        return gain/2*(arb(r.numerator)/r.denominator).log1p()

    zeros = acb.zeta_zeros(1,149)
    for depth, height, count in ((3,177,67),(4,316,148)):
        assert arb(height).zeta_nzeros().unique_fmpz() == count
        assert zeros[count-1].imag < height < zeros[count].imag
        legs, levels, distances, wrong = [], [], [], set()
        for word, initial in cells.items():
            frame = initial * cells[1,1,1]**depth
            gram = frame.transpose()*frame
            N = int(gram[0,0])

            def tangent(j):
                return Fraction(N*int(gram[j,j]), int(gram[0,j])**2)-1

            direct = delay(tangent(2))
            r, j = max((tangent(edge),edge) for edge in (1,2))
            full = delay(r)
            budget = arb(2).log()-direct
            assert budget > 0
            repetitions = floor_certified(budget/(2*full))
            leftover = budget-2*repetitions*full
            b = int(gram[0,j])
            disc = N*int(gram[j,j])-b*b
            low, high = (0,1), (1,0)
            part, level = arb(0), 0
            while level % 3 or not leftover-2*part < arb(1)/(16*height**2):
                p, q = low[0]+high[0], low[1]+high[1]
                proposed = delay(Fraction(disc*p*p, (N*q+b*p)**2))
                if 2*proposed < leftover:
                    low, part = (p,q), proposed
                else:
                    assert 2*proposed > leftover
                    high = p,q
                level += 1
            assert 0 <= leftover-2*part < arb(1)/(16*height**2)
            legs.append(2*repetitions+2*int(low[0]>0))
            levels.append(level//3)
            H = Fraction(int(gram[0,2]*gram[1,1]), int(gram[0,1]*gram[1,2]))
            if H == 1:
                continue
            t = direct + 2*repetitions*full + 2*part
            s = t + gain*(arb(H.numerator)/H.denominator).log()
            value = sum((z.imag*s).sin()-(z.imag*t).sin() for z in zeros[:count])/height
            assert value > 0 or value < 0
            distances.append(abs(value)/2)
            if (value < 0) != (H > 1):
                wrong.add(word)
        if depth == 3:
            assert not wrong and (min(legs),max(legs),min(levels),max(levels)) == (2,194,2,92)
            assert all(x > arb("0.00026496828771") for x in distances)
            assert any(x < arb("0.00026496828772") for x in distances)
        else:
            assert wrong == {(0,0,3),(2,2,3),(3,3,1)}
            assert (min(legs),max(legs),min(levels),max(levels)) == (4,330,3,357)
        print("Single-trajectory prime reference at", height, "prefix legs", min(legs), max(legs),
              "final-ray frames", min(levels), max(levels), "inverted signs", sorted(wrong))


def verify_inherited_turns(cells, gain):
    """Resolve the sign of an inherited turn from two complete frame words."""
    from flint import acb
    from collections import Counter

    def signed_residual(matrix):
        gram = matrix.transpose()*matrix
        return int(gram[0, 2]*gram[1, 1] - gram[0, 1]*gram[1, 2])

    def sign(value):
        return (value > 0) - (value < 0)

    rows = {}
    for word, frame in cells.items():
        gram = frame.transpose()*frame
        rows[word] = (signed_residual(frame), int(gram[0, 1]), int(gram[1, 1]), int(gram[1, 2]))
    transitions = Counter()
    outcomes = {suffix: set() for suffix in cells}
    for parent, frame in cells.items():
        initial = sign(rows[parent][0])
        for suffix, following in cells.items():
            final = sign(signed_residual(frame*following))
            transitions[initial, final] += 1
            outcomes[suffix].add(final)
    table = [[transitions[i, j] for j in (-1, 0, 1)] for i in (-1, 0, 1)]
    assert table == [[268, 2, 242], [177, 13, 130], [428, 8, 2828]]
    remaining = [suffix for suffix, signs in outcomes.items() if not {-1, 1} <= signs]
    assert len(remaining) == 8 and all(outcomes[suffix] == {1} for suffix in remaining)
    for suffix in remaining:
        assert any(signed_residual(first*second*cells[suffix]) < 0
                   for first in cells.values() for second in cells.values())
    print("Ordered frame transitions for negative, zero and positive turns:", table)

    # D controls the first nonzero term of log H_m after m middle frames.
    slopes = {word: Fraction(j, 9*n*n) for word, (j, a, n, c) in rows.items()}
    # The reciprocal of H_m-1 is a quadratic for every non-right turn.
    from itertools import combinations
    profiles = {(Fraction(9*n*n, j), Fraction(3*n*(a+c), j), Fraction(a*c, j))
                for j, a, n, c in rows.values() if j}
    assert len(profiles) == 29
    for m in range(1, 10):
        assert len({u*m*m+v*m+w for u, v, w in profiles}) == len(profiles)
    cubic = []
    for left, right in combinations(profiles, 2):
        u, v, w = (a-b for a, b in zip(left, right))
        shifted = (u, 20*u+v, 100*u+10*v+w)
        assert shifted[-1] and (min(shifted) >= 0 or max(shifted) <= 0)
        if u == 0:
            cubic.append(abs(v)/left[0]**2)
    assert sorted(cubic) == [Fraction(1, 6534), Fraction(1, 2916)]
    print("Exact inherited clock profiles including zero:", len(profiles)+1,
          "closest cubic coefficient:", min(cubic))
    ratios = sorted({36*abs(slope) for slope in slopes.values() if slope})
    assert len(ratios) == 25 and (ratios[0], ratios[-1]) == (Fraction(4, 441), 1)
    factors = [arb(q.numerator)/q.denominator for q in ratios]

    def profile(x):
        return 2*(x/2).sin()**2/x

    def derivative_numerator(x):
        return x*x.sin()+x.cos()-1

    lo, hi = arb(28), arb(2824)/100
    assert 17*arb.pi()/2 < lo < hi < 9*arb.pi()
    assert derivative_numerator(lo) > 0 > derivative_numerator(hi)
    for _ in range(100):
        middle = (lo+hi)/2
        derivative = derivative_numerator(middle)
        if derivative > 0:
            lo = middle
        else:
            assert derivative < 0
            hi = middle
    optimum = lo.union(hi)
    worst = profile(optimum)
    assert all(profile(q*optimum) > worst for q in factors[:-1])
    assert 2/(arb(2824)/100) < worst

    # |profile'| <= 1/2. One factor suffices to exclude a whole interval.
    unchecked = [(arb(0), arb(28))]
    leaves = 0
    while unchecked:
        left, right = unchecked.pop()
        mid, radius = (left+right)/2, (right-left)/2
        if any(profile(q*mid) + q*radius/2 < worst for q in factors):
            leaves += 1
        else:
            assert radius > arb("1e-7")
            unchecked.extend([(left, mid), (mid, right)])
    assert leaves == 123
    amplitude = arb(2).log()/(2*arb.pi()*arb(2).sqrt())
    noise_radius = amplitude*worst/2
    assert arb("0.00276237549") < noise_radius < arb("0.00276237550")
    print("Optimal scaled observation height and limiting sign noise radius:",
          (36*optimum/gain).str(15), noise_radius.str(15))

    def first_native_setting(gram, edge, height):
        n, b = int(gram[1, 1]), int(gram[1, edge])
        disc = n*int(gram[edge, edge])-b*b
        target = Fraction(7, 256)
        if Fraction(disc, b*b) <= target:
            return None
        lower, upper = (0, 1), (1, 0)
        lower_tangent = Fraction(0)
        tolerance = arb(1)/(16*height*height)
        depth = 0
        while True:
            if depth % 3 == 0:
                ratio = (1+target)/(1+lower_tangent)
                gap = gain/2*(arb(ratio.numerator)/ratio.denominator).log()
                if gap < tolerance:
                    return depth, edge, gap
                assert gap > tolerance
            p, q = lower[0]+upper[0], lower[1]+upper[1]
            tangent = Fraction(disc*p*p, (n*q+b*p)**2)
            if tangent < target:
                lower = p, q
                lower_tangent = tangent
            else:
                assert tangent > target
                upper = p, q
            depth += 1

    zeros = acb.zeta_zeros(1, 149)
    for depth, expected_count in ((3, 67), (4, 148)):
        height = floor_certified(36*optimum*depth**2/gain)
        assert arb(height).zeta_nzeros().unique_fmpz() == expected_count
        assert zeros[expected_count-1].imag < height < zeros[expected_count].imag
        ordinates = [zero.imag for zero in zeros[:expected_count]]

        def sine(delay):
            return sum((gamma*delay).sin() for gamma in ordinates)/height

        reference = sine(arb(2).log())
        wrong = set()
        measured = {}
        distinct = {}
        for word, (j, a, n, c) in rows.items():
            if not j:
                continue
            gap = Fraction(j, (a+3*depth*n)*(c+3*depth*n))
            if gap not in distinct:
                correction = gain*(arb(gap.numerator)/gap.denominator).log1p()
                distinct[gap] = sine(arb(2).log()+correction)-reference
            measured[word] = distinct[gap]
            assert measured[word] > 0 or measured[word] < 0
            if (measured[word] < 0) != (j > 0):
                wrong.add(word)
        if depth == 3:
            assert height == 177 and not wrong
            half_distances = [abs(value)/2 for value in measured.values()]
            assert all(q > arb("0.00026470828691") for q in half_distances)
            assert any(q < arb("0.00026470828692") for q in half_distances)
        else:
            assert height == 316 and wrong == {(0, 0, 3), (2, 2, 3), (3, 3, 1)}
        print("Finite inherited cut at", height, "positive ordinates", expected_count,
              "addresses with inverted sine sign", sorted(wrong))

        native_wrong, native_depths, native_distances = set(), [], []
        for word, (j, a, n, c) in rows.items():
            gram = cells[word].transpose()*cells[word]
            choices = [first_native_setting(gram, edge, height) for edge in (0, 2)]
            level, edge, gap = min((entry for entry in choices if entry is not None),
                                   key=lambda entry: entry[:2])
            native_depths.append(level//3)
            if not j:
                continue
            ratio = Fraction(j, (a+3*depth*n)*(c+3*depth*n))
            adjustment = gain*(arb(ratio.numerator)/ratio.denominator).log1p()
            ref = arb(2).log()-gap
            output = sine(ref+adjustment)-sine(ref)
            assert output < 0 or output > 0
            native_distances.append(abs(output)/2)
            if (output < 0) != (j > 0):
                native_wrong.add(word)
        assert native_wrong == wrong
        assert (min(native_depths), max(native_depths)) == (5, 20 if depth == 3 else 21)
        if depth == 3:
            assert all(x > arb("0.00026601633434") for x in native_distances)
            assert any(x < arb("0.00026601633435") for x in native_distances)
        print("Native lower reference at", height, "additional frame range",
              min(native_depths), max(native_depths), "inverted signs", sorted(native_wrong))


def verify_clock_splices(cells, gain):
    """Compare a direct reading with the two edges meeting at the middle vertex."""
    corrections = {}
    for word, matrix in cells.items():
        gram = matrix.transpose() * matrix
        denominator = int(gram[0, 1] * gram[1, 2])
        numerator = int(gram[0, 2] * gram[1, 1])
        assert denominator > 0 and numerator > 0
        corrections[word] = Fraction(numerator, denominator)
    equal = {word for word, ratio in corrections.items() if ratio == 1}
    assert equal == {(1, 0, 0), (1, 0, 1), (1, 1, 1), (1, 2, 1), (1, 2, 2)}
    assert sum(ratio < 1 for ratio in corrections.values()) == 8
    assert sum(ratio > 1 for ratio in corrections.values()) == 51
    assert min(corrections.values()) == Fraction(162, 169)
    assert max(corrections.values()) == Fraction(10, 9)
    print("Two-leg reading minus direct reading: 8 negative, 5 zero, 51 positive.",
          "Ratio range:", min(corrections.values()), max(corrections.values()))

    # Powers of 8 + 3 sqrt(7) give primitive rational directions with residual one.
    u, v = 1, 0
    slope_loss = Fraction(1799, 263)
    for _ in range(5):
        u, v = 8*u + 21*v, 3*u + 8*v
        n, k = 16*u, 7*v
        assert u*u - 7*v*v == 1
        assert Fraction(7, 256)*n*n - k*k == 7
        direct_tangent = Fraction(k*k, n*n + 1)
        normalized = (1 + direct_tangent) / (1 + Fraction(7, 256))
        assert normalized == 1 - slope_loss / (n*n + 1)
    loss = arb(slope_loss.numerator) / slope_loss.denominator
    height = floor_certified(2*arb.pi()*n*n / (gain*loss))
    direct = height*gain/2*(-loss / (n*n + 1)).log1p()
    split = direct + height*gain*(arb(1)/(n*n)).log1p()
    assert abs(direct + arb.pi()) < arb("1e-10")
    assert abs(split + arb.pi()*1273/1799) < arb("1e-10")
    print("Prime-2 Pell example, fifth return: height", height,
          "scaled detunings", direct.str(12), split.str(12))

    zero_frame = cells[(0, 0, 0)]
    accumulated = zero_frame
    for depth in range(1, 9):
        gram = accumulated.transpose() * accumulated
        ratio = Fraction(int(gram[0, 2] * gram[1, 1]), int(gram[0, 1] * gram[1, 2]))
        z = Fraction(1, 9*depth*depth)
        assert ratio == 1 + z
        step = arb(z.numerator) / z.denominator
        error = step - step.log1p()
        assert step**2/(2*(1+step)) < error < step**2/2
        accumulated = accumulated * zero_frame
    print("Repeated 000 frames: exact Gram ratio 1 + 1/(9m^2) through eight commits.")

    # Resolve the sign of the centered prime-weighted linearization error.
    limit = 1_000_000
    primes = prime_table(limit)
    cutoffs = (523, 5000)
    partials = [arb(0), arb(0)]
    for p in range(2, limit + 1):
        if not primes[p]:
            continue
        n = p
        log_p = arb(p).log()
        while n <= limit:
            if n > cutoffs[0]:
                z = arb(1)/(9*n*n)
                weighted = log_p*(z - z.log1p())
                partials[0] += weighted
                if n > cutoffs[1]:
                    partials[1] += weighted
            n *= p
    end = arb(limit)
    log_end = end.log()
    a = arb(7)/2
    integral = (log_end**2 + 2*log_end/a + 2/a**2)/a
    error = arb(7)/(8*162)*end**(-a)*(log_end**2 + 4*integral)
    main = arb(1)/(486*end**3)
    lower = main - arb(1)/(10935*end**5) - error
    upper = main + error
    brackets = (("0.95748604", "0.95748606"), ("1.0000395", "1.0000399"))
    for cutoff, partial, (low, high) in zip(cutoffs, partials, brackets):
        normalize = 486*cutoff**3
        assert arb(low) < (partial + lower)*normalize
        assert (partial + upper)*normalize < arb(high)
        print("Prime-weighted linearization tail divided by its main term at",
              cutoff, "lies between", low, "and", high)

    # Integer numerator for the (-- -, -- +) bilateral gate on the pure slice.
    from flint import fmpz_mat
    gate_columns = fmpz_mat([[2, -2, 2], [2, 2, -2], [2, 2, 2], [2, -2, -2]])
    inputs = cells[(3, 0, 0)]
    outputs = gate_columns * inputs
    assert all(int(value) % 4 == 0 for value in outputs.entries())
    full_gram = outputs.transpose() * outputs
    assert full_gram == 16 * (inputs.transpose() * inputs)
    buffer = fmpz_mat([[outputs[i, j] for j in range(3)] for i in (1, 2, 3)])
    projected = buffer.transpose() * buffer
    assert corrections[(3, 0, 0)] == Fraction(14, 13)
    assert projected[0, 2]*projected[1, 1] == projected[0, 1]*projected[1, 2] > 0
    print("Integral gate at 300: transported slice ratio 14/13, fixed imaginary slice 1.")


def verify_joint_prime_heights(cells, orbits, gain, target):
    """Sweep integer spectral heights for lower endpoint readings from all children."""
    from collections import defaultdict

    cap = 10**12
    readings = {word: [set(), set()] for word in cells}
    fields = defaultdict(dict)
    for (word, other), (period, matrix) in orbits.items():
        gram = cells[word].transpose() * cells[word]
        norm, mixed = int(gram[1,1]), int(gram[1,other])
        disc = norm * int(gram[other,other]) - mixed**2
        field = 7*disc
        for p in range(2, isqrt(field)+1):
            while field % (p*p) == 0:
                field //= p*p
        fields[word][other] = (field, period, int(matrix[0,0]+matrix[1,1]))

        low, high = (0,1), (1,0)
        lower_r = Fraction(0)
        delay_gap = arb(2).log()
        depth = 0
        while cap*delay_gap > arb("0.01"):
            readings[word][0].add(lower_r)
            if depth % 3 == 0:
                readings[word][1].add(lower_r)
            p,q = low[0]+high[0], low[1]+high[1]
            r = Fraction(disc*p*p, (norm*q+mixed*p)**2)
            if r < target:
                low = p,q
                lower_r = r
                ratio = (1+target)/(1+r)
                delay_gap = gain/2 * (arb(ratio.numerator)/ratio.denominator).log()
            else:
                assert r > target
                high = p,q
            depth += 1
        assert cap*delay_gap < arb("0.011")

    probes = {}
    for word, protocols in readings.items():
        probes[word] = []
        for tangents in protocols:
            gaps = []
            for r in sorted(tangents):
                ratio = (1+target)/(1+r)
                gaps.append(gain/2 * (arb(ratio.numerator)/ratio.denominator).log())
            probes[word].append(gaps)

    def allowed(protocol, tolerance):
        common = [(15,cap)]
        pi = arb.pi()
        for protocols in probes.values():
            intervals = []
            for gap in protocols[protocol]:
                left = int(((pi-tolerance)/gap).ceil().unique_fmpz())
                right = int(((pi+tolerance)/gap).floor().unique_fmpz())
                if left <= right:
                    intervals.append((left,right))
            merged = []
            for left,right in sorted(intervals):
                if merged and left <= merged[-1][1]+1:
                    merged[-1] = merged[-1][0], max(right,merged[-1][1])
                else:
                    merged.append((left,right))
            result = []
            i = j = 0
            while i < len(common) and j < len(merged):
                left = max(common[i][0], merged[j][0])
                right = min(common[i][1], merged[j][1])
                if left <= right:
                    result.append((left,right))
                stop1, stop2 = common[i][1], merged[j][1]
                if stop1 <= stop2:
                    i += 1
                if stop2 <= stop1:
                    j += 1
            common = result
            if not common:
                break
        return common

    for protocol, floor, height in [(0,185315007,3112689), (1,234308204,523)]:
        assert allowed(protocol, arb(floor)/10**8) == []
        assert allowed(protocol, arb(floor+1)/10**8) == [(height,height)]
        print("Joint integer height protocol", protocol, "unique optimum", height,
              "worst detuning bracket in 1e-8 units", floor, floor+1)
    verify_committed_spectrum(probes)
    verify_synchronized_return_height(fields)


def verify_committed_spectrum(probes):
    """Evaluate the actual sharp-cutoff complex zero sum at the best commit height."""
    from flint import acb

    height = 523
    count = int(arb(height).zeta_nzeros().unique_fmpz())
    zeros = acb.zeta_zeros(1,count)
    assert count == 286 and zeros[-1].imag < height < acb.zeta_zero(count+1).imag
    prime = arb(2).log()
    def read(delay):
        return sum((acb(0,z.imag*delay).exp() for z in zeros), acb(0))/height

    gain = 2*prime/(arb(263)/256).log()
    def split_delay(delay):
        r = (2*delay/gain).exp()-1
        return delay-gain*((4+2*r)/(4+r)).log()
    assert arb("0.34542079") < split_delay(prime) < arb("0.34542081")
    values = {}
    split_values = {}
    phases = []
    for word, protocols in probes.items():
        candidates = protocols[1]
        gap = min(candidates, key=lambda g: float(abs(arb.pi()-height*g)))
        assert all(g is gap or abs(arb.pi()-height*gap) < abs(arb.pi()-height*g) for g in candidates)
        values[word] = read(prime-gap)
        split_values[word] = read(split_delay(prime-gap))
        phases.append(-height*gap)
    assert sum(v.real > 0 for v in values.values()) == 30
    assert sum(v.real < 0 for v in values.values()) == 34
    assert all(arb("0.00313025") < v.imag < arb("0.05742475") for v in values.values())
    assert values[3,0,0].imag < arb("0.00313027")
    assert values[0,1,1].imag > arb("0.05742473")
    reference = read(prime-arb.pi()/height)
    assert arb("0.00295684") < reference.real < arb("0.00295686")
    assert arb("0.04904885") < reference.imag < arb("0.04904887")
    assert all(v.imag > 0 for v in split_values.values())
    witness = abs(values[3,0,0]-split_values[3,0,0])
    assert witness < arb("0.00649601524886")
    assert all(abs(direct-split) > arb("0.00649601524885")
               for direct in values.values() for split in split_values.values())
    print("Same-path complex readout distance at 523:", witness.str(15))
    verify_quadrature_sign_margin(height, zeros, phases)
    print("Committed height 523, 286 zeros, real signs 30 positive/34 negative;",
          "64 positive imaginary parts; ideal-delay finite sum", reference.str(12))


def verify_quadrature_sign_margin(height, zeros, phases):
    """Enclose the first sign loss under a continuous additive delay perturbation."""
    prime = arb(2).log()
    ordinates = [z.imag for z in zeros]
    curvature = sum((g/height)**2 for g in ordinates)/height

    def value_and_slope(phase):
        delay = prime + phase/height
        value, slope = arb(0), arb(0)
        for g in ordinates:
            sine, cosine = (g*delay).sin_cos()
            value += sine
            slope += g/height*cosine
        return value/height, slope/height

    intervals = [(arb("-6.3"), arb("-0.01"))]
    while intervals:
        left, right = intervals.pop()
        center, radius = (left+right)/2, (right-left)/2
        value, slope = value_and_slope(center)
        if value - abs(slope)*radius - curvature*radius**2/2 > 0:
            continue
        assert radius > arb("1e-9")
        intervals.extend([(left,center),(center,right)])
    lo,hi = arb("0.00551843040"), arb("0.00551843041")
    assert value_and_slope(0)[1] + curvature/100 < 0
    assert value_and_slope(lo)[0] > 0 > value_and_slope(hi)[0]
    rightmost = phases[0]
    for c in phases[1:]:
        rightmost = rightmost.max(c)
    margin_lo = (lo-rightmost)/height
    margin_hi = (hi-rightmost)/height
    assert all(c-height*margin_hi > arb("-6.3") for c in phases)
    assert arb("0.00153734") < margin_lo < margin_hi < arb("0.00153735")
    print("Sharp joint additive delay radius for positive quadrature:",
          margin_lo.str(14), margin_hi.str(14))


def verify_synchronized_return_height(fields):
    """Check the supplied simultaneous return indices using only traces and log heights."""
    certificates = {
        7: (42,487049302784764854902809467159480727664149610957297768301577607),
        21: (21,143442502658805088622369158787379074946068562300513686450108780),
        35: (42,136050663394234039967221744333991052128046755433282935009060768),
        77: (3,1440252394511163010532704566716445012824004351521484932609448720),
        91: (42,41854548821698233180360442298028601588070355481642229389184777),
        119: (42,246043921677694239052122219948929892430683147513724303073530977),
        133: (3,61057264003811446037111525512543662738428854128945639911167797),
        301: (3,62727410176597131017567292636925372862892749396888433436805236),
    }
    forced = {next(iter(labels)) for cell in fields.values()
              if len(labels := {v[0] for v in cell.values()}) == 1}
    assert forced == set(certificates)
    groups = {d: [] for d in certificates}
    for cell in fields.values():
        period,d,other,trace = min((p,d,j,tr) for j,(d,p,tr) in cell.items() if d in groups)
        groups[d].append((period,trace))

    def traces(trace, count):
        prev, current = 2, trace
        for i in range(1,count+1):
            yield i,current
            prev,current = current,trace*current-prev

    with ctx.workprec(1024):
        periods = []
        for d,(power,multiplier) in certificates.items():
            base = 57598 if d == 119 else min(tr for _,tr in groups[d])
            target_trace = dict(traces(base,power))[power]
            for digits,tr in groups[d]:
                k, = (i for i,t in traces(tr,power) if t == target_trace)
                assert digits*k % 3 == 0
            lam = (arb(base)+(arb(base)**2-4).sqrt())/2
            periods.append(2*power*multiplier*lam.log())
        x = periods[0]
        gain = 2*arb(2).log()/(arb(263)/256).log()
        log_height = x + (arb.pi()/(14*gain/263)).log()
        eps = arb("1e-12")
        assert log_height > 40 and all(t > 40 for t in periods) and (-arb(40)).exp() < eps
        low, high = (1-eps)/(1+eps)**2, 1/(1-eps)
        bound = arb(0)
        for period in periods:
            phase = arb.pi()*(x-period).exp()
            bound = bound.max(abs(phase*low-arb.pi())).max(abs(phase*high-arb.pi()))
        assert bound < arb("0.00000295")
        print("Common log height", log_height.str(14), "64-cell detuning error bound", bound.str(14))


def verify_native_address_tapes(tapes):
    """Execute the 13 signed quaternion instructions specified in Quantum Geometry §30.10."""
    def multiply(q, r):
        a,b,c,d = q
        e,f,g,h = r
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)

    def conj(q):
        return (q[0], -q[1], -q[2], -q[3])

    def scale(k, q):
        return tuple(k*x for x in q)

    letters = [(1,2,0,0),(1,0,2,0)]
    blocks = [multiply(x,y) for x,y in product(letters, repeat=2)]
    stages = [3,7,11,13]
    instructions = [(scale(stages[i+1],conj(u)), 25*stages[i])
                    for i in range(3) for u in blocks]
    instructions.append(((3,0,0,0),13))

    def prepare(digits):
        q=(3,0,0,0)
        for d in reversed(digits):
            q=multiply(q,blocks[d])
        return q

    def execute(q):
        trace = []
        while True:
            gates = []
            for index,(num,den) in enumerate(instructions,1):
                prod=multiply(q,num)
                if all(x%den == 0 for x in prod):
                    gates.append((index,tuple(x//den for x in prod)))
            if not gates:
                assert q == (3,0,0,0)
                return trace
            assert len(gates)==1
            j,q=gates[0]
            trace.append(j)
            assert len(trace)<=92

    assert prepare((0,1,2)) == (-321,-72,108,144)
    assert execute(prepare((0,1,2))) == [1,6,11,13]
    max_bits = 0
    for digits in tapes:
        initial = prepare(digits)
        trace = execute(initial)
        assert len(digits) == 69 and len(trace) == 92 and trace[3::4] == [13]*23
        assert tuple((j-1) % 4 for j in trace if j != 13) == digits
        max_bits = max(max_bits, max(abs(x).bit_length() for x in initial))
    assert len(tapes) == 64 and max_bits == 162
    print("Native address tapes: 64 initial cells, 23 frames, 92 unique transitions, maximum initial component bits", max_bits)


def verify_aperture_gains(gamma, threshold):
    """Use the first crossing of the first-zero-only response."""
    first_crossing = (1-threshold).acos()/gamma
    broad = (arb(10)/9).log()
    narrow = (arb(126)/121).log()/2
    assert first_crossing < arb("0.15256548578")
    assert arb("1.37446") < first_crossing/broad < arb("1.37448")
    assert arb("7.15286") < first_crossing/narrow < arb("7.15288")
    assert arb("6.57880") < arb(2).log()/broad < arb("6.57882")
    assert arb("34.23678") < arb(2).log()/narrow < arb("34.23681")
    print("First compatibility gains", (first_crossing/broad).str(10), (first_crossing/narrow).str(10))


def verify_common_drift(outputs, markers, pairs):
    """Certify the exact ray margins after two bracketed scalar references."""
    from flint import fmpq_poly

    retained = [(i, j, abs(y - u))
                for i, j in pairs
                for (y, z), (u, v) in [(outputs[i], outputs[j])]
                if y - z == u - v]
    assert len(retained) == 104
    equal_slope = [(i, j, gap) for i, j, gap in retained
                   if markers[i][0] == markers[j][0]]
    assert len(equal_slope) == 6 and min(gap for _, _, gap in equal_slope) == 2
    # A symbol 3 doubles the dyadic index of the suffix. Its parity separates
    # every equal-slope pair left by the integer contrast y-z.
    words = list(product(range(4), repeat=3))
    assert all((words[i].count(3) - words[j].count(3)) % 2 == 1
               for i, j, _ in equal_slope)
    n = fmpq_poly([3, 1])
    # Test the smallest and largest sets in the final, nested regime.
    full_gap = max(gap for _, _, gap in retained)
    regimes = [(0, 8*n+9, 1, 1), (1, 2*(4*n+13)*(3*n+8), n+5, 1),
               (2, 2*(2*n+3)*(3*n+5), 1, 2), (full_gap, 2*(2*n+3)*(3*n+5), 1, 2)]
    for limit, denominator, numerator, ties in regimes:
        admitted = [(markers[i], markers[j]) for i, j, gap in retained if gap <= limit]
        assert verify_radius_polynomial(admitted, n, denominator, numerator) == ties
    print("Common scalar drift: 104 residual address pairs, 6 equal transverse slopes, "
          "critical offsets 1/2 and 1")


def verify_two_cut_radius(mask, pairs):
    """Certify the minimum for every n=3h using polynomials in n-3."""
    from flint import fmpq_poly

    n = fmpq_poly([3, 1])
    inverse_radius = (2*n+3)*(4*n+9)/3 if mask == (0, 1) else 8*n+9
    assert verify_radius_polynomial(pairs, n, inverse_radius) == 1


def verify_radius_polynomial(pairs, n, radius_denominator, radius_numerator=1):
    from flint import fmpq

    matches = 0
    for (p, t), (q, u) in pairs:
        p, t, q, u = (fmpq(x.numerator, x.denominator) for x in (p, t, q, u))
        d, e = n+t, n+u
        target = 2*radius_numerator*d*e
        signed = [radius_denominator*(a*e-b*d) for a,b in zip((1,p,1-p),(1,q,1-q))]
        # Nonnegative coefficients certify the inequality for every nonnegative shift.
        excesses = [sign*x-target for x in signed for sign in (-1, 1)]
        if any(e[0] > 0 and all(c >= 0 for c in e.coeffs()) for e in excesses):
            continue
        assert any(x in (target, -target) for x in signed)
        assert all(c >= 0 for x in signed for slack in (target+x, target-x)
                   for c in slack.coeffs())
        matches += 1
    return matches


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

    verify_registered_gate_cuts(records)
    verify_corner_prefix_radius(records)
    verify_cyclic_prefix_radius(children, records)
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


def verify_hidden_pivot_readout(children,prime_power_atoms,floor_certified):
    from fractions import Fraction as Q
    from math import comb
    from flint import arb,ctx

    def dot(a,b):
        return sum(i*j for i,j in zip(a,b))

    def cells(matrix):
        a,b,c=[tuple(int(matrix[i,j]) for i in range(3)) for j in range(3)]
        u=tuple(i+j for i,j in zip(a,b))
        aa,bb=dot(a,a),dot(b,b)
        ab=dot(a,b)
        sqA,sqB=arb(aa).sqrt(),arb(bb).sqrt()
        alpha,beta,gamma=dot(u,u),dot(u,c),dot(c,c)
        det=int(matrix.det())
        k=1+ab/(sqA*sqB)
        normrow=k*(k+2)
        factor=arb(det**2)/(aa*bb-ab**2)
        def reading(t):
            v=tuple(i+t*j for i,j in zip(u,c))
            norm=arb(dot(v,v)).sqrt()
            first=k+(dot(a,v)/sqA+dot(b,v)/sqB)/norm
            second=t*det/(sqA*sqB*norm)
            h=(first**2+second**2)/(2*normrow)
            F=(first+second)**2/(2*(first**2+second**2))
            x=factor*(t/norm)**2
            assert h>=k/(2*(k+2)) and h<1
            return x,h,F
        def curve(x):
            t=alpha/((beta**2+alpha*(factor/x-gamma)).sqrt()-beta)
            return reading(t)[2]
        return reading,curve

    with ctx.workprec(152):
        for w in ((0,0,0),(0,1,2)):
            matrix=children[w[0]]*children[w[1]]*children[w[2]]
            reading,curve=cells(matrix)
            low=reading(arb(1)/2)
            high=reading(arb(2))
            for k in [16,128]:
                program=[]
                for j in range(k+1):
                    z=arb(j)/k
                    # Each count has one t-independent response; clamp to the enlarged window.
                    if z<low[0]:
                        value=low[2]
                    elif z>high[0]:
                        value=high[2]
                    else:
                        value=curve(z)
                    program.append(value)
                x,h,ideal=reading(arb(5)/4)
                mean=sum(comb(k,j)*x**j*(1-x)**(k-j)*v for j,v in enumerate(program))
                print('Hidden bare pivot', ''.join(map(str,w)),k,'binary normal probes: mean',mean.str(12),'target',ideal.str(12))
            G=(arb(16385)/16384)**4096
            for X in (4096,65536):
                mass=marked=success=joint=path=ref=detour=arb(0)
                for atom,raw in prime_power_atoms(X,floor_certified(X*G)):
                    weight=atom*raw
                    x,h,F=reading(arb(atom)/X)
                    mass+=weight
                    marked+=weight*F
                    success+=weight*h
                    joint+=weight*h*F
                    # Relative drift has cosine 1-2*x at this atom.
                    y=(2*F-1)/(1+(1-(2*F-1)**2).sqrt())
                    cosine=1/(1+y*y).sqrt()
                    flag=(1-cosine)/4
                    control=x/2
                    observed=flag+cosine*control
                    assert observed-control<=flag<=observed
                    path+=weight*flag
                    ref+=weight*control
                    detour+=weight*observed
                naive=joint/success
                target=marked/mass
                correction=naive-target
                assert not correction.contains(0)
                assert detour-ref<=path<=detour
                print('Direct versus detour prime window',X,''.join(map(str,w)),'ideal swap flag',(path/mass).str(12),'raw total',path.str(12))
                print('Coherent pivot rail',X,''.join(map(str,w)),'target',target.str(12),'herald mean',(success/mass).str(12),'fresh-atom selection bias',correction.str(10))
    # Root a=e1, b=e2 and oriented rational pivot (2,2,1)/3.
    # T/2 is a rational contraction (largest row length sqrt(3)/2).
    first,second=Q(1)+Q(4,3),Q(1,3)
    h=(first**2+second**2)/8
    prob=(first+second)**2/(2*(first**2+second**2))
    assert h==Q(25,36) and prob==Q(16,25)
    # Same endpoints, direct versus detour (distinct from the two orientations).
    with ctx.workprec(148):
        cosine=arb(7)/arb(50).sqrt()
        distance=((1-cosine)/2).sqrt()
        success=(1+distance)/2
        flag=(1-cosine)/4
        assert Q(2,3)**2-(1-Q(2,3)**2)==Q(-1,9)
        assert 0<flag<distance and (distance**2-2*flag).contains(0)
        print('Root direct versus two-leg arc: calibrated success',success.str(13),'common-phase swap flag',flag.str(13))
    print('Root coherent pivot [2:2:1]: rational herald 25/36, conditional success 16/25.')


def verify_inherited_berry_density(children):
    from collections import Counter
    from fractions import Fraction
    from itertools import product
    from math import gcd,isqrt
    from flint import arb,ctx

    def squarefree(number):
        outside=1
        prime=2
        while prime*prime<=number:
            while number%(prime*prime)==0:
                outside*=prime
                number//=prime*prime
            prime+=1
        return outside,number

    def dot(left,right):
        return sum(x*y for x,y in zip(left,right))

    def profile(matrix,n,m):
        a,b,c=[tuple(int(matrix[i,j]) for i in range(3)) for j in range(3)]
        point=tuple(m*(x+y)+n*z for x,y,z in zip(a,b,c))
        aa,bb,vv=[dot(v,v) for v in (a,b,point)]
        scalar=n*int(matrix.det())
        coeff=Counter()
        for factor,weight in [(aa*bb*vv,1),(vv,dot(a,b)),(aa,dot(b,point)),(bb,dot(point,a))]:
            outside,inside=squarefree(factor)
            coeff[inside]+=weight*outside
        coeff=+coeff
        # Both the density and its scalar observer probabilities have exact tests.
        # The vectors are the coefficients of 2 det S and S^2 + det^2.
        denominator=Counter({1:scalar**2})
        for u,cu in coeff.items():
            for v,cv in coeff.items():
                g=gcd(u,v)
                denominator[(u//g)*(v//g)]+=cu*cv*g
        numerator={key:2*scalar*val for key,val in coeff.items()}
        rational=all(numerator.get(u,0)*denominator[1]==numerator.get(1,0)*val for u,val in denominator.items()) and set(numerator)<=set(denominator)
        s=sum(value*arb(key).sqrt() for key,value in coeff.items())
        half_tangent=scalar/s
        success=arb(1)/2+half_tangent/(1+half_tangent**2)
        return coeff,rational,success

    with ctx.workprec(140):
        deeper=children[2]*children[3]*children[2]*children[2]
        coeff,rational,probability=profile(deeper,5,3)
        assert coeff=={1:10502} and rational and int(deeper.det())==2
        slope=Fraction(5*int(deeper.det()),coeff[1])
        assert slope==Fraction(5,5251) and (1+slope)**2/(2*(1+slope*slope))==Fraction(6906384,13786513)
        print('Inherited rational density returns one split into the next frame: word 2322, pivot 5/3, slope 5/5251.')
        matrices={w:children[w[0]]*children[w[1]]*children[w[2]] for w in product(range(4),repeat=3)}
        all_pairs=Counter()
        for matrix in matrices.values():
            a,b,c=[tuple(int(matrix[i,j]) for i in range(3)) for j in range(3)]
            assert min(dot(a,b),dot(b,c),dot(c,a))>0
            aa,bb=dot(a,a),dot(b,b)
            all_pairs[(isqrt(aa)**2==aa)+(isqrt(bb)**2==bb)]+=1
        assert all_pairs[2]==0
        print('Three-step Berry inherited frame: rational norm counts for the first two rays',sorted(all_pairs.items()))
        for n,m in [(1,2),(1,1),(2,1)]:
            outputs={w:profile(matrix,n,m) for w,matrix in matrices.items()}
            assert not any(len(c)==1 and 1 in c for c,r,v in outputs.values())
            rational=[w for w,(c,r,v) in outputs.items() if r]
            scores=[v for _,_,v in outputs.values()]
            # Prove the complete range by comparing interval enclosures.
            low=outputs[(0,1,2)][2]
            high=outputs[(0,0,0)][2]
            amin=[w for w,(_,_,x) in outputs.items() if (x-low).contains(0)]
            amax=[w for w,(_,_,x) in outputs.items() if (x-high).contains(0)]
            assert all((x-low).contains(0) or x>low for x in scores)
            assert all((x-high).contains(0) or x<high for x in scores)
            # Certify ties by exact equality of S/det coefficient vectors separately below.
            def exact_tie(words):
                base=None
                for w in words:
                    vals=outputs[w][0]
                    volume=n*int(matrices[w].det())
                    ratios={i:Fraction(c,volume) for i,c in vals.items()}
                    if base is None:
                        base=ratios
                    assert base==ratios
            exact_tie(amin)
            exact_tie(amax)
            print('Rational pivot',str(Fraction(n,m)),'rational direction probabilities',len(rational),'min and max success',low.str(13),high.str(13),'multiplicities',len(amin),len(amax))
            assert not rational


def verify_octant_rational_probabilities(children):
    from collections import Counter
    from itertools import product
    from math import isqrt
    from flint import fmpz_poly

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    def square(n):
        return isqrt(n)**2==n

    def positive_rational_roots(p):
        assert p!=0
        return [(-int(f[0]),int(f[1])) for f,e in p.factor()[1] if f.degree()==1 and int(f[0])*int(f[1])<0]

    counts=Counter()
    t=fmpz_poly([0,1])
    for word in product(range(4),repeat=3):
        M=children[word[0]]*children[word[1]]*children[word[2]]
        a,b,c=[tuple(int(M[i,j]) for i in range(3)) for j in range(3)]
        A,B=dot(a,a),dot(b,b)
        if not square(A) and not square(B) and not square(A*B):
            counts['independent']+=1
            continue
        v=tuple(x+y+t*z for x,y,z in zip(a,b,c))
        V=dot(v,v)
        if not square(A) and not square(B):
            # A and B have the same nonsquare class. Only V square can give a mixed conjugate.
            poly=dot(a,b)*V-dot(a,v)*dot(b,v)
            roots=positive_rational_roots(poly)
            print('Shared nonsquare pair',''.join(map(str,word)),poly,roots)
            assert not roots
            counts['equal']+=1
            continue
        if not square(A):
            a,b=b,a
            A,B=B,A
        assert square(A) and not square(B)
        d,e,f=dot(a,b),dot(b,v),dot(v,a)
        # If V has the square class B the conjugation negates both sqrt(B) and sqrt(V).
        same=e*A-d*f
        # If V is square the conjugation negates sqrt(B) alone.
        isolated=(A*V)*(d*e-f*B)**2-(A*B*V-V*d*d-A*e*e+f*d*e)**2
        for case,p in [('matching',same),('isolated',isolated)]:
            print('One rational anchor',''.join(map(str,word)),case,p,positive_rational_roots(p))
            assert not positive_rational_roots(p)
        counts['one rational']+=1
    print('All positive rational pivots: irrational oriented outcome probabilities, by square class', sorted(counts.items()))
    assert counts=={'independent':54,'equal':8,'one rational':2}


def verify_inherited_prime_direction(children, prime_power_atoms, floor_certified):
    from fractions import Fraction as Q
    from math import gcd, isqrt
    from flint import arb, ctx

    def dot(a,b):
        return sum(v*w for v,w in zip(a,b))

    def first_bins(matrix,n,m,bits):
        a,b,c=[tuple(int(matrix[i,j]) for i in range(3)) for j in range(3)]
        point=tuple(m*(x+y)+n*z for x,y,z in zip(a,b,c))
        A,B,V=[dot(v,v) for v in (a,b,point)]
        D=n*int(matrix.det())
        terms=[(1,A*B*V),(dot(a,b),V),(dot(b,point),A),(dot(point,a),B)]
        # Integer inequalities enclose all radicals. Refine until both endpoints
        # choose one tangent bin, using the fixed-pair irrationality proof.
        scale=1<<bits
        precision=bits
        while True:
            unit=1<<precision
            low=high=0
            for weight,rad in terms:
                k=isqrt(rad*unit*unit)
                low+=weight*k
                high+=weight*(k+(k*k!=rad*unit*unit))
            lower=scale*D*unit//high
            upper=scale*D*unit//low
            if lower==upper:
                break
            precision*=2
        bounds=[Q(lower,scale),Q(lower+1,scale)]
        def probability(z):
            aa,bb=z.numerator,z.denominator
            value=(1+z)**2/(2*(1+z*z))
            expected=(aa*aa+bb*bb)//2 if aa%2==bb%2 else 2*(aa*aa+bb*bb)
            assert value.denominator==expected
            return value
        left,right=map(probability,bounds)
        assert 0<right-left<=Q(1,scale) and bounds[-1]<=1
        mass=sum(arb(norm).sqrt()*w for w,norm in terms)
        y=D/mass
        success=(1+y)**2/(2*(1+y**2))
        return left,right,success

    with ctx.workprec(148):
        win=(arb(16385)/16384)**4096
        for X in (4096,65536):
            atoms=list(prime_power_atoms(X,floor_certified(win*X)))
            for w in [(0,0,0),(0,1,2)]:
                matrix=children[w[0]]*children[w[1]]*children[w[2]]
                for bits in [8,12]:
                    total=lo=hi=ideal=arb(0)
                    for n,weight_per_n in atoms:
                        scale=gcd(n,X)
                        left,right,prob=first_bins(matrix,n//scale,X//scale,bits)
                        left=arb(left.numerator)/left.denominator
                        right=arb(right.numerator)/right.denominator
                        assert left<prob<right
                        weight=n*weight_per_n
                        total+=weight
                        lo+=weight*left
                        hi+=weight*right
                        ideal+=weight*prob
                    assert (hi-lo)/total<arb(1)/(2**bits)
                    print('Inherited Berry prime calibration',X,''.join(map(str,w)),bits,'mean lower',(lo/total).str(12),'ideal',(ideal/total).str(12),'upper',(hi/total).str(12),'raw ideal',ideal.str(13))


def verify_octant_base64_sampler(children):
    from fractions import Fraction as Q
    from math import isqrt

    def prefix_floor(matrix,n,m,depth):
        a,b,c=[tuple(int(matrix[i,j]) for i in range(3)) for j in range(3)]
        v=tuple(m*(x+y)+n*z for x,y,z in zip(a,b,c))
        def dot(x,y):
            return sum(i*j for i,j in zip(x,y))
        aa,bb,vv=dot(a,a),dot(b,b),dot(v,v)
        radical_terms=((1,aa*bb*vv),(dot(a,b),vv),(dot(b,v),aa),(dot(v,a),bb))
        scalar=n*int(matrix.det())
        count=64**depth
        precision=max(4,6*depth)
        while True:
            unit=1<<precision
            sl=su=0
            for weight,norm in radical_terms:
                floor=isqrt(norm*unit*unit)
                sl+=weight*floor
                su+=weight*(floor+(floor*floor!=norm*unit*unit))
            def index(den):
                num=scalar*unit
                return count*(den+num)**2//(2*(den*den+num*num))
            low,high=index(su),index(sl)
            if low==high:
                return low
            precision*=2

    for word in [(0,0,0),(0,1,2),(3,3,3)]:
        matrix=children[word[0]]*children[word[1]]*children[word[2]]
        previous=0
        digits=[]
        for depth in range(1,9):
            current=prefix_floor(matrix,1,2,depth)
            digit=current-64*previous
            assert 0<=digit<64
            digits.append(digit)
            # Of all equally likely prefixes, the preceding accepted ones have
            # 64 continuations; the one undecided prefix contributes digit more.
            assert Q(current,64**depth)-Q(previous,64**(depth-1))==Q(digit,64**depth)
            assert current+1+(64**depth-current-1)==64**depth
            previous=current
        print('Inherited scalar comparison: eight base-64 digits at pivot [2:2:1] in',''.join(map(str,word)),digits)
    assert Q(6*64,63)/(1-Q(1,8))==Q(1024,147)
    assert Q(6*64,63)/(1-Q(5,16))==Q(2048,231)
    for counts in [(1,)*8,(4,1,1,1,1,0,0,0)]:
        collision=sum(Q(x*x,64) for x in counts)
        less=sum(Q(x*y,64) for i,x in enumerate(counts) for y in counts[i+1:])
        assert less==(1-collision)/2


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
    verify_inherited_apertures(children)
    verify_octant_base64_sampler(children)
    verify_inherited_berry_density(children)
    verify_octant_rational_probabilities(children)
    verify_inherited_prime_direction(children, prime_power_atoms, floor_certified)
    verify_hidden_pivot_readout(children, prime_power_atoms, floor_certified)
    counts = Counter()
    mixed_minors = {}
    for word in product(range(4), repeat=3):
        matrix = children[word[0]] * children[word[1]] * children[word[2]]
        determinant = 2**word.count(3)
        assert matrix.det() == determinant
        gram = matrix.transpose()*matrix
        minor = int(gram[1,1]*gram[0,2]-gram[0,1]*gram[1,2])
        mixed_minors[word] = minor
        if word in ((3,1,0), (3,1,3)):
            denominator = int((gram[1,1]+gram[0,1])*(gram[1,1]+gram[1,2]))
            ratio = Fraction(denominator+minor, denominator)
            expected = {(3,1,0): Fraction(714,713), (3,1,3): Fraction(506,507)}
            assert ratio == expected[word]
        counts[tuple(int(x) for x in matrix.charpoly().coeffs())] += 1
        for frames in (1, 2, 9):
            columns = matrix**frames
            assert columns.det() == determinant**frames
            assert all(gcd(*(int(columns[i, j]) for i in range(3))) == 1
                       for j in range(3))
    assert {word for word, minor in mixed_minors.items() if minor == 0} == {
        (1,0,0), (1,0,1), (1,1,1), (1,2,1), (1,2,2)}
    assert sum(minor > 0 for minor in mixed_minors.values()) == 51
    assert sum(minor < 0 for minor in mixed_minors.values()) == 8
    print("Transported right-corner Gram minor: 51 positive, 5 zero, 8 negative.")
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
    modes.add_argument("--spectral-gate-tomography", action="store_true",
                       help="recover 64 arithmetic bins from independently bounded zeta-zero readings")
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
    elif args.spectral_gate_tomography:
        verify_gate_tomography(True)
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
