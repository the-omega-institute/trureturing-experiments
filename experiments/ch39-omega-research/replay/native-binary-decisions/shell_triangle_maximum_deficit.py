"""Maximum total exposure deficit on the 29 five-bit words targeting count 18.

From the replay directory, use python-flint 0.9.0 and run
    python3 native-binary-decisions/shell_triangle_maximum_deficit.py .

The multiplicities (3,29) and deficit bound 17 are proved separately by
shell_triangle_preselection_bits.py. The attaining menu is checked by
shell_triangle_exposure_witness.py.
"""

from bisect import bisect_right
from fractions import Fraction

from shell_triangle_exposure_witness import residual_moments
from shell_triangle_fair_budget import integer_upper
from shell_triangle_split_counts import count_margins


def partitions(total, least=1):
    """Enumerate every partition into positive deficits in increasing order."""
    if total == 0:
        yield ()
    for part in range(least, total + 1):
        for tail in partitions(total-part, part):
            yield (part,) + tail


def possible_short_tickets(short, long):
    # A passing menu needs positive total upper squared-up margin U and lower
    # signed-CP margin J. This separator is a positive linear combination.
    up_half = (Fraction('.003733')**2 - Fraction('.003731')**2)/2
    ratio = Fraction('1.04') * Fraction('0.00000001')/up_half
    def separator(pair):
        up, cp = pair
        return ratio.numerator*up + ratio.denominator*cp
    others = 2*max(map(separator, short)) + 29*max(map(separator, long.values()))
    return [ticket for ticket in short if separator(ticket) + others > 0]


def excluded_deficits(short, long):
    short = possible_short_tickets(short, long)
    pairs = sorted((u+v, j+k) for i, (u,j) in enumerate(short) for v,k in short[i:])
    up_limits = [u for u, _ in pairs]
    best_cp = [j for _, j in pairs]
    for i in reversed(range(len(best_cp)-1)):
        best_cp[i] = max(best_cp[i], best_cp[i+1])

    excluded = []
    for deficit in range(14, 18):
        for parts in partitions(deficit):
            long_tickets = [long[0]]*(29-len(parts)) + [long[d] for d in parts]
            long_up, long_cp = map(sum, zip(*long_tickets))
            for up, cp in short:
                # For the other two short tickets retain exactly the pairs
                # whose upper bound on the total U exceeds zero.
                i = bisect_right(up_limits, -up-long_up)
                if i < len(pairs) and best_cp[i]+cp+long_cp > 0:
                    raise AssertionError(('two necessary margins remain possible', parts))
        excluded.append(deficit)
    return excluded


def certify():
    moments = residual_moments(312)
    def endpoints(length, count):
        values = count_margins([(1, length, count)], moments, indices=(1, 6))
        return tuple(map(integer_upper, values))
    short = [endpoints(n,17) for n in range(17,3009)]
    # Lengths below the target have identically zero likelihood.
    short.append((0,0))
    long = {d:endpoints(3008-d,18) for d in range(18)}
    print('excluded count-18 exposure deficits', excluded_deficits(short,long))
    print('sharp maximum with the attaining witness',13)


if __name__ == '__main__':
    certify()
