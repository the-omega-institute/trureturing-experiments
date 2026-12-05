"""Check singular and doubled delay intervals of the quarter-turn frame law."""
import hashlib
import sys
from pathlib import Path
from flint import arb, arb_series, ctx


def weighted_heights(data):
    if hashlib.sha256(data).hexdigest() != '3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632':
        raise ValueError('The uncompressed zeros1 catalogue is required')
    s = arb(3)/2
    zeta = arb_series([s, 1], 2).zeta()
    norm = 1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).digamma()/2 + zeta[1]/zeta[0]
    heights = (arb(row.strip().decode(), '0.000000003') for row in data.splitlines()[:10000])
    return [(g, 2/((1+g*g)*norm)) for g in heights]


def characteristic(pairs):
    tail = (1-sum(w for _, w in pairs)).upper()
    return lambda t: sum(w*(g*t).cos() for g, w in pairs) + arb(0, tail)


def main(filename):
    ctx.prec = 150
    pairs = weighted_heights(Path(filename).read_bytes())
    full = characteristic(pairs)
    endpoints = [('182.47', '-.467', '-.454'), ('182.48', '-.515', '-.502'),
                 ('182.49', '-.548', '-.535'), ('182.50', '-.480', '-.467')]
    for point, lower, upper in endpoints:
        assert arb(lower) < full(arb(point)) < arb(upper)
    # All doubled delays, including those from the two guaranteed roots.
    coarse = characteristic(pairs[:1000])
    for i in range(300):
        cell = arb(1824700+i)/10000 + arb('.00005', '.00005')
        assert arb('.1644') < coarse(2*cell) < arb('.4103')
    print('Two root brackets verified. All doubled delays lie in (.1644, .4103).')


if __name__ == '__main__':
    main(sys.argv[1])
