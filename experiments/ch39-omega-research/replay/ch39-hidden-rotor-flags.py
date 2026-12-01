"""Certify calibrated quarter flags and the sharp gains for unconditional pair independence."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb


def flag_probability(bits, z):
    return (Q(7,16)-z, Q(1,8)+z, Q(1,16)-z, z)[sum(bits)]


def check_flags(z):
    flags = {bits: flag_probability(bits,z) for bits in product(range(2),repeat=3)}
    assert min(flags.values()) >= 0 and sum(flags.values())==1
    for i in range(3):
        assert sum(p for bits,p in flags.items() if bits[i]) == Q(1,4)
        for j in range(i):
            assert sum(p for bits,p in flags.items() if bits[i] and bits[j]) == Q(1,16)
    value = sum(p * (4**sum(bits)) * (Q(-4,3)**(3-sum(bits))) for bits,p in flags.items())
    assert value/24 == 8*(64*z-1)/81
    return value/24


def check_variable_gains():
    # Each count has a pair-product mean and a triple product for gains -1,+3.
    points = []
    for count in range(4):
        u = (3,)*count + (-1,)*(3-count)
        pairs = Q(u[0]*u[1] + u[1]*u[2] + u[2]*u[0], 3)
        points.append((pairs, u[0]*u[1]*u[2]))
    extremes = []
    for x, y in points:
        for v, w in points:
            if x < 0 < v:
                extremes.append((v*y-x*w)/(v-x)*Q(64,27*24))
    assert min(extremes)==Q(-4,9) and max(extremes)==Q(2,3)
    # Hidden role probabilities may be asymmetric on the lower endpoint.
    low = {(1,0,0):Q(3,8), (0,1,1):Q(1,8), (1,0,1):Q(1,4), (1,1,0):Q(1,4)}
    high = {(1,0,0):Q(9,32), (0,1,0):Q(9,32), (0,0,1):Q(9,32), (1,1,1):Q(5,32)}
    for law, endpoint in ((low,Q(-4,9)),(high,Q(2,3))):
        assert sum(law.values())==1 and law[1,0,0] >= Q(9,32)
        gains = {tuple(4 if bit else Q(-4,3) for bit in bits):w for bits,w in law.items()}
        for i in range(3):
            for j in range(i):
                assert sum(g[i]*g[j]*w for g,w in gains.items())==0
        assert sum(g[0]*g[1]*g[2]*w for g,w in gains.items())/24==endpoint
    assert len(set(low)|set(high)) == 7
    return min(extremes), max(extremes)


def certify(directory):
    free_low, free_high = check_variable_gains()
    assert (free_high-free_low)/384 == Q(5,1728)
    low, high = check_flags(Q(0)), check_flags(Q(1,16))
    assert (low,high) == (Q(-8,81), Q(8,27))
    assert (high-low)/384 == Q(1,972)
    source = run_path(str(directory/'ch39-three-common-readers.py'))
    weights, _, dyadic_lower = source['ordinal_inputs'](directory)
    head = sum(weights[:2])
    assert head < arb(3)/8
    assert weights[0] < arb(9)/32 and (1-weights[0])/weights[1] > 7
    tail = 1-head
    ratios = []
    for weight in weights[2:]:
        ratios.append(tail/weight)
        assert tail > arb("9.9066")*weight
        tail -= weight
    assert dyadic_lower > 32
    print("maximum common required prefix",head.str(16),
          "minimum remaining-to-next weight ratio before the infinite tail",min(ratios).str(16))
    print("quarter-success flag family, endpoints",low,high,"positive triangle parity separation",Q(1,972))
    print("unconditional visible pair independence, endpoints",free_low,free_high,
          "positive triangle parity separation",Q(5,1728))


if __name__ == "__main__":
    certify(Path(__file__).resolve().parent)
