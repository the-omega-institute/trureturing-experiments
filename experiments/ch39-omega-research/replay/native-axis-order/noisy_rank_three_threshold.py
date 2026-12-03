"""Certify the exact three-draw common-noise threshold for every binary prior."""
from math import comb, lcm

from noisy_binary_tag_all_noise import NoiseExperiment
from noisy_rank_all_priors import probability_polynomials


def multiply(a, b):
    product = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            product[i+j] += x*y
    return product


def scaled(a, scale):
    return [v*scale for v in a]


def check():
    experiment = NoiseExperiment(3)
    words = range(8)
    distances = [tuple((y ^ clean).bit_count() for clean in words) for y in words]
    parity = probability_polynomials(experiment, (0, 26, 6), distances)
    high, low = parity[4], parity[1]
    assert all(row == parity[experiment.reverse[y]] or
               (row, parity[experiment.reverse[y]]) in ((high, low), (low, high))
               for y, row in enumerate(parity))

    degree = 5
    common = lcm(*(comb(degree, j) for j in range(degree+1)))
    special = set()
    scanned = 0
    for a in range(33):
        for b in range(27):
            for c in range(7):
                counts = a,b,c
                if counts > (32-a,26-b,6-c) or counts == (0,26,6):
                    continue
                tag = probability_polynomials(experiment, counts, distances)
                for y in words:
                    sol = multiply(high,tag[experiment.reverse[y]])
                    sub = multiply(low,tag[y])
                    power = [lhs-rhs for lhs,rhs in zip(sol,sub)]
                    assert sum(power) == 0
                    partial = []
                    total = 0
                    for v in power[:-1]:
                        total += v
                        partial.append(total)
                    bernstein = [sum(common//comb(degree,j)*comb(i,j)*partial[j]
                                     for j in range(i+1)) for i in range(degree+1)]
                    if min(bernstein) < 0:
                        common_factor = multiply([1,-1], [1,2,1])
                        if counts == (0,0,5) and y == 6:
                            expected = scaled(multiply(common_factor,[25,-445,188319,5]),98304)
                            assert 445**2 < 4*188319*25
                        elif counts == (0,0,6) and y == 6:
                            expected = scaled(multiply(common_factor,[0,-9,841]),20447232)
                        else:
                            raise AssertionError((counts,y,bernstein))
                        assert power == expected + [0]*(len(power)-len(expected))
                        special.add((counts,y))
                    scanned += 1
    assert scanned == 3118*8
    assert special == {((0,0,5),6),((0,0,6),6)}
    print(f"3 draws: {scanned} ratios checked; 2 factorizations; x = 9/841, eta = 9/850")


if __name__=="__main__":
    check()
