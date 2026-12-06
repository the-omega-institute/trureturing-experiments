"""Retained-pair purity and bounded final occupation for one thermal oscillator."""
from fractions import Fraction as Q
from itertools import product


def spectrum_and_witness():
    s = Q(3, 8)
    # An independent SWAP expectation from all entries of the four-label output.
    single_purity = sum((s**(i != j)/4)**2 for i,j in product(range(4), repeat=2))
    target = single_purity**2
    single = [(1+3*s)/4]+[(1-s)/4]*3
    weights = [x*y for x,y in product(single, repeat=2)]
    assert target == sum(w*w for w in weights) == Q(8281, 65536)

    vacuum_weight = Q(3, 4)
    triangle = [Q(5-n, 20) for n in range(5)]
    assert sum(triangle) == vacuum_weight and sum(n*x for n,x in enumerate(triangle)) == 1
    penalty = sum(x*x for x in triangle)
    assert penalty == Q(11, 80)

    def purity_floor(occupation_upper):
        return (5*vacuum_weight-occupation_upper)/10 - penalty + (1-vacuum_weight)**2/16

    floor = purity_floor(1)
    assert floor == Q(181, 1280) and floor > target
    assert purity_floor(Q(103,100)) > target + Q(5,1000)

    ordered = sorted(weights, reverse=True)
    energy = sum(max(0,vacuum_weight-sum(ordered[:k])) for k in range(1,16))
    # Independent passive assignment: fill the largest available spectral
    # weights up to the trace of the vacuum-origin block.
    remainder = vacuum_weight
    passive = 0
    for n, weight in enumerate(ordered):
        assigned = min(remainder, weight)
        passive += n*assigned
        remainder -= assigned
    assert energy == passive == Q(1599,1024) and remainder == 0
    print(f"Fresh SWAP {target} = {float(target):.9f}")
    print(f"Cold bound {floor} = {float(floor):.9f}; ideal gap {float(floor-target):.9f}")
    print(f"Known target spectrum: final mean excitation >= {energy} = {float(energy):.9f}")
    return s,weights


def parity(n):
    return bin(n).count("1") % 2


def hot_phase_program(s, weights):
    q = Q(15,16)
    residual = weights.copy()
    tail = Q(1)
    for _ in range(256):
        mask = max(range(16), key=residual.__getitem__)
        weight = (1-q)*tail
        assert residual[mask] >= weight
        residual[mask] -= weight
        tail *= q
    assert sum(residual) == tail and tail < Q(1,10**7)
    assigned = [wanted-left for wanted,left in zip(weights,residual)]
    max_error = Q(0)
    for i,j in product(range(16), repeat=2):
        delta = i^j
        factors = [(-1)**parity(mask & delta) for mask in range(16)]
        expected = s**(int(i//4 != j//4)+int(i%4 != j%4))
        assert sum(w*f for w,f in zip(weights,factors)) == expected
        observed = sum(w*f for w,f in zip(assigned,factors))
        max_error = max(max_error, abs(observed-expected))
    assert max_error <= tail
    print(f"Hot program: 256 two-use multipliers, finite replay error <= {float(tail):.3e}")
    print(f"Thermal occupation before and after the number-controlled unitary: {q/(1-q)}")


if __name__ == "__main__":
    hot_phase_program(*spectrum_and_witness())
