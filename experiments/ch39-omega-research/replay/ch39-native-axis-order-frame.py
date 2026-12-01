"""Exact route, projective readout, native orbit and gate-word certificates."""
from fractions import Fraction
from itertools import product
from math import prod


PRIMES = (2, 3, 5, 7, 11, 13)
BASIS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))


def neg(q):
    return tuple(-x for x in q)


def conjugate(q):
    w, x, y, z = q
    return w, -x, -y, -z


def multiply(p, q):
    a, b, c, d = p
    w, x, y, z = q
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def turn(q):
    w, x, y, z = q
    return z, x, y, -w


def unturn(q):
    w, x, y, z = q
    return -z, x, y, w


def fidelity(p, q):
    dot = sum(a*b for a, b in zip(p, q, strict=True))
    return Fraction(dot**2, sum(a*a for a in p)*sum(b*b for b in q))


def rotor(bits):
    return (Fraction(1, 2), *(Fraction(2*b-1, 2) for b in bits))


def address(bits):
    return prod(p for p, bit in zip(PRIMES, bits, strict=True) if bit)


def act(pair, q):
    left, right = pair
    return multiply(multiply(left, q), conjugate(right))


def canonical(pair):
    left, right = pair
    return min(pair, (neg(left), neg(right)))


def native_group(gates):
    """Enumerate bilateral words using exact Hurwitz multiplication tables."""
    half_units = {tuple(Fraction(sign, 2) for sign in signs)
                  for signs in product((-1, 1), repeat=4)}
    units = half_units | set(BASIS) | {neg(v) for v in BASIS}
    table = {(a, b): multiply(a, b) for a, b in product(units, repeat=2)}
    assert set(table.values()) == units and len(units) == 24
    start = canonical((BASIS[0], BASIS[0]))
    group, pending = {start}, [start]
    while pending:
        left, right = pending.pop()
        for a, b in gates.values():
            nxt = canonical((table[a, left], table[b, right]))
            if nxt not in group:
                group.add(nxt)
                pending.append(nxt)
    assert len(group) == 288
    return group, units


def verify():
    legs = ((2, 1, 0, 0), (1, 0, 2, 0))
    forward, reverse = multiply(*legs), multiply(*reversed(legs))
    assert (forward, reverse) == ((2, 1, 4, 2), (2, 1, 4, -2))
    reference = (1, 1, 1, 1)
    assert fidelity(reference, forward) == Fraction(81, 100)
    assert fidelity(reference, reverse) == Fraction(1, 4)
    assert turn(forward) == reverse and unturn(reverse) == forward
    assert turn(BASIS[0]) == neg(BASIS[3])

    masks = list(product((0, 1), repeat=6))
    gates = {address(bits): (rotor(bits[:3]), rotor(bits[3:])) for bits in masks}
    operators = {n: tuple(act(pair, q) for q in BASIS) for n, pair in gates.items()}
    permutation = {}
    for bits in masks:
        a, b, c, d, e, f = bits
        n, m = address(bits), address((b, 1-a, c, 1-e, d, f))
        assert tuple(turn(act(gates[n], unturn(q))) for q in BASIS) == operators[m]
        permutation[n] = m
    assert set(permutation.values()) == set(gates)
    for n in gates:
        square = permutation[permutation[n]]
        assert square != n and permutation[permutation[square]] == n

    group, units = native_group(gates)
    all_operators = {tuple(act(pair, q) for q in BASIS) for pair in group}
    assert len(all_operators) == 288
    target = tuple(turn(q) for q in BASIS)
    assert target not in all_operators and tuple(map(neg, target)) not in all_operators
    assert {act(pair, BASIS[0]) for pair in group} == units
    forward_unit = tuple(Fraction(x, 5) for x in forward)
    reverse_unit = tuple(Fraction(x, 5) for x in reverse)
    assert forward_unit not in units and reverse_unit not in units
    orbit = {act(pair, forward_unit) for pair in group}
    assert reverse_unit not in orbit and neg(reverse_unit) not in orbit

    twice = tuple(turn(turn(q)) for q in BASIS)
    assert twice != BASIS and twice not in operators.values()
    pairs = [(first, second) for first, second in product(gates, repeat=2)
             if tuple(act(gates[second], col) for col in operators[first]) == twice]
    assert len(pairs) == 32 and min(pairs) == (5, 105)
    print("slope 1/2: fidelity 81/100 and 1/4, distinct native projective orbits")
    print("288 operators, 24 points from 1, 64 gate conjugacies, 16 four-cycles")
    print("G squared: 32 shortest chronological pairs, first", min(pairs))


if __name__ == "__main__":
    verify()
