from fractions import Fraction
from itertools import count
from math import isqrt, prod


def primes():
    for candidate in count(2):
        if all(candidate % divisor for divisor in range(2, isqrt(candidate) + 1)):
            yield candidate


def run(program, state):
    trace = []
    while True:
        for index, fraction in enumerate(program):
            if state % fraction.denominator == 0:
                state = state // fraction.denominator * fraction.numerator
                trace.append(index)
                break
        else:
            return state, tuple(trace)


def encode(word, wire_primes):
    return prod(prime for slot, address in enumerate(word)
                for bit, prime in enumerate(wire_primes[6 * slot:6 * slot + 6])
                if address & (1 << (5 - bit)) == 0)


def main():
    signal = (1, 32, 1, 19, 32, 50, 1, 13, 7, 11)
    reference = (11, 41, 1, 19, 50, 32, 1, 13, 14, 1)
    supply = primes()
    wire_primes = [next(supply) for _ in range(60)]
    flip_primes = [
        wire_primes[6 * slot + bit]
        for slot, (a, b) in enumerate(zip(signal, reference))
        for bit in range(6)
        if (a ^ b) & (1 << (5 - bit))
    ]
    tag = [(next(supply), next(supply)) for _ in range(len(flip_primes) + 1)]
    program = []
    for stage, prime in enumerate(flip_primes):
        control_zero, control_one = tag[stage]
        next_zero, next_one = tag[stage + 1]
        program.extend((
            Fraction(next_one, control_one * prime),
            Fraction(prime * next_one, control_one),
            Fraction(next_zero, control_zero),
        ))
    assert len(flip_primes) == 12 and len(program) == 36
    a = encode(signal, wire_primes)
    b = encode(reference, wire_primes)
    output_zero, trace_zero = run(program, tag[0][0] * a)
    output_one, trace_one = run(program, tag[0][1] * b)
    assert (output_zero, output_one) == (tag[-1][0] * a, tag[-1][1] * a)
    assert len(trace_zero) == len(trace_one) == 12 and trace_zero != trace_one

    all_selected = prod(flip_primes)
    flip_set = set(flip_primes)
    inert_record = prod(prime for prime in wire_primes if prime not in flip_set)
    for mask in range(1 << len(flip_primes)):
        selected = prod(prime for bit, prime in enumerate(flip_primes) if mask & (1 << bit))
        value = inert_record * selected
        for arm in (0, 1):
            actual, trace = run(program, tag[0][arm] * value)
            expected_record = inert_record * (all_selected // selected if arm else selected)
            assert actual == tag[-1][arm] * expected_record and len(trace) == 12

    promised = (Fraction(tag[-1][1] * a, tag[0][1] * b), Fraction(tag[-1][0], tag[0][0]))
    assert run(promised, tag[0][0] * a) == (tag[-1][0] * a, (1,))
    assert run(promised, tag[0][1] * b) == (tag[-1][1] * a, (0,))
    print("PASS: 8,192 balanced twelve-beat runs and the one-beat promised native record reset.")


if __name__ == '__main__':
    main()
