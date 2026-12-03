"""A finite ordered FRACTRAN program for a finite stream of octant cell addresses."""
from itertools import count
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path

geometry = run_path(str(Path(__file__).with_name("frame-reset.py")))


def primes():
    for n in count(2):
        if all(n % d for d in range(2, isqrt(n) + 1)):
            yield n


def digits(gate):
    return gate // 16, (gate // 4) % 4, gate % 4


def make_program():
    supply = primes()
    ready, length, word, quotient, divide, division_step, transfer, transfer_step = (
        next(supply) for _ in range(8))
    entries = [next(supply) for _ in range(9)]
    scratch = [next(supply) for _ in range(9)]
    states = [(next(supply), next(supply)) for _ in range(64)]
    instructions = [(divide, ready * length),
                    (division_step * quotient, divide * word**64),
                    (divide, division_step)]
    # Divisibility tests in decreasing order read the exact remainder.
    for gate in reversed(range(64)):
        phase, _ = states[gate]
        instructions.append((phase, divide * word**gate))
    for gate, (phase, step) in enumerate(states):
        columns = geometry["chart"](digits(gate))
        for row in range(3):
            for k in range(3):
                output = prod(scratch[3*row+j] ** columns[j][k] for j in range(3))
                instructions.append((step * output, phase * entries[3*row+k]))
        instructions.extend(((phase, step), (transfer, phase)))
    for target, source in zip(entries, scratch, strict=True):
        instructions.append((transfer_step * target, transfer * source))
    instructions.extend(((transfer_step * word, transfer * quotient),
                         (transfer, transfer_step), (ready, transfer)))
    assert all(gcd(top, bottom) == 1 for top, bottom in instructions)
    return instructions, (ready, length, word, entries)


def replay(gates, instructions, registers):
    ready, length, word, entries = registers
    if any(not 0 <= gate < 64 for gate in gates):
        raise ValueError("a three-level address must be in 0,...,63")
    address = sum(gate * 64**i for i, gate in enumerate(gates))
    state = ready * length**len(gates) * word**address * prod(entries[::4])
    steps = 0
    completed = []
    matrix = geometry["E"]
    while True:
        for numerator, denominator in instructions:
            rest, remainder = divmod(state, denominator)
            if not remainder:
                state = rest * numerator
                steps += 1
                break
        else:
            assert len(completed) == len(gates)
            return matrix, steps
        if state % ready == 0:
            index = len(completed)
            gate = gates[index]
            matrix = geometry["compose"](matrix, geometry["chart"](digits(gate)))
            payload = prod(entries[3*row+col] ** matrix[col][row]
                           for row in range(3) for col in range(3))
            address //= 64
            remaining = len(gates)-index-1
            assert state == ready * length**remaining * word**address * payload
            completed.append(gate)


if __name__ == "__main__":
    program, registers = make_program()
    assert replay([], program, registers) == (geometry["E"], 0)
    lengths = [replay([gate],program,registers)[1] for gate in range(64)]
    print("ordered fractions", len(program), "one-frame steps", min(lengths), max(lengths))
    for gates in ([0,1], [1,0], [63,0], [0,63], [0,0,0]):
        matrix, steps = replay(gates, program, registers)
        print(gates, steps, matrix)
