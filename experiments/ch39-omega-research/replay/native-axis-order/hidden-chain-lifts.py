"""Exact two-step hidden-numerator counts with three integer lift conventions."""

from collections import Counter
from itertools import product

def multiply(left, right):
    a,b,c,d = left
    w,x,y,z = right
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def histogram(state, representatives):
    """Count enabled first numerators by how many second numerators succeed."""
    second = tuple(product(range(2), repeat=4))
    counts = Counter()
    for numerator in product(representatives, repeat=4):
        value = multiply(state, numerator)
        if any(x % 5 for x in value):
            continue
        next_state = tuple(x // 5 for x in value)
        accepted = sum(all(x % 2 == 0 for x in multiply(next_state, digit)) for digit in second)
        counts[accepted] += 1
    return tuple(counts[accepted] for accepted in (4, 8, 16)), sum(k * n for k, n in counts.items())


def verify():
    states = ((6, 3, 2, 1), (6, 3, 2, -1))
    for digits, expected in [
        (range(5), (((12,4,9),224), ((12,6,7),208))),
        (range(-2,3), (((8,16,1),176), ((8,8,9),240))),
        (range(10), (((200,100,100),3200), ((200,100,100),3200))),
    ]:
        measured = tuple(histogram(state, digits) for state in states)
        assert measured == expected, measured
        print(digits, measured)


if __name__ == "__main__":
    verify()
