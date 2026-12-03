"""Enumerate bilateral Hurwitz actions selected from the six arithmetic registers."""

from collections import deque
from itertools import product


IDENTITY = (2, 0, 0, 0)


def negate(q):
    return tuple(-component for component in q)


def conjugate(q):
    w, x, y, z = q
    return w, -x, -y, -z


def multiply(a, b):
    """The integer coordinates store twice each Hurwitz unit."""
    w, x, y, z = a
    t, i, j, k = b
    numerator = (w*t-x*i-y*j-z*k, w*i+x*t+y*k-z*j,
                 w*j-x*k+y*t+z*i, w*k+x*j-y*i+z*t)
    assert all(value % 2 == 0 for value in numerator)
    return tuple(value // 2 for value in numerator)


def canonical(left, right):
    return min((left, right), (negate(left), negate(right)))


def compose(x, y):
    return canonical(multiply(x[0], y[0]), multiply(x[1], y[1]))


def closure(generators):
    identity = canonical(IDENTITY, IDENTITY)
    distance = {identity: 0}
    queue = deque([identity])
    while queue:
        element = queue.popleft()
        for generator in generators:
            new = compose(element, generator)
            if new not in distance:
                distance[new] = distance[element] + 1
                queue.append(new)
    endpoints = {multiply(left, conjugate(right)) for left, right in distance}
    rays = {min(x, negate(x)) for x in endpoints}
    return len(distance), len(endpoints), len(rays), max(distance.values())


def main():
    trigrams = list(product((-1, 1), repeat=3))
    letters = [((1,*left), (1,*right))
               for left in trigrams for right in trigrams if left[0] == 1]
    even = [(left,right) for left,right in letters
            if sum(x != y for x,y in zip(left[1:],right[1:])) % 2 == 0]
    for group, expected in ((letters,(32,288,24,12,3)),(even,(16,96,8,4,3))):
        result = (len(group), *closure(group))
        assert result == expected, result
        print("letters, maps, seed endpoints, projective rays, maximum distance:", result)
        for letter in group:
            assert compose(compose(letter,letter),letter) == canonical(IDENTITY,IDENTITY)


if __name__ == "__main__":
    main()
