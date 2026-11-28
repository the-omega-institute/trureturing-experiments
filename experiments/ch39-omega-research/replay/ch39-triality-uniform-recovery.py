"""Check the size of every accessible phase fiber and the optimal uniform decoder."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

restricted = run_path(str(Path(__file__).with_name("ch39-triality-restricted-shifts.py")))


def check(signs, fields, spaces):
    def pair(x, y):
        return sum(d*a*b for d, a, b in zip(signs, x, y)) % 3

    orthogonal = {x: frozenset(y for y in fields if pair(x, y) == 0) for x in fields}
    phases = {(x, s): restricted["phase"](signs, x, s) for x in fields for s in fields}
    count = 0
    for control, n in spaces.items():
        kernel = frozenset(x for x in fields if control <= orthogonal[x])
        residual = kernel
        basis = []
        levels = [1, 0, 0]
        while v := next((x for x in residual if pair(x, x)), None):
            coefficient = pair(v, v)
            basis.append((v, coefficient))
            levels = [levels[t]+2*levels[(t-coefficient) % 3] for t in range(3)]
            residual = residual & orthogonal[v]
        radical = residual
        assert radical == kernel & control
        words = [tuple(phases[x, s] for s in control) for x in fields]
        sizes = Counter(words)
        for x, word in zip(fields, words):
            if radical <= orthogonal[x]:
                target = sum(pair(x, v)**2*c for v, c in basis) % 3
                expected = len(radical)*levels[target]
            else:
                expected = len(kernel)//3
            assert sizes[word] == expected
        zero_radical_readings = 3**(n-spaces[radical])
        expected_words = (3*(len(control)-zero_radical_readings)
                          + min(3, 1+len(basis))*zero_radical_readings)
        assert len(sizes) == expected_words
        if len(kernel) == 3:
            assert 9*len(sizes) == len(fields)*(6 if basis else 7)
        count += len(fields)
    return count


if __name__ == "__main__":
    total = 0
    for rank in range(5):
        fields = list(product(range(3), repeat=rank))
        spaces = restricted["subspaces"](fields)
        for n in range(rank+1):
            total += check((-1,)*n + (1,)*(rank-n), fields, spaces)
    print(f"Checked fiber sizes for {total} fields across controls and forms through rank four")
