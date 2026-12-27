"""The triples that the first author's congruence program does not count as
independent although they are: exact ranks modulo p of the full 50 x 36 matrix
(8 T columns, 24 label addresses, 3 crossings, 192 x Haar), my own toolkit.
usage: missed_check.py p file_with_MISSED_lines"""
import re, sys
from itertools import combinations
from tk import *
p = int(sys.argv[1])
n = 0
good = 0
w = 0
for line in open(sys.argv[2]):
    if not line.startswith('MISSED'):
        continue
    a, b = line.split(' weight ')
    v = [int(t) for t in re.findall(r'-?\d+', a)]
    labs = [tuple(v[4 * i:4 * i + 4]) for i in range(3)]
    n += 1
    w += int(b.split()[0])
    rows = [ev(t) for t in sorted({rayc(t) for t in T12})]
    rows += [ev(tuple(t % p for t in qmul(y, conj(u)))) for y in labs for u in U8]
    rows += [ev(tuple(t % p for t in qmul(x, conj(y)))) for x, y in combinations(labs, 2)]
    rows += [H192]
    r = flint.nmod_mat([[t % p for t in r] for r in rows], p).rank()
    sq = {x * x % p for x in range(1, p)}
    assert all(sum(t * t for t in y) % p in sq for y in labs)
    good += r == 36
    if n <= 5:
        print(labs, "columns", len(rows), "rank", r)
print(f"p={p}: {n} missed representative triples, {good} of them have rank 36; "
      f"ordered triples they stand for: {w // 6}")
print("RESULT:", "as stated" if n and good == n else "none listed" if not n else "FAILED")
