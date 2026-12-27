"""Check program for strip-direction-xor.md (standard library only)."""
from fractions import Fraction as F
from itertools import combinations, product

from exact_tools import CHILDREN, check, finish, inflate, log, pi, mul, sub, add, div


def factors(word, n):
    return {word[k:k + n] for k in range(len(word) - n + 1)}


# --- all fifteen-tile windows ---
rows = [("Delta",)]
for _ in range(5):
    rows.append(inflate(rows[-1]))
pairs = factors(rows[2], 2)
check("sigma^2(Delta) contains all nine types", set(rows[2]) == set(CHILDREN))
check("pairs inside the nine child words are among its adjacent pairs",
      all(factors(tuple(w), 2) <= pairs for w in CHILDREN.values()))
check("its adjacent pairs are closed under the boundary map",
      {(CHILDREN[a][-1], CHILDREN[b][0]) for a, b in pairs} <= pairs)
check("number of legal adjacent pairs", len(pairs), 21)
check("shortest second-level block", min(len(inflate(w)) for w in CHILDREN.values()), 55)
words = set().union(*(factors(inflate(inflate(p)), 15) for p in pairs))
check("fifteen-tile windows", len(words), 171)
check("sigma^4(Delta) contains exactly these windows", factors(rows[4], 15) == words)

# --- the two XOR records ---
ONES = {"Theta", "Lambda", "Sigma", "Phi"}
FIVE = [(0, 11), (2, 3), (3, 9), (3, 12), (4, 6)]
TEN = [(1, 4), (2, 4), (3, 13), (5, 7), (7, 9), (8, 11), (8, 14), (10, 11), (10, 12), (12, 13)]


def records(graph, reverse):
    out = set()
    for w in words:
        w = w[::-1] if reverse else w
        out.add("".join(str(int((w[i] in ONES) != (w[j] in ONES))) for i, j in graph))
    return out


def distance(u, v):
    return sum(x != y for x, y in zip(u, v))


for graph, sizes, d in ((FIVE, (13, 10), 1), (TEN, (18, 16), 3)):
    fwd, bwd = records(graph, False), records(graph, True)
    check(f"{len(graph)} pairs: numbers of forward and backward records", (len(fwd), len(bwd)), sizes)
    check(f"{len(graph)} pairs: minimum distance between the classes",
          min(distance(u, v) for u, v in product(fwd, bwd)), d)
check("00000 is a forward record", "00000" in records(FIVE, False))
check("00010 is a backward record", "00010" in records(FIVE, True))
near = {}
for reverse in (False, True):
    near[reverse] = {r for r in map("".join, product("01", repeat=10))
                     if any(distance(r, c) <= 1 for c in records(TEN, reverse))}
check("no ten-bit record is within one bit of both classes", not near[False] & near[True])

# --- the triangle rule ---
channels = (2, 3, 5, 7)
edges = list(combinations(channels, 2))
good = True
for bit in (0, 1):
    for bad in channels:
        for junk in product((0, 1), repeat=3):
            j = iter(junk)
            value = {e: next(j) if bad in e else bit for e in edges}
            votes = {value[t[0], t[1]] for t in combinations(channels, 3)
                     if len({value[e] for e in combinations(t, 2)}) == 1}
            good &= votes == {bit}
check("one faulty channel never changes the unanimous triangle verdict", good)

# --- the bound for the cosine mean at T = 2^36 ---
T = 2 ** 36
for p, q in edges:
    x = F(q, p) ** 4
    check(f"x = ({q}/{p})^4: 3 < x < 151, non-integer, denominator at most 625",
          3 < x < 151 and 1 < x.denominator <= 625)
    check("   log(3xT) < 32 and sqrt x < 13", log(3 * x * T)[1] < 32 and F(q, p) ** 2 < 13)
check("log 3 > 1, log 151 < 6, log(2T) < 26", log(3)[0] > 1 and log(151)[1] < 6 and log(2 * T)[1] < 26)
check("main term 6/(2 pi) * 2 * 151 * 625 < 320000", div(mul(6 * 151 * 625, 1), pi())[1] < 320000)
logT = log(T)
loglog = log(logT[1])[1]
err = F("0.1038") * logT[1] + F("0.2573") * loglog + F("9.3675")
check("zero-count remainder at T is below 14", err < 14)
main = mul(div(T, mul(2, pi())), sub(sub(logT, log_2pi := (log(mul(2, pi())[0])[0], log(mul(2, pi())[1])[1])), 1))
check("N(T) > 2T", main[0] - 14 > 2 * T)
bound = F(320000 + 10 ** 6 * (13 * 32 ** 2 + 26), 2 * T)
check("bound for the cosine mean", bound, F(104205625, 1073741824))
check("the bound is below 1/10, so 9/20 < g < 11/20", bound < F(1, 10))
finish()
