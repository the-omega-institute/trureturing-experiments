from fractions import Fraction as F
from functools import cache
from math import isqrt, lcm

def product(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c

@cache
def power(z, k):
    a, b = z
    if k < 0:
        return power((a, -b), -k)
    if k == 0:
        return 1, 0
    w = power(z, k//2)
    square = product(w, w)
    return product(square, z) if k % 2 else square

def norm(z):
    return sum(x*x for x in z)

def energy(z):
    return F(z[0]**2, norm(z))

def rotation_den(z):
    return lcm(*(F(a, norm(z)).denominator for a in product(z, z)))

P, Q, G = (9, 10), (45, -34), (1, 2)
A, B = product(P, Q), product((10, 9), Q)
assert (A, B) == ((745, 144), (756, 65))
assert all(p % d for p in (181, 3181) for d in range(2, isqrt(p)+1))
assert rotation_den(A) == rotation_den(B) == 181*3181
log2 = 2*sum(F(1, (2*k+1)*3**(2*k+1)) for k in range(10))
laps = []
for lo, hi in [("14.134724", "14.134726"), ("21.022039", "21.022041")]:
    first = int(F(lo)*log2/(2*F(22, 7)))
    last = int(F(hi)*(log2 + F(1, 3**20))/(2*F("3.14")))
    assert first == last
    laps.append(first)
assert laps == [1, 2]
modes = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)]
target = [sum(energy(product(power(A, 4*n*m), power(B, 4*n*k)))
              for n in laps)/2 for m, k in modes]

@cache
def simulator(n, a, b):
    return tuple(energy(power(G, 4*n*(m*a+k*b))) for m, k in modes)

def cutoff_bound(weights):
    budget_cut = int(2*sum(weights))
    actions = [(a, b) for a in range(budget_cut+1) for b in range(a+1)
               if a+b <= budget_cut]
    def score(record):
        return sum(w*(record[2*j]+record[2*j+1]-1) for j, w in enumerate(weights))
    minima = [min((a+b+score(simulator(n, a, b)), a, b) for a, b in actions)
              for n in laps]
    return sum(item[0] for item in minima)/2-score(target), [item[1:] for item in minima]

weights = tuple(map(F, ("2", ".97", "2.3")))
bound, minimizers = cutoff_bound(weights)
robust = bound-4*sum(weights)*F(".014")
gap = abs(target[4]-target[5])
old, _ = cutoff_bound(tuple(map(F, ("2.61915", ".82455", "0"))))
assert F("2.24815631") < bound < F("2.24815632") and robust > F("1.95")
assert F(".17844556") < gap < F(".17844557")
assert F("1.21203745") < old < F("1.21203746")
laws = [[((-1, -1), ".321"), ((-1, 0), ".575"), ((0, 0), ".104")],
        [((-2, -1), ".735"), ((-1, -1), ".091"), ((0, 0), ".174")]]
assert all(sum(F(w) for _, w in law) == 1 for law in laws)
cost = sum(F(w)*sum(map(abs, a)) for law in laws for a, w in law)/2
mixture = [sum(F(w)*simulator(n, *a)[j] for n, law in zip(laps, laws)
               for a, w in law)/2 for j in range(4)]
error = max(abs(s-t) for s, t in zip(mixture, target))
assert cost == F("1.802") and F(".01030907") < error < F(".01030908")
assert error < 2*F(".0071")
actions = [(a, b) for a in range(-3, 4) for b in range(-3, 4) if abs(a)+abs(b) <= 3]
deterministic = min(max(abs((x+y)/2-t) for x,y,t in
                        zip(simulator(1,*a), simulator(2,*b), target[:4]))
                    for a in actions for b in actions if sum(map(abs, a+b)) <= 3)
assert F(".15157877") < deterministic < F(".15157878")
print("laps", laps, "rotation denominators", rotation_den(A), rotation_den(B))
print("physical second-harmonic energy gap", format(float(gap), ".12f"))
print("six-mode cutoff lower", format(float(bound), ".12f"), "minimizers", minimizers)
print("six-mode noisy cutoff lower", format(float(robust), ".12f"))
print("four-mode cutoff lower", format(float(old), ".12f"), "mixture cost", float(cost),
      "energy gap", format(float(error), ".12f"))
print("four-mode deterministic gap", format(float(deterministic), ".12f"))
