"""Residues reached with gates 4 and 8, and eventually periodic two-gate records.

Supports two-gate-residues.md. Standard library only. Prints PASS <n> checks.
"""

from fractions import Fraction
from itertools import product
from math import gcd

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def reachable(q, frames, start=1):
    """Residues of the address after `frames` gates in {4, 8}, from sentinel `start`."""
    mask = (1 << q) - 1
    bits = 1  # residue 0 of the sum 4 * sum eps_i 64^i
    sizes = []
    for i in range(frames):
        c = 4 * pow(64, i, q) % q
        bits |= ((bits << c) | (bits >> (q - c))) & mask
        sizes.append(bin(bits).count("1"))
    base = (pow(64, frames, q) * start + 4 * sum(pow(64, i, q) for i in range(frames))) % q
    residues = {(base + r) % q for r in range(q) if bits >> r & 1}
    return sizes, residues


q = 370861
sizes, residues22 = reachable(q, 22)
check(sizes[20:22] == [369489, 370857], "21 and 22 frames reach 369489 and 370857 residues")
sizes23, residues23 = reachable(q, 23)
check(sizes23[22] == q and len(residues23) == q, "23 frames reach every residue")
missing = sorted(set(range(q)) - residues22)
check(missing == [98521, 218938, 320903, 367417], "from the sentinel 1, 22 frames miss exactly four residues")

# direct check of the residue bookkeeping on a small modulus by enumeration
small = 4097
for frames in range(1, 9):
    direct = set()
    for word in product((4, 8), repeat=frames):
        h = 1
        for g in word:
            h = 64 * h + g
        direct.add(h % small)
    check(reachable(small, frames)[1] == direct, f"bookkeeping agrees with enumeration, {frames} frames")

# contraction lemma: in every block of B = ceil(log_64 q) + 1 consecutive frequencies
# some ||4 l 64^j / q|| >= 1/65
for q_small in (3, 5, 65, 4097, 12345):
    B = 1
    while 64 ** (B - 1) < q_small:
        B += 1
    ok = True
    for l in range(1, q_small):
        for j0 in range(0, 6):
            dist = [min((4 * l * 64 ** j) % q_small, q_small - (4 * l * 64 ** j) % q_small) for j in range(j0, j0 + B)]
            ok &= any(65 * d >= q_small for d in dist)
    check(ok, f"q={q_small}: every block of {B} frequencies has distance >= 1/65")

# eventually periodic records: D h_t = 64^(t-u) A - B_r and an odd prime survives
def value(digits, lead=1):
    v = lead
    for d in digits:
        v = 64 * v + d
    return v


combos = 0
identity_ok = bound_ok = True
for u in range(0, 5):
    for s in range(1, 6):
        for pre in product((4, 8), repeat=u):
            for word in product((4, 8), repeat=s):
                H = value(pre)
                Bw = value(word, lead=0)
                Dm = 64**s - 1
                A = Dm * H + Bw
                for r in range(s):
                    combos += 1
                    rot = word[r:] + word[:r]
                    Br = value(rot, lead=0)
                    t = u + 2 * s + r
                    digits = pre + tuple((word * 3)[: t - u])
                    identity_ok &= Dm * value(digits) == 64 ** (t - u) * A - Br
                    bound_ok &= A < Fraction(71, 63) * 64 ** (u + s)
check(identity_ok, "D h_t = 64^(t-u) A - B_r on all combinations")
check(combos == 7998, "7998 prefix, word and phase combinations with u <= 4, s <= 5")
check(bound_ok, "A < (71/63) 64^(u+s)")

# odd prime p dividing exactly one of A/g, B_r/g; its valuation in h_t is constant
const_ok = True
for u in range(0, 4):
    for s in range(1, 4):
        for pre in product((4, 8), repeat=u):
            for word in product((4, 8), repeat=s):
                H, Bw, Dm = value(pre), value(word, lead=0), 64**s - 1
                A = Dm * H + Bw
                for r in range(s):
                    Br = value(word[r:] + word[:r], lead=0)
                    g = gcd(A, Br)
                    rest = (A // g) * (Br // g)
                    while rest % 2 == 0:
                        rest //= 2
                    const_ok &= rest > 1
                    p = next(p for p in range(3, rest + 1, 2) if rest % p == 0)
                    vals = set()
                    for t in (u + r, u + r + s, u + r + 2 * s, u + r + 3 * s):
                        h = value(pre + tuple((word * 4)[: t - u]))
                        e = 0
                        while h % p == 0:
                            h //= p
                            e += 1
                        vals.add(e)
                    const_ok &= len(vals) == 1
check(const_ok, "an odd prime survives and its valuation is the same at every depth of one phase")

# Lemma 2: constants (Axler's error term is 0.1209 C / (ln ln N)^2).
from math import exp, log
c_ll = log(log(64))
check(c_ll > 1.425 and log(512) > 6.2, "ln ln 64 > 1.425 and ln 512 > 6.2")
check(log(3) * 6.2 ** 3 * exp(-6.2 - 1.425) < 2 * 1.425 / 9, "(ln 3) l^3 e^(-l-c) < 2c/9 at l = 6.2")
check(Fraction(3, 4) * (Fraction(2, 9) - Fraction(1209, 10000)) > Fraction(1, 16)
      and Fraction(2, 9) - Fraction(1209, 10000) > Fraction(1013, 10000), "2/9 - 0.1209 > 0.1013 and (3/4) 0.1013 > 1/16")

print(f"PASS {checks} checks")
