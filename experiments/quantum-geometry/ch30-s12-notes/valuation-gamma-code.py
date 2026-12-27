"""Checks for valuation-gamma-code.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from random import Random

from flint import arb, ctx

ctx.prec = 200
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def gamma_code(n):
    b = bin(n)[2:]
    return "0" * (len(b) - 1) + b


def encode(a):
    m, e = divmod(a, 2)
    return gamma_code(m + 1) + str(e)


def decode(bits):
    zeros = 0
    while bits[zeros] == "0":
        zeros += 1
    n = int(bits[zeros:2 * zeros + 1], 2)
    e = int(bits[2 * zeros + 1])
    return 2 * (n - 1) + e, bits[2 * zeros + 2:]


def length(a):
    return 2 + 2 * ((a // 2 + 1).bit_length() - 1)


words = [encode(a) for a in range(5000)]
check(all(len(words[a]) == length(a) for a in range(5000)), "code length 2 + 2 floor(log2(floor(a/2)+1))")
check(not any(words[i] != words[j] and words[j].startswith(words[i]) for i in range(300) for j in range(300)),
      "no codeword is a prefix of another (a < 300)")
rng = Random(30)
stream = [rng.randrange(0, 200) if rng.random() < 0.9 else rng.randrange(0, 10**6) for _ in range(2000)]
bits, out = "".join(encode(a) for a in stream), []
while bits:
    a, bits = decode(bits)
    out.append(a)
check(out == stream, "a concatenation of codewords decodes symbol by symbol")

# the valuation of an address from its base-4 digits
ok = True
for _ in range(3000):
    t = rng.randrange(1, 12)
    digits = [rng.choice([0, 0, 0, 1, 2, 3]) for _ in range(3 * t)]
    q = 1
    for d in digits:
        q = 4 * q + d
    m = 0
    while m < len(digits) and digits[-1 - m] == 0:
        m += 1
    last = digits[-1 - m] if m < len(digits) else 1
    ok &= (q & -q).bit_length() - 1 == 2 * m + (1 if last == 2 else 0)
check(ok, "v2(q) = 2m + [last nonzero digit is 2], the sentinel counting as digit 1")

# the mean length 2 + 2 sum_{j>=1} p_{2^j-1}
pi2 = arb.pi() ** 2


def p(m):
    u = arb(2 * m + 1)
    total = arb(0)
    for i in range(60):
        total += 1 / (u ** (2 * i + 1) * (2 * i + 1) ** 2)
    # tail of the series beyond i = 59 is below u^-121
    total += arb(0, 1) * u ** (-121)
    return 8 / pi2 * total


s = arb(0)
for j in range(1, 300):
    s += p(2**j - 1)
# p_m <= 2/(2m+1) for all m >= 1, so the tail beyond j = 299 is below 2^-298
s += arb(0, 1) * arb(2) ** (-298)
mean = 2 + 2 * s
check(bool(abs(mean - arb("2.9910809448641833966")) < arb("1e-19")), f"mean length 2.99108094486418339... ({mean})")
check(bool(mean > arb("2.991080") and mean < arb("2.991082")), "rounds to 2.991081 bits per frame")
check(all(bool(p(m) < arb(2) / (2 * m + 1)) for m in range(1, 200)), "p_m < 2/(2m+1)")
check(bool(abs(p(1) - 8 / pi2 * sum(arb(1) / (arb(3) ** (2 * i + 1) * (2 * i + 1) ** 2) for i in range(200))) < arb("1e-50")),
      "series value of p_1")

print(f"PASS {checks} checks")
