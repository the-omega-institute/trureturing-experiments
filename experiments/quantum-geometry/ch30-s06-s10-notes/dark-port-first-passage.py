"""Replay for dark-port-first-passage.md (Section 30.10 of the book, waiting times at the dark port).

A counter starts at 0 and adds independent steps X = +1 with probability (1 + mu)/2 and -1 otherwise;
tau is the first time it reaches +1.  The program checks

  1. the first-passage law P(tau = 2l + 1) = ((1 + mu)/2) C_l ((1 - mu^2)/4)^l against an exact
     dynamic programme, for three rational drifts and l <= 40,
  2. E tau = 1/mu by summing the law (truncation error bounded by a geometric tail),
  3. the inequality z/sin z - 1 <= pi z^2/12 on 0 < z <= pi/4, which gives the bound
     0 <= E tau_m - 4m/(pi v) <= pi^2/(48 v) for the single-reading walk,
  4. the critical moment: E tau^(3/4) = c mu^(-1/2) + O(1) with c = 2^(-1/4) Gamma(1/4)/sqrt(pi),
     and the resulting constant 2^(9/4) Gamma(1/4)/(pi^(3/2) V) for the paired-reading walk.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/dark-port-first-passage.py
"""
import sys
from fractions import Fraction as F
from math import comb, gamma, log, pi, sin, sqrt, exp, lgamma

CHECKS = 0
FAILURES = 0


def check(label, good):
    global CHECKS, FAILURES
    CHECKS += 1
    if good:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL " + label)


# 1. Exact first-passage law.
for mu in (F(1, 3), F(1, 7), F(2, 5)):
    up, down = (1+mu)/2, (1-mu)/2
    # dp[x] = probability of being at height x <= 0 without having reached +1
    dp = {0: F(1)}
    law = {}
    for n in range(1, 82):
        new = {}
        hit = F(0)
        for x, w in dp.items():
            if x+1 == 1:
                hit += w*up
            else:
                new[x+1] = new.get(x+1, 0) + w*up
            new[x-1] = new.get(x-1, 0) + w*down
        dp = new
        law[n] = hit
    good = all(law[2*l+1] == up*comb(2*l, l)/(l+1)*((1-mu*mu)/4)**l for l in range(41))
    good &= all(law[2*l] == 0 for l in range(1, 41))
    check("first-passage law (1+mu)/2 C_l ((1-mu^2)/4)^l for mu = %s, l <= 40" % mu, good)

# 2. Mean 1/mu.
for mu in (0.5, 0.2, 0.05):
    q = (1-mu*mu)/4
    total, mean, term = 0.0, 0.0, (1+mu)/2
    l = 0
    while True:
        total += term
        mean += term*(2*l+1)
        nxt = term*q*(2*l+1)*(2*l+2)/((l+1)*(l+2))
        l += 1
        term = nxt
        if term*(2*l+1) < 1e-18 and l > 10:
            break
    check("mu = %s: total probability 1 and mean 1/mu" % mu, abs(total-1) < 1e-12 and abs(mean-1/mu) < 1e-9/mu)

# 3. z/sin z - 1 <= pi z^2/12 on (0, pi/4].
grid = [k*(pi/4)/2000 for k in range(1, 2001)]
check("z/sin z - 1 <= pi z^2/12 on a grid of (0, pi/4]", all(z/sin(z)-1 <= pi*z*z/12 for z in grid))
check("z - sin z <= z^3/6 and sin z >= 2z/pi on the grid", all(z-sin(z) <= z**3/6 and sin(z) >= 2*z/pi for z in grid))


# 4. Critical moment.
def moment(mu, s):
    """E tau^s by summing the law in logarithms (terms decay like exp(-lambda l))."""
    q = (1-mu*mu)/4
    lam = -log(1-mu*mu)
    total = 0.0
    l = 0
    stop = int(60/lam)+100
    while l < stop:
        logc = lgamma(2*l+1)-2*lgamma(l+1)-log(l+1)
        total += exp(log((1+mu)/2)+logc+l*log(q))*(2*l+1)**s
        l += 1
    return total


target = 2**(-0.25)*gamma(0.25)/sqrt(pi)
offsets = []
for mu in (0.08, 0.04, 0.02, 0.01, 0.005):
    value = moment(mu, 0.75)
    offsets.append(value-target/sqrt(mu))
    print("     mu = %.3f: E tau^(3/4) = %.4f, c mu^(-1/2) = %.4f, difference %.4f" % (mu, value, target/sqrt(mu), offsets[-1]))
check("E tau^(3/4) - c mu^(-1/2) stays in [-2, 0] while mu^(-1/2) grows fourfold (additive O(1))",
      all(-2 < d < 0 for d in offsets))
steps = [abs(x-y) for x, y in zip(offsets, offsets[1:])]
check("successive changes of the difference shrink", all(x > y for x, y in zip(steps, steps[1:])))
# With mu = V^2 sin^2(pi p/4)/2 ~ V^2 pi^2 p^2/32, p mu^(-1/2) -> 4 sqrt2/(pi V).
check("constant 2^(-1/4) Gamma(1/4)/sqrt(pi) * 4 sqrt2/pi = 2^(9/4) Gamma(1/4)/pi^(3/2)",
      abs(target*4*sqrt(2)/pi - 2**2.25*gamma(0.25)/pi**1.5) < 1e-12)

print("FAIL %d of %d checks" % (FAILURES, CHECKS) if FAILURES else "PASS %d checks" % CHECKS)
sys.exit(1 if FAILURES else 0)
