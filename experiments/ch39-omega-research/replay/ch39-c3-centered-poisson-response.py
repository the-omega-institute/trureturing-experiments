"""Finite prime-power replay of the centered Poisson C3 source response."""
from functools import lru_cache
from math import comb, factorial, isqrt
from flint import arb, ctx

ctx.prec = 192
ctx.threads = 1
CAP = 768
EULER = arb.const_euler()
Z = (2 + EULER - (4 * arb.pi()).log()) / 2
BETA = (1 - arb(724) / 1734).acos() - (1 - arb(804) / 1734).acos()
Q = BETA.exp()


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def prime_powers():
    powers = []
    for p in range(2, CAP + 1):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        n = p
        while n <= CAP:
            powers.append((n, arb(p).log()))
            n *= p
    return sorted(powers)


POWERS = prime_powers()


@lru_cache(None)
def cosine(x_numerator, x_denominator=1, beta_shift=0):
    """C(log(x)), x = numerator/denominator * exp(beta_shift * beta)."""
    if x_numerator == x_denominator and beta_shift == 0:
        return arb(1)
    x = arb(x_numerator) / x_denominator * Q**beta_shift
    if x < 1:
        x = 1 / x
    require(x > 1 and x <= CAP, "finite x range")
    root = x.sqrt()
    smooth = ((x-1)*(x-1).log() - (x+1)*(x+1).log()
              - 2*(x-1)*x.log() + 2*x*(1+EULER)
              + 2 - 2*(2*arb.pi()).log()) / (4*root)
    # At a boundary x=n the term is zero. max encloses the positive part.
    arithmetic = sum(weight * (x/n-1).max(arb(0))
                     for n, weight in POWERS) / (2*root)
    result = (smooth + arithmetic) / Z
    require(result > -1 and result < 1, "nontrivial cosine range")
    return result


def bound(label, value, lo, hi):
    require(value > arb(lo) and value < arb(hi), label)
    print(f"{label}: ({lo}, {hi})")


def main():
    require(Z > 0, "normalization")
    require(BETA < 0, "original signed difference clock")
    print(f"precision={ctx.prec} bits; prime powers <= {CAP}: {len(POWERS)}")
    c2, c3 = cosine(2), cosine(3)
    c2b, c3b = cosine(2, 1, 1), cosine(3, 1, 1)
    mean = (c2 + c3 - c2b - c3b)/38
    mixed = (cosine(6) + cosine(3, 2)
             + cosine(9) + 1
             - cosine(6, 1, 1) - cosine(2, 3, 1)
             - cosine(9, 1, 1) - cosine(1, 1, 1))/76
    covariance = mixed - c3*mean
    cov23 = (cosine(6) + cosine(3, 2))/2 - c2*c3
    bound("E G'_0 / lambda", mean, "-0.014666129244552765", "-0.014666129244552764")
    bound("Cov(X3,G'_0) / lambda", covariance, "0.005120666672673945", "0.005120666672673947")
    bound("mixed h,s derivative / (M^4 lambda)", -covariance,
          "-0.005120666672673947", "-0.005120666672673945")
    bound("Cov(X2,X3)", cov23, "0.033032780194268210", "0.033032780194268213")

    # cos(u)^k = 2^-k sum_j binomial(k,j) cos((k-2j)u).
    # Since C is even, replace each harmonic by its nonnegative index.
    denominator = arb(0)
    numerator = arb(0)
    for k in range(9):
        for j in range(k + 1):
            n = 2**abs(k - 2*j)
            coefficient = arb(comb(k, j))/(4**k * factorial(k))
            denominator += coefficient*cosine(n)
            numerator += coefficient*(cosine(3*n) + cosine(n, 3))/2
    # Scalar Taylor remainder for exp(X2/2), uniformly on [-1,1].
    remainder = (arb(1)/2).exp() / (2**9 * factorial(9))
    require(remainder < arb("8.874e-9"), "uniform Taylor error")
    error = (-remainder).union(remainder)
    den = denominator + error
    num = numerator + error  # |X3| <= 1
    require(den > 0, "positive tilted normalizer")
    print("uniform Taylor error:", remainder)
    bound("E_{exp(X2/2)} X3", num/den, "-0.438876186", "-0.438876156")
    print("PASS")


if __name__ == "__main__":
    main()
