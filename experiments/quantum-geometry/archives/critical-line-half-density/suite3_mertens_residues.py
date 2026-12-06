"""Count zeta zeros, enclose their residues, and compute the Mertens sum."""

from hashlib import sha256
from struct import pack

from flint import acb, acb_series, arb

from common import Records, certified_zeta_ordinates, setup


def residues(records):
    cutoff = 237
    zeros = certified_zeta_ordinates(100, cutoff)
    records.exact("zeta.count.cutoff", cutoff)
    records.exact("zeta.count", len(zeros))
    cumulative = arb(0)
    crossing = None
    waves = []
    for k, (gamma, _, _, left_sign, right_sign) in enumerate(zeros, 1):
        key = f"zero.{k:03d}"
        rho = acb(arb(1) / 2, gamma)
        zeta = acb_series([rho, 1], prec=2).zeta()
        assert zeta[0].contains(0)
        derivative = abs(zeta[1])
        assert derivative > 0
        weight = 1 / (rho * zeta[1])
        amplitude = 2 * abs(weight)
        assert amplitude > 0
        previous = cumulative
        cumulative += amplitude
        if crossing is None and cumulative > 1:
            assert previous < 1
            crossing = k
        records.ball(f"{key}.gamma", gamma)
        records.ball(f"{key}.derivative_abs", derivative)
        records.complex(f"{key}.weight", weight)
        records.ball(f"{key}.twice_abs_weight", amplitude)
        records.ball(f"{key}.budget", cumulative)
        records.exact(f"{key}.hardy.left_sign", left_sign)
        records.exact(f"{key}.hardy.right_sign", right_sign)
        waves.append((gamma, weight))
    assert crossing is not None
    records.exact("budget.first_exceeds_one", crossing)
    return waves


def linear_mobius(limit):
    least_prime = [0] * (limit + 1)
    primes = []
    mu = [0] * (limit + 1)
    mu[1] = 1
    for n in range(2, limit + 1):
        if not least_prime[n]:
            least_prime[n] = n
            primes.append(n)
            mu[n] = -1
        for p in primes:
            multiple = p * n
            if multiple > limit:
                break
            least_prime[multiple] = p
            if p == least_prime[n]:
                break
            mu[multiple] = -mu[n]
    return mu


def mertens(limit, records):
    mu = linear_mobius(limit)
    # Independently invert the divisor-sum identity for every entry.
    inverted = [0] * (limit + 1)
    inverted[1] = 1
    for n in range(1, limit + 1):
        for multiple in range(2 * n, limit + 1, n):
            inverted[multiple] -= inverted[n]
    assert inverted == mu
    records.exact("sieve.full_array_crosscheck", limit)
    divisor_sum = [0] * 10001
    for d in range(1, len(divisor_sum)):
        for n in range(d, len(divisor_sum), d):
            divisor_sum[n] += mu[d]
    assert divisor_sum[1:] == [1] + [0] * 9999
    records.exact("sieve.divisor_sum_crosscheck", 10000)
    values = [0] * (limit + 1)
    best_square, best_n, ties = 0, 1, []
    for n in range(1, limit + 1):
        values[n] = values[n - 1] + mu[n]
        numerator = values[n] ** 2
        if numerator * best_n > best_square * n:
            best_square, best_n, ties = numerator, n, [n]
        elif numerator * best_n == best_square * n:
            ties.append(n)
    assert ties == [best_n]
    records.exact("sieve.mobius.sha256.uint8_shifted", sha256(bytes(x+1 for x in mu[1:])).hexdigest())
    records.exact("sieve.mertens.sha256.int32be", sha256(pack(f">{limit}i", *values[1:])).hexdigest())
    records.exact("mertens.maximum.n", best_n)
    records.exact("mertens.maximum.squared", f"{best_square}/{best_n}")
    records.ball("mertens.maximum.abs_normalized", arb(best_square).sqrt() / arb(best_n).sqrt())
    return values, best_n


def main():
    args = setup()
    records = Records()
    waves = residues(records)
    limit = 10**6
    values, best_n = mertens(limit, records)
    powers = [10**p for p in range(2, 7)]
    for n in powers:
        identity = sum(values[n // k] for k in range(1, n + 1))
        assert identity == 1
        records.exact(f"mertens.{n}.floor_sum", identity)
    for n in sorted(set(powers + [best_n])):
        key = f"mertens.{n}"
        sqrt_n = arb(n).sqrt()
        normalized = values[n] / sqrt_n
        log_n = arb(n).log()
        wave = 2 * sum((acb(0, gamma * log_n).exp() * weight).real
                       for gamma, weight in waves) - 2 / sqrt_n
        records.exact(f"{key}.value", values[n])
        records.ball(f"{key}.normalized", normalized)
        records.ball(f"{key}.wave100", wave)
        records.ball(f"{key}.normalized_minus_wave", normalized - wave)
    records.write(args.output / f"suite3-{args.bits}.csv")


if __name__ == "__main__":
    main()
