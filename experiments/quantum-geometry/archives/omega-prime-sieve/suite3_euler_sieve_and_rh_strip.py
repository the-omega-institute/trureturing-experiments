"""Certify finite Euler products, pole removal, and the integer Möbius scan."""
import hashlib
import math
import struct

from flint import acb, arb, ctx, fmpq
from mpmath import e1 as mp_e1, mp
from sympy import sieve

from certification import start


CUTOFFS = (100, 1000, 10000, 100000, 1000000)
SIGMAS = ("1", "0.75", "0.62", "0.50")
THRESHOLD_SIGMAS = ("3", "2.5", "2", "1.75", "1.5", "1.4", "1.3")


def primes_through(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\x00\x00"
    for p in range(2, math.isqrt(limit) + 1):
        if flags[p]:
            flags[p*p:limit+1:p] = bytes((limit - p*p) // p + 1)
    return [n for n, flag in enumerate(flags) if flag]


def mobius_through(limit, primes):
    mu = [1] * (limit + 1)
    mu[0] = 0
    for p in primes:
        for n in range(p, limit + 1, p):
            mu[n] = -mu[n]
        square = p * p
        for n in range(square, limit + 1, square):
            mu[n] = 0
    return mu


def mertens_scan(records, mu):
    total = 0
    min_value, max_value = (0, 0), (0, 0)
    equalities = []
    digest = hashlib.sha256()
    for n in range(1, len(mu)):
        value = mu[n]
        total += value
        assert total * total <= n, (n, total)
        digest.update(struct.pack("<bi", value, total))
        if total < min_value[0]:
            min_value = total, n
        if total > max_value[0]:
            max_value = total, n
        if total * total == n:
            equalities.append(n)
        if n in (100, 200, *CUTOFFS):
            records.exact(f"mobius/M/{n}", total)
    assert records.exact_rows["mobius/M/100"] == "1"
    assert records.exact_rows["mobius/M/200"] == "-8"
    records.exact("mobius/limit", len(mu) - 1)
    records.exact("mobius/minimum_first", min_value)
    records.exact("mobius/maximum_first", max_value)
    records.exact("mobius/equalities", equalities)
    records.exact("mobius/mu_and_M_sha256", digest.hexdigest())


def log_tail_examples(records, primes, mu):
    # P(2) = sum_{k>=1} mu(k) log(zeta(2*k))/k. For k>=2,
    # log(zeta(2*k)) < 2 * 4**(-k) by summing the 2 term and the integral.
    # The omitted sum after k=180 is smaller than 4**(-180).
    prime_sum = sum(mu[k] * arb(2*k).zeta().log() / k for k in range(1, 181) if mu[k])
    prime_sum += arb(0, arb((1, -360)))
    zeta2 = arb.pi()**2 / 6
    assert zeta2.overlaps(arb(2).zeta())
    records.ball("s2/zeta", zeta2)
    for cutoff, next_p in ((5, 7), (31, 37)):
        included = [p for p in primes if p <= cutoff]
        exact_product = math.prod(fmpq(p*p, p*p - 1) for p in included)
        remainder = zeta2 - arb(exact_product)
        assert remainder > arb(1)/(next_p**2)
        prime_tail = prime_sum - sum(arb(fmpq(1, p*p)) for p in included)
        log_tail = (zeta2 / arb(exact_product)).log()
        upper = prime_tail / (1 - arb(fmpq(1, next_p**2)))
        assert 0 < prime_tail < log_tail < upper
        key = f"s2/X{cutoff}"
        records.exact(key + "/product", exact_product)
        records.ball(key + "/remainder", remainder)
        records.ball(key + "/prime_tail", prime_tail)
        records.ball(key + "/log_tail", log_tail)
        records.ball(key + "/upper", upper)


def minimal_prime_counts(records, primes):
    target = arb("0.01")
    for sigma in THRESHOLD_SIGMAS:
        s = arb(sigma)
        zeta = s.zeta()
        product = arb(1)
        previous = 1 - product / zeta
        assert previous > target
        for k, p in enumerate(primes, 1):
            prime_power = (-s * arb(p).log()).exp()
            product /= 1 - prime_power
            current = 1 - product / zeta
            if current < target:
                assert previous > target
                key = f"threshold/{sigma}"
                records.exact(key, f"{k},{p}")
                records.ball(key + "/before", previous)
                records.ball(key + "/after", current)
                break
            assert current > target, (sigma, k, p, current)
            previous = current
        else:
            raise AssertionError(f"Increase the prime limit for s={sigma}")


def rational_product(factors):
    if len(factors) <= 32:
        return math.prod(factors)
    middle = len(factors) // 2
    return rational_product(factors[:middle]) * rational_product(factors[middle:])


def principal_e1(z, key):
    # Horizontal continuation of the defining integral. The denominator's
    # imaginary part stays nonzero, and |z+u| >= |Im z| for real u.
    cutoff = 256
    integral = acb.integral(lambda u, _: (-u).exp() / (z + u), 0, cutoff)
    tail = (-arb(cutoff)).exp() / abs(z.imag)
    tail_radius = arb(0, tail.upper())
    e1 = (-z).exp() * (integral + acb(tail_radius, tail_radius))
    assert e1.overlaps(z.expint(1)), key
    if z.imag > 0:
        shift = arb.pi()
    else:
        assert z.imag < 0
        shift = -arb.pi()
    reflected = -(-z).ei() - acb(0, shift)
    assert reflected.overlaps(e1), (key, z, e1, reflected)
    with mp.workdps(115):
        point = mp.mpc(z.real.mid().str(112, radius=False), z.imag.mid().str(112, radius=False))
        approximate = mp_e1(point)
        for coordinate, component in ((e1.real, approximate.real), (e1.imag, approximate.imag)):
            lower = mp.mpf(coordinate.lower().str(112, radius=False))
            upper = mp.mpf(coordinate.upper().str(112, radius=False))
            slack = (1 + abs(component)) * mp.power(2, 16 - ctx.prec)
            assert lower - slack < component < upper + slack, key
    return e1


def check_quadrature(records, gamma1):
    u2, u100 = arb(2).log(), arb(100).log()
    for real in ("0.62", "1", "1.25"):
        a = acb(arb(real) - 1, gamma1)
        e1_at_100 = principal_e1(a * u100, f"quadrature/{real}/100")
        e1_at_2 = principal_e1(a * u2, f"quadrature/{real}/2")
        integral = acb.integral(lambda u, _: (-a*u).exp()/u, u2, u100)
        assert integral.overlaps(e1_at_2 - e1_at_100), real
        if real == "1.25":
            end = u100 + 1200
            integral = acb.integral(lambda u, _: (-a*u).exp()/u, u100, end)
            tail = (-(a.real * end)).exp() / (a.real * end)
            assert tail < arb((1, -400))
            enclosure = integral + acb(arb(0, tail.upper()), arb(0, tail.upper()))
            assert enclosure.overlaps(e1_at_100)
        records.exact(f"quadrature/{real}", "verified")
    conjugate = principal_e1(acb(-arb("0.38"), -gamma1) * u100, "quadrature/lower_half")
    upper = acb(-arb("0.38"), gamma1) * u100
    assert conjugate.overlaps(upper.expint(1).conjugate())
    records.exact("quadrature/conjugacy", "verified")


def cutoff_products(records, primes):
    rho = acb.zeta_zero(1)
    assert rho.real == arb(1) / 2 and rho.zeta().contains(0)
    gamma1 = rho.imag
    records.ball("zeta/gamma1", gamma1)
    records.exact("zeta/rho_on_critical_line", "Arb zeta_zero(1); zeta(rho) = 0")
    check_quadrature(records, gamma1)
    points = {sigma: acb(arb(sigma), gamma1) for sigma in SIGMAS}
    zetas = {sigma: s.zeta() for sigma, s in points.items() if sigma != "0.50"}
    for sigma, zeta in zetas.items():
        records.complex(f"zeta/{sigma}/value", zeta)

    beta_s = arb("0.75")
    hurwitz_quarter = acb(beta_s).zeta(acb(fmpq(1, 4)))
    hurwitz_three_quarters = acb(beta_s).zeta(acb(fmpq(3, 4)))
    beta = (hurwitz_quarter - hurwitz_three_quarters).real / arb(4)**beta_s
    lvalues = {"1": arb.pi() / 4, "0.75": beta}
    for sigma, value in lvalues.items():
        records.ball(f"chi4/{sigma}/value", value)

    raw = dict.fromkeys(SIGMAS, acb(1))
    products_chi = dict.fromkeys(lvalues, arb(1))
    prime_index = 0
    mertens = fmpq(1)
    for x in CUTOFFS:
        batch_factors = []
        while prime_index < len(primes) and primes[prime_index] <= x:
            p = primes[prime_index]
            prime_index += 1
            logp = arb(p).log()
            phase = acb(0, -gamma1 * logp).exp()
            for sigma, s in points.items():
                raw[sigma] /= 1 - phase * (-s.real * logp).exp()
            if p != 2:
                chi = 1 if p % 4 == 1 else -1
                products_chi["1"] /= arb(1) - chi * arb(fmpq(1, p))
                products_chi["0.75"] /= 1 - chi * (-beta_s * logp).exp()
            batch_factors.append(fmpq(p, p - 1))
        mertens *= rational_product(batch_factors)
        key = f"mertens/X{x}"
        # Hex keeps the complete reduced ratio compact and preserves every bit.
        records.exact(key + "/product_hex", f"{hex(int(mertens.numer()))}/{hex(int(mertens.denom()))}")
        records.exact(key + "/prime_count", prime_index)
        logx = arb(x).log()
        ratio = arb(mertens) / (arb.const_euler().exp() * logx)
        records.ball(key + "/ratio", ratio)
        records.ball(key + "/scaled_error", arb(x).sqrt() * (ratio - 1))
        for sigma, s in points.items():
            key = f"zeta/{sigma}/X{x}"
            e1 = principal_e1((s - 1) * logx, key)
            normalized = e1.exp() * raw[sigma]
            records.complex(key + "/E1", e1)
            records.complex(key + "/raw_product", raw[sigma])
            records.complex(key + "/normalized_product", normalized)
            if sigma == "0.50":
                modulus = abs(normalized)
                assert modulus > 0
                records.ball(key + "/normalized_modulus", modulus)
                records.ball(key + "/raw_modulus", abs(raw[sigma]))
            else:
                zeta = zetas[sigma]
                raw_error = abs(raw[sigma] - zeta)
                normalized_error = abs(normalized - zeta)
                records.ball(key + "/raw_error", raw_error)
                records.ball(key + "/normalized_error", normalized_error)
                if sigma == "1":
                    assert normalized_error < raw_error
        for sigma, target in lvalues.items():
            key = f"chi4/{sigma}/X{x}"
            records.ball(key + "/raw_product", products_chi[sigma])
            records.ball(key + "/raw_error", abs(products_chi[sigma] - target))
    records.exact("zeta/e1_cutoff_crosschecks", len(points) * len(CUTOFFS))
    records.exact("zeta/1/all_cutoffs_improved", True)


def main():
    records = start("suite3")
    primes = primes_through(CUTOFFS[-1])
    assert len(primes) == 78498 and primes == list(sieve.primerange(CUTOFFS[-1] + 1))
    mu = mobius_through(CUTOFFS[-1], primes)
    mertens_scan(records, mu)
    log_tail_examples(records, primes, mu)
    minimal_prime_counts(records, primes)
    cutoff_products(records, primes)
    records.save()


if __name__ == "__main__":
    main()
