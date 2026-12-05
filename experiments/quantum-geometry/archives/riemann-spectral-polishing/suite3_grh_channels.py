"""Exact sieving, character energies and square/cube prime-power offsets."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from flint import acb, arb, ctx, fmpq

from compare import critical_zeros, maximum, rounds_to, run


MODULI = (3, 4, 5, 7, 8, 12)
SCALES = (6, 8, 10, 12, 14)
GENERATORS = {
    3: ((2, 2),), 4: ((3, 2),), 5: ((2, 4),), 7: ((3, 6),),
    8: ((7, 2), (5, 2)), 12: ((5, 2), (7, 2)),
}


def as_arb(rational):
    return arb(fmpq(rational.numerator, rational.denominator))


def sieve(limit):
    prime_flags = bytearray(b"\x01") * (limit + 1)
    prime_flags[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if prime_flags[p]:
            prime_flags[p * p:limit + 1:p] = bytes((limit - p * p) // p + 1)
    return [p for p, flag in enumerate(prime_flags) if flag]


def prime_powers(primes, limit):
    powers = []
    for p in primes:
        value, exponent = p * p, 2
        if value > limit:
            break
        while value <= limit:
            powers.append((value, p, exponent))
            value *= p
            exponent += 1
    return sorted(powers)


def character_table(q, out):
    units = [a for a in range(q) if gcd(a, q) == 1]
    generators = GENERATORS[q]
    indices = list(product(*(range(order) for _, order in generators)))
    coordinate = {}
    for idx in indices:
        a = 1
        for (generator, _), exponent in zip(generators, idx, strict=True):
            a = a * pow(generator, exponent, q) % q
        assert a not in coordinate
        coordinate[a] = idx
    assert set(coordinate) == set(units)
    assert all(coordinate[a * b % q] == tuple((i + j) % order for i, j, (_, order)
               in zip(coordinate[a], coordinate[b], generators, strict=True))
               for a, b in product(units, repeat=2))
    table = []
    pi = arb.pi()
    for index in indices:
        row = []
        for unit in units:
            phase = sum((Fraction(i * j, order) for i, j, (_, order)
                         in zip(index, coordinate[unit], generators, strict=True)), Fraction())
            phase %= 1
            row.append(acb(1) if phase == 0 else acb(0, 2 * pi * as_arb(phase)).exp())
        table.append(row)
    for j, row in enumerate(table):
        for k, other in enumerate(table):
            residual = sum(x * y.conjugate() for x, y in zip(row, other, strict=True))
            residual -= len(units) * int(j == k)
            assert residual.contains(0)
    out.fact(f"q{q}/characters", {"generators_and_orders": generators,
                                 "unit_coordinates": coordinate, "character_indices": indices})
    return units, indices, table


def power_residues(q, units, indices, table, out):
    phi = len(units)
    squares = {a: [b for b in units if pow(b, 2, q) == a] for a in units}
    cubes = {a: [b for b in units if pow(b, 3, q) == a] for a in units}
    c2 = {a: len(squares[a]) for a in units}
    c3 = {a: len(cubes[a]) for a in units}
    assert sum(c2.values()) == sum(c3.values()) == phi
    if q == 7:
        assert c3 == {1: 3, 2: 0, 3: 0, 4: 0, 5: 0, 6: 3}
    else:
        assert phi % 3 != 0 and all(count == 1 for count in c3.values())

    orders = [order for _, order in GENERATORS[q]]
    quadratic_indices = []
    for index, row in zip(indices, table, strict=True):
        # Doubling the dual group coordinate tests chi^2 = chi_0 exactly.
        square_is_principal = all(2 * j % order == 0 for j, order in zip(index, orders, strict=True))
        if square_is_principal and any(index):
            quadratic_indices.append(index)
        coefficient = sum(c2[a] * weight.conjugate() for a, weight in zip(units, row, strict=True))
        residual = coefficient - phi * int(square_is_principal)
        key = f"q{q}/c2_fourier/chi_{'_'.join(map(str, index))}"
        out.ball(f"{key}/real", coefficient.real)
        out.ball(f"{key}/imag", coefficient.imag)
        out.zero(f"{key}/residual_real", residual.real)
        out.zero(f"{key}/residual_imag", residual.imag)

    r2 = len(quadratic_indices)
    assert r2 == c2[1] - 1 == (3 if q in (8, 12) else 1)
    assert sum((count - 1) ** 2 for count in c2.values()) == r2 * phi
    out.fact(f"q{q}/power_residues", {
        "phi": phi, "c2": c2, "c3": c3, "r2": r2,
        "nonprincipal_real_quadratic_indices": quadratic_indices,
        "quadratic_bias_energy_per_X": str(Fraction(r2, phi)),
    })
    return squares, cubes, r2


def channel_counts(q, cutoffs, primes_and_logs, powers, logs):
    pi = Counter()
    theta = [arb(0) for _ in range(q)]
    higher_counts = [Counter() for _ in range(q)]
    chebyshev_square = [arb(0) for _ in range(q)]
    chebyshev_higher = [arb(0) for _ in range(q)]
    chebyshev_cube = [arb(0) for _ in range(q)]
    chebyshev_fourth_and_up = [arb(0) for _ in range(q)]
    indexed = 0
    power_index = 0
    for cutoff in cutoffs:
        while indexed < len(primes_and_logs) and primes_and_logs[indexed][0] <= cutoff:
            p, logp = primes_and_logs[indexed]
            a = p % q
            if gcd(a, q) == 1:
                pi[a] += 1
                theta[a] += logp
            indexed += 1
        while power_index < len(powers) and powers[power_index][0] <= cutoff:
            value, p, exponent = powers[power_index]
            a = value % q
            if gcd(a, q) == 1:
                higher_counts[a][exponent] += 1
                if exponent == 2:
                    chebyshev_square[a] += logs[p]
                else:
                    chebyshev_higher[a] += logs[p]
                    if exponent == 3:
                        chebyshev_cube[a] += logs[p]
                    else:
                        chebyshev_fourth_and_up[a] += logs[p]
            power_index += 1
        yield pi.copy(), theta[:], [counter.copy() for counter in higher_counts], (
            chebyshev_square[:], chebyshev_higher[:], chebyshev_cube[:], chebyshev_fourth_and_up[:])


def parseval(out, key, values, center, characters):
    phi = len(values)
    left = sum((x - center / phi) ** 2 for x in values)
    principal = sum(values) - center
    radial = principal ** 2 / phi
    direction = []
    for index, row in enumerate(characters[1:], 1):
        coefficient = sum(value * weight.conjugate() for value, weight
                          in zip(values, row, strict=True))
        out.ball(f"{key}/character_{index}/real", coefficient.real)
        out.ball(f"{key}/character_{index}/imag", coefficient.imag)
        direction.append((coefficient.real ** 2 + coefficient.imag ** 2) / phi)
    directional = sum(direction)
    # Independent projection onto the zero-sum subspace.
    centered_mean = sum(values) / phi
    out.zero(f"{key}/directional_projection_check",
             directional - sum((value - centered_mean) ** 2 for value in values))
    out.zero(f"{key}/Parseval_check", left - radial - directional)
    out.ball(f"{key}/radial", radial)
    out.ball(f"{key}/directional", directional)
    out.ball(f"{key}/total", left)
    out.ball(f"{key}/directional_share", directional / left)
    return directional


def channels(out, key, q, y, x, cutoff, units, table, residues, data, primes, logs):
    pi, theta, higher_counts, (square_cheb, higher_cheb, cube_cheb, fourth_and_up_cheb) = data
    squares, cubes, r2 = residues
    phi = len(units)
    sqrtx = x.sqrt()
    logx = x.log()
    li2 = arb(2).li()
    li = x.li() - li2
    half_li_sqrt = (sqrtx.li() - li2) / 2
    psi = {}
    sqrt_cutoff = isqrt(cutoff)
    by_base_square = Counter(p % q for p in primes[:bisect_right(primes, sqrt_cutoff)])
    cube_primes = primes[:bisect_right(primes, cutoff, key=lambda p: p ** 3)]
    by_base_cube = Counter(p % q for p in cube_primes)
    cube_ratio_cheb = 1 / sqrtx.root(3)
    li_cbrt = x.root(3).li() - li2
    cube_ratio_pi = li_cbrt / (3 * half_li_sqrt)
    cheb_offset = {}
    out.ball(f"{key}/X", x)
    out.ball(f"{key}/li", x.li())
    out.ball(f"{key}/Li", li)
    out.ball(f"{key}/Li_sqrt_over_2", half_li_sqrt)
    out.ball(f"{key}/X_to_minus_one_sixth", cube_ratio_cheb)
    out.ball(f"{key}/Li_cbrt_over_3", li_cbrt / 3)
    for a in units:
        channel = f"{key}/a{a}"
        counts = higher_counts[a]
        count_increment = sum((Fraction(count, exponent) for exponent, count in counts.items()), Fraction())
        pi_weighted = Fraction(pi[a]) + count_increment
        expected = as_arb(Fraction(len(squares[a]), phi))
        assert counts[2] == sum(by_base_square[b] for b in squares[a])
        independent_square = sum((logs[p] for p in primes[:bisect_right(primes, sqrt_cutoff)]
                                  if p % q in squares[a]), arb(0))
        out.zero(f"{channel}/square_log_check", square_cheb[a] - independent_square)
        assert counts[3] == sum(by_base_cube[b] for b in cubes[a])
        independent_cube = sum((logs[p] for p in cube_primes if p % q in cubes[a]), arb(0))
        out.zero(f"{channel}/cube_log_check", cube_cheb[a] - independent_cube)
        psi[a] = theta[a] + square_cheb[a] + higher_cheb[a]
        cheb_offset[a] = (psi[a] - theta[a]) / sqrtx
        from_squares = square_cheb[a] / sqrtx
        from_higher = higher_cheb[a] / sqrtx
        out.zero(f"{channel}/Cheb_square_plus_higher_check", cheb_offset[a] - from_squares - from_higher)
        from_cubes = cube_cheb[a] / sqrtx
        from_fourth_and_up = fourth_and_up_cheb[a] / sqrtx
        out.zero(f"{channel}/Cheb_square_cube_and_higher_check",
                 cheb_offset[a] - from_squares - from_cubes - from_fourth_and_up)
        pi_cubes = Fraction(counts[3], 3)
        pi_fourth_and_up = sum((Fraction(count, exponent) for exponent, count in counts.items()
                               if exponent >= 4), Fraction())
        assert count_increment == Fraction(counts[2], 2) + pi_cubes + pi_fourth_and_up
        offsets = {
            "psi_minus_theta_over_sqrtX": cheb_offset[a],
            "Pi_minus_pi_over_half_Li_sqrtX": as_arb(count_increment) / half_li_sqrt,
            "Pi_minus_pi_times_logX_over_sqrtX": as_arb(count_increment) * logx / sqrtx,
        }
        out.fact(channel, {
            "pi": pi[a], "Pi": str(pi_weighted), "Pi_minus_pi": str(count_increment),
            "power_counts_by_exponent": dict(sorted(counts.items())),
            "c": len(squares[a]), "c_over_phi": str(Fraction(len(squares[a]), phi)),
        })
        c3_over_phi = Fraction(len(cubes[a]), phi)
        out.fact(f"{channel}/cube", {
            "c3": len(cubes[a]), "c3_over_phi": str(c3_over_phi),
            "prime_cube_count": counts[3], "Pi_cube_component": str(pi_cubes),
            "Pi_exponents_ge_4_component": str(pi_fourth_and_up),
        })
        out.ball(f"{channel}/theta", theta[a])
        out.ball(f"{channel}/psi", psi[a])
        out.ball(f"{channel}/Cheb_square_component", from_squares)
        out.ball(f"{channel}/Cheb_higher_component", from_higher)
        out.ball(f"{channel}/Pi_square_component_over_half_Li_sqrtX",
                 as_arb(Fraction(counts[2], 2)) / half_li_sqrt)
        out.ball(f"{channel}/Pi_higher_component_over_half_Li_sqrtX",
                 as_arb(count_increment - Fraction(counts[2], 2)) / half_li_sqrt)
        for label, value in offsets.items():
            out.ball(f"{channel}/{label}", value)
            out.ball(f"{channel}/{label}_minus_c_over_phi", value - expected)

        cheb_cube_offset = as_arb(c3_over_phi) * cube_ratio_cheb
        pi_cube_offset = as_arb(c3_over_phi) * cube_ratio_pi
        cheb_square_residual = cheb_offset[a] - expected
        cheb_residual = cheb_square_residual - cheb_cube_offset
        pi_residual = offsets["Pi_minus_pi_over_half_Li_sqrtX"] - expected - pi_cube_offset
        out.ball(f"{channel}/Cheb_cube_component", from_cubes)
        out.ball(f"{channel}/Cheb_exponents_ge_4_component", from_fourth_and_up)
        out.ball(f"{channel}/Pi_cube_component_over_half_Li_sqrtX", as_arb(pi_cubes) / half_li_sqrt)
        out.ball(f"{channel}/Pi_exponents_ge_4_component_over_half_Li_sqrtX",
                 as_arb(pi_fourth_and_up) / half_li_sqrt)
        out.ball(f"{channel}/Cheb_cube_offset", cheb_cube_offset)
        out.ball(f"{channel}/Pi_cube_offset", pi_cube_offset)
        out.ball(f"{channel}/R3_psi_minus_theta", cheb_residual)
        out.ball(f"{channel}/R3_Pi_minus_pi", pi_residual)
        if q == 7 and y == 14 and a in (1, 6):
            assert abs(cheb_residual) < abs(cheb_square_residual)
            assert rounds_to(cheb_square_residual, {1: "0.046748", 6: "0.055554"}[a])
            assert rounds_to(cheb_residual, {1: "-0.001738", 6: "0.007068"}[a])
    for a in units:
        for b in units:
            if squares[a] and not squares[b]:
                gap = ((theta[a] - theta[b]) - (psi[a] - psi[b])) / sqrtx
                target = -as_arb(Fraction(len(squares[a]) - len(squares[b]), phi))
                pair = f"{key}/QR{a}_QNR{b}"
                out.zero(f"{pair}/offset_identity_check", gap - cheb_offset[b] + cheb_offset[a])
                out.ball(f"{pair}/gap", gap)
                out.ball(f"{pair}/gap_minus_target", gap - target)
    theta_directional = parseval(out, f"{key}/theta_energy", [theta[a] for a in units], x, table)
    psi_directional = parseval(out, f"{key}/psi_energy", [psi[a] for a in units], x, table)
    parseval(out, f"{key}/pi_energy", [arb(pi[a]) for a in units], li, table)
    if y == 14:
        baseline = as_arb(Fraction(r2, phi) * cutoff)
        out.ball(f"{key}/quadratic_bias_energy", baseline)
        for label, energy in (("theta", theta_directional), ("psi", psi_directional)):
            out.ball(f"{key}/{label}_energy/directional_minus_quadratic_bias", energy - baseline)
            out.ball(f"{key}/{label}_energy/directional_over_quadratic_bias", energy / baseline)


def chapter_prime_benchmark(out, x, data):
    pi = data[0]
    counts = [pi[a] for a in range(1, 7)]
    total = sum(counts)
    max_percent = 100 * max(Fraction(abs(6 * c - total), total) for c in counts)
    out.fact("section39.10/q7/y10", {"counts_a1_through_a6": counts, "total": total,
                                     "max_relative_share_percent": str(max_percent)})
    assert rounds_to(as_arb(max_percent), "1.42")
    out.ball("section39.10/q7/y10/max_relative_share_percent", as_arb(max_percent))
    for name, main_term in (("Li", x.li() - arb(2).li()), ("li", x.li())):
        normalized_error = maximum(abs(c - main_term / 6) for c in counts) / x
        assert rounds_to(normalized_error, "0.0005")
        out.ball(f"section39.10/q7/y10/max_abs_error_over_X/{name}", normalized_error)


def integrated_explicit(out, primes_and_logs, powers, logs):
    y = 7
    x = arb(y).exp()
    sqrtx = x.sqrt()
    cutoff = int(x.floor().unique_fmpz())
    gamma_e = arb.const_euler()
    zeros = critical_zeros(24, out)
    coefficients = [1 / (arb(fmpq(1, 4)) + t ** 2) for t in zeros]
    head = 2 * sqrtx * sum(c * (y * t).cos() for c, t in zip(coefficients, zeros, strict=True))
    first = [(p, logp) for p, logp in primes_and_logs if p <= cutoff]
    higher = [(value, logs[p]) for value, p, _ in powers if value <= cutoff]
    mangoldt = first + higher
    u = x * sum(weight / value for value, weight in mangoldt) - sum(weight for _, weight in mangoldt)
    u += (1 + gamma_e - y) * x
    z = arb(-y).exp()
    trivial = 1 - z.atanh() / z - (1 - z ** 2).log() / 2
    series = sum((z ** (2 * n) / (2 * n * (2 * n + 1)) for n in range(1, 33)), arb(0))
    remainder = z ** 66 / (66 * 67 * (1 - z ** 2))
    assert abs(trivial - series) < remainder + arb(2) ** (10 - ctx.prec)
    sieve_side = u - (2 * arb.pi()).log() + trivial
    tail = sqrtx * (2 + gamma_e - (4 * arb.pi()).log() - 2 * sum(coefficients))
    gap = head - sieve_side
    assert 0 < gap < tail
    for x_value, book in ((head, "-0.0944"), (sieve_side, "-0.1145"),
                          (gap, "0.0200"), (tail, "0.4346")):
        assert rounds_to(x_value, book)
    out.fact("section39.10/y7/counts", {"cutoff": cutoff, "prime_terms": len(first),
                                        "higher_power_terms": len(higher)})
    for label, value in {"head": head, "sieve_side": sieve_side, "gap": gap,
                         "RH_tail_bound": tail, "U": u, "T": trivial}.items():
        out.ball(f"section39.10/y7/{label}", value)


def calculate(out):
    exponentials = [arb(y).exp() for y in SCALES]
    cutoffs = [int(x.floor().unique_fmpz()) for x in exponentials]
    assert cutoffs[-1] == 1202604
    primes = sieve(cutoffs[-1])
    powers = prime_powers(primes, cutoffs[-1])
    logs = {p: arb(p).log() for p in primes}
    primes_and_logs = list(logs.items())
    out.fact("sieve", {"cutoffs": dict(zip(SCALES, cutoffs, strict=True)),
                      "max_prime_count": len(primes), "higher_prime_powers": len(powers)})
    for q in MODULI:
        units, indices, table = character_table(q, out)
        residues = power_residues(q, units, indices, table, out)
        datasets = channel_counts(q, cutoffs, primes_and_logs, powers, logs)
        for y, cutoff, data in zip(SCALES, cutoffs, datasets, strict=True):
            channels(out, f"q{q}/y{y}/floor", q, y, arb(cutoff), cutoff,
                     units, table, residues, data, primes, logs)
            if q == 7 and y == 10:
                x = exponentials[SCALES.index(y)]
                channels(out, f"q{q}/y{y}/exp", q, y, x, cutoff, units, table, residues, data, primes, logs)
                chapter_prime_benchmark(out, x, data)
    integrated_explicit(out, primes_and_logs, powers, logs)


if __name__ == "__main__":
    run("suite3", calculate)
