"""Replay the orbit-word counts, transport budgets, and nineteen-state trace."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, product
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def shell_orbits():
    source = Path(__file__).with_name("ch39-nineteen-lattice-shells.py")
    require(sha256(source.read_bytes()).hexdigest() ==
            "0e86125c3515d7faddb093857bd0dde465ef10fe619dd322b8da97fb3cce3b93",
            "published nineteen-point enumerator")
    sites = sorted(run_path(str(source))["shell"](867))
    rotation = {(x, y, z): (y, z, x) for x, y, z in sites}
    require(len(sites) == 19 and set(rotation.values()) == set(sites), "closed shell")
    orbits = sorted({tuple(sorted({v, w, rotation[w]})) for v, w in rotation.items()})
    require(Counter(map(len, orbits)) == {1: 1, 3: 6}, "C3 orbits")
    require(((17, 17, 17),) in orbits, "fixed site")
    return sites, rotation, orbits


def word_counts(orbit_count):
    words = [()] + list(product(range(orbit_count), repeat=2))
    reversal = {word: word[::-1] for word in words}
    fixed = sum(reversal[word] == word for word in words)
    require(all(reversal[reversal[word]] == word for word in words), "reversal involution")
    pairs = sum(word < reversal[word] for word in words)
    require((len(words), fixed, pairs) == (50, 8, 21), "word space and trace")
    return fixed + pairs, pairs


def column_loads(weights, receivers):
    require(all(sum(row) == 1 and min(row) >= 0 for row in weights), "source budgets")
    return [sum(row[a] for row in weights) for a in range(receivers)]


def transport(sources, receivers):
    mean = Fraction(sources, receivers)
    dense = [[Fraction(1, receivers)] * receivers for _ in range(sources)]
    # Common denominator r for both sets of intervals on [0, sr].
    sparse = [
        [Fraction(max(0, min((b + 1) * receivers, (a + 1) * sources)
                      - max(b * receivers, a * sources)), receivers)
         for a in range(receivers)]
        for b in range(sources)
    ]
    for weights in (dense, sparse):
        require(column_loads(weights, receivers) == [mean] * receivers, "column budgets")
    sparse_edges = sum(weight > 0 for row in sparse for weight in row)
    require(gcd(sources, receivers) == 1 and sparse_edges == sources + receivers - 1,
            "minimum weighted support")
    require(len({sum(weight > 0 for weight in row) for row in sparse}) > 1,
            "weighted example is irregular")
    degrees = [(d, e) for d in range(1, receivers + 1) for e in range(1, sources + 1)
               if sources * d == receivers * e]
    require(degrees == [(receivers, sources)], "positive biregular graph must be complete")

    skew = [row.copy() for row in dense]
    skew[0][0] += Fraction(1, 2 * receivers)
    skew[0][1] -= Fraction(1, 2 * receivers)
    require(column_loads(skew, receivers) != [mean] * receivers, "unequal-load control")
    return [column_loads(weights, receivers) for weights in (dense, sparse, skew)]


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def gibbs_checks(sites, rotation, sources, receivers, loads):
    size = len(sites)
    index = {site: i for i, site in enumerate(sites)}
    cyclic = acb_mat(size, size)
    for site, rotated in rotation.items():
        cyclic[index[rotated], index[site]] = 1
    coupling = ball(Fraction(1, 20_000_000))
    tau0 = coupling**2
    temperature = Fraction(receivers, sources)
    pi_i = acb(0, arb.pi())
    gamma = ball("573.61461052675813")
    prime_sum = sum(acb(0, gamma * arb(p).log()).exp() for p in (2, 3, 5)) / 3
    angle = ball("0.00000000679027")
    cases = [("zero angle", arb(0), prime_sum),
             ("aligned phase", angle, (-pi_i * (angle + ball("0.5"))).exp()),
             ("common-height prime phases", angle, prime_sum),
             ("negative angle with prime phases", -angle, prime_sum)]
    for label, d, phase in cases:
        amplitude = (1 - (2 * pi_i * d).exp()) * phase
        h = (cyclic * amplitude + cyclic.transpose() * amplitude.conjugate()) / 2
        real, shifted_imag = amplitude.real, arb(3).sqrt() * amplitude.imag
        eigenvalues = (real, (-real - shifted_imag) / 2, (-real + shifted_imag) / 2)
        tau = ball(temperature) * tau0
        spectral_z = sum(m * (-coupling * e / tau).exp()
                         for m, e in zip((7, 6, 6), eigenvalues)) / size
        matter_fixture = 2 * d**2
        effective = matter_fixture - tau * spectral_z.log()
        for name, column_load in zip(("dense", "sparse", "unequal"), loads):
            logs = {}
            for load in set(column_load):
                boltzmann = (h * (-ball(load) * coupling / tau0)).exp()
                trace = sum(boltzmann[i, i] for i in range(size)) / size
                require(trace.real > 0 and trace.imag.contains(0), "normalized site trace")
                logs[load] = trace.real.log()
            microscopic = (sources * matter_fixture
                           - tau0 * sum(logs[load] for load in column_load)) / sources
            if name == "unequal" and not d.is_zero():
                require(microscopic < effective, f"{label}: strict Jensen comparison")
            else:
                require(microscopic.overlaps(effective)
                        and abs(microscopic - effective) < arb("1e-53"),
                        f"{label}: equality of Gibbs potentials")
        print(f"Gibbs trace from the 19x19 site matrix: {label}; equality and control passed")


def main():
    ctx.prec, ctx.threads = 192, 1
    sites, rotation, orbits = shell_orbits()
    print("867-shell C3 orbits:", orbits)
    receivers, sources = word_counts(len(orbits))
    print(f"reversal: dimension=50 trace=8 even={receivers} odd={sources}")
    temperature = Fraction(receivers, sources)
    no_empty = Fraction(receivers - 1, sources)
    require((temperature, no_empty) == (Fraction(29, 21), Fraction(4, 3)), "temperature ratios")
    totals = list(accumulate(sum(gcd(p, q) == 1 for p in range(1, q)) for q in range(1, 30)))
    require(tuple(1 + 2 * totals[cap - 1] for cap in (28, 29)) == (483, 539),
            "published integer enumeration")
    print(f"temperature={temperature}; no empty word={no_empty}; ratio counts=483,539")
    loads = transport(sources, receivers)
    print("per-source budget=1; equal column load=21/29; dense edges=609; minimum weighted edges=49")
    gibbs_checks(sites, rotation, sources, receivers, loads)


if __name__ == "__main__":
    main()
