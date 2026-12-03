"""Replay directed bounds for the conserved-source Regge exchange."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, arb, ctx

ROOT = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
PACKAGE = "experiments/ch39-omega-research"
SOURCES = {
    "regge.py": (
        "4c266e926d0d54246296dd8eaa7aae0e52ff6aff",
        "standalone/ch39-regge-all-actual-zeros/replay.py",
        "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf",
    ),
    "prime.py": (
        "31a3360bbac4e72767b4f10b344f66482c8b2904",
        "standalone/ch39-grounded-site-prime19-window/replay.py",
        "c639aeee3ba283888c7df7c432c7071c7aa9f5ba9f679fc17bf3b5811728d0ba",
    ),
}
HEIGHT = 8192
COUNT = 8049


def require(test, description):
    if not test:
        raise ArithmeticError(description)


def load_sources(directory, offline):
    loaded = {}
    for name, (pin, path, digest) in SOURCES.items():
        file = directory / name
        if offline:
            data = file.read_bytes()
        else:
            url = f"{ROOT}/{pin}/{PACKAGE}/{path}"
            with urlopen(url, timeout=20) as response:
                data = response.read(100_000)
        require(sha256(data).hexdigest() == digest, f"{name} SHA-256")
        if not offline:
            file.write_bytes(data)
        loaded[name] = run_path(str(file))
    loaded["regge.py"]["verify_inputs"](directory, offline)
    return loaded["regge.py"], loaded["prime.py"]


def source_model(regge, directory):
    graph = run_path(str(directory / "ch39-weighted-arc-zero-phase.py"))
    scalar_source = run_path(str(directory / "ch39-locking-scalar-spectrum.py"))
    supertrace = run_path(str(directory / "supertrace.py"))
    matching = run_path(str(directory / "ch39-shell-zero-mass-hierarchy.py"))
    _, inputs, fit = matching["parameters"]()
    response, all_responses = regge["verify_response"](graph)
    scalars = regge["scalar_masses"](scalar_source["spectrum"]()[0])
    rows = regge["verified_rows"](supertrace["heat_rows"], fit, all_responses, scalars, inputs)
    low, v, _, g5, g10 = fit(all_responses, arb(1), inputs)
    require(g5 < arb("1.25") and g10 < arb("1.25"), "uniform vector couplings")
    require(v < arb("7.63e14"), "uniform locking scale")
    # The two 24-fold irrational scalar rows are a conjugate pair.
    scalar_trace = 66*2 + 49*4 + 24*10 + 96*6 + 14*10 + 14*12 + 48
    require(scalar_trace == 1500, "exact locking scalar trace")
    require(sum(n * mass for mass, n in scalars).contains(scalar_trace),
            "locking scalar rows and exact trace agree")
    for g, expected in ((lambda kind: kind[0], (656, 210)),
                        (lambda kind: kind[1], (404, 381))):
        weights = [n * g(kind) for kind, n, _ in rows]
        require((sum(w for w in weights if w > 0),
                 -sum(w for w in weights if w < 0)) == expected, "signed heat census")

    mp = arb(regge["MP"])
    d_max = (1506 + 3 * (72 + 99) * arb("1.25")**2) * (arb("7.63e14") / mp)**2
    induced = (arb(404) / 6) * d_max / (2 * arb.pi() * 223)
    require(d_max < arb("9.013e-6") and induced < arb("4.34e-7"), "induced bound")

    # b = coefficient(response) * (gamma^2 + clock). Use monotonicity
    # of the pinned response and the exact matching exponent for its tail.
    geom = 3 * arb(5).sqrt() / 2
    clock = 30 + arb(1)/4 + arb(2)/15
    coefficient = 2 * arb.pi() / geom * (v / (low * mp))**2
    # Matching ratios eliminate the height-independent factors of the fit.
    eps_infinity = response(arb(1))
    ref_low, ref_v, *_ = fit(eps_infinity, arb(1), inputs)
    ref_coeff = 2 * arb.pi() / geom * (ref_v / (ref_low * mp))**2
    require(coefficient.contains(ref_coeff), "bare tail coefficient cross-check")

    def bare(gamma):
        eps = response(1 - 1 / (2 * (gamma**2 + arb(1)/4)))
        return ref_coeff * (eps / eps_infinity)**(arb(520)/7) * (gamma**2 + clock)

    return bare, coefficient, clock, d_max, induced


def tail_bounds(prime, coefficient, clock):
    # Count bound |N(t) - t log(t/(2 pi e))/(2 pi)| <= .4 log(t) + 10.
    t = arb(HEIGHT)
    log_t = t.log()
    second = ((t/(2*arb.pi())).log() + 1)/(2*arb.pi()*t)
    second += (2 * (arb(2)/5 * log_t + 10) + arb(1)/5)/t**2
    fourth_rational = prime["fourth_moment_bound"](HEIGHT)
    fourth = arb(fourth_rational.numerator) / fourth_rational.denominator
    scale = prime["SCALE"]
    center = prime["CENTER"]
    envelope = scale**4 * ((t/(t - center))**4 + 1)
    return envelope * fourth, envelope * coefficient * (second + clock * fourth)


def finite_sums(prime, bare):
    zeros = acb.zeta_zeros(1, COUNT + 1)
    require(len(zeros) == COUNT + 1 and arb(HEIGHT).zeta_nzeros() == COUNT, "total count")
    heights = [z.imag for z in zeros]
    require(all(z.real == arb(1)/2 and z.imag.is_finite() for z in zeros), "critical-line boxes")
    require(14 < heights[0] < 15 and heights[-2] < HEIGHT < heights[-1]
            and all(a < b for a, b in zip(heights, heights[1:])), "ordered disjoint boxes")
    log19 = arb(prime["PRIME"]).log()
    results = {name: [arb(0), arb(0), arb(0)] for name in ("W", "WP19")}
    for gamma in heights[:-1]:
        w = prime["window"](gamma)
        p19 = (145 + 17 * (gamma * log19).cos()) / 162
        b = bare(gamma)
        require(w > 0 and p19 > 0 and b > 0, "positive finite weights and stiffness")
        for name, weight in (("W", w), ("WP19", w * p19)):
            sums = results[name]
            sums[0] += weight
            sums[1] += weight * b
            sums[2] += weight / b
    return results


def report(directory, offline):
    ctx.prec = 192
    ctx.threads = 1
    regge, prime = load_sources(directory, offline)
    bare, coefficient, clock, d_max, induced = source_model(regge, directory)
    mass_tail, numerator_tail = tail_bounds(prime, coefficient, clock)
    print("height cutoff and count", HEIGHT, COUNT)
    print("uniform D cap", d_max.str(12))
    print("uniform induced-mean cap", induced.str(12))
    print("positive-ordinate weight tail cap", mass_tail.str(12))
    print("bare numerator tail cap", numerator_tail.str(12))
    for name, (weight, bare_sum, inverse_sum) in finite_sums(prime, bare).items():
        finite_mean = bare_sum / weight
        finite_residue = inverse_sum / weight
        require(finite_residue > 1/finite_mean, "strict finite Jensen inequality")
        coarse = ("52.95", "54.03") if name == "W" else ("52.91", "53.99")
        require(arb(coarse[0]) < finite_residue < arb(coarse[1]), "coarse bare residue bounds")
        lower = bare_sum / (weight + mass_tail)
        upper = (bare_sum + numerator_tail) / weight
        require(upper < arb(".03"), "full bare mean bound")
        require(1 / (upper + induced) > arb("49.52"), "full exchange bound")
        require(1 / (finite_mean + induced) > arb("49.55"), "finite exchange bound")
        print(name, "finite weight sum", weight.str(12))
        print(name, "finite E[b]", finite_mean.str(12))
        print(name, "finite 1/E[b]", (1/finite_mean).str(12))
        print(name, "finite E[1/b]", finite_residue.str(12))
        print(name, "full E[b] lower and upper bounds", lower.str(12), upper.str(12))
        print(name, "exchange lower bound, finite after coefficient averaging",
              (1/(finite_mean + induced)).str(12))
        print(name, "exchange lower bound, full after coefficient averaging",
              (1/(upper + induced)).str(12))


if __name__ == "__main__":
    require(__debug__, "the pinned checks require Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="read seven SHA-256-checked inputs locally")
    args = parser.parse_args()
    if args.pins is None:
        with TemporaryDirectory() as temporary:
            report(Path(temporary), offline=False)
    else:
        report(args.pins, offline=True)
