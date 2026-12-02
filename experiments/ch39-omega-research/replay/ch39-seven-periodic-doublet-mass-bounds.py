"""Enclose the seven sharp ranked mass bounds in the 1 TeV marginal box."""

from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
MARGINAL = "ch39-periodic-scalars-marginal-input-box.py"
PERIODIC = "ch39-periodic-scalars-zero-wilson-crossing.py"
SOURCES = {
    MARGINAL: "3de82607fa648a47b19bb640d44efce81f111880d8a99e372624e62b0f67c73c",
    PERIODIC: "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
}
# Lower endpoints in micro-GeV. Each upper endpoint is one micro-GeV higher.
MASS_LOWER = (1560252462, 960657683, 754958001, 642207518,
              568469237, 515428457, 474917645)


def main():
    ctx.prec, ctx.threads = 256, 1
    for source, digest in SOURCES.items():
        if sha256((HERE / source).read_bytes()).hexdigest() != digest:
            raise RuntimeError(f"source SHA-256 mismatch: {source}")
    marginal = run_path(str(HERE / MARGINAL))
    periodic = run_path(str(HERE / PERIODIC))
    exact, require, inside = (marginal[name] for name in ("exact", "require", "inside"))
    box = marginal["BOX"]
    pi = arb.pi()
    mu0, kk = 1000, 2 * 10**16

    def crossing(couplings):
        a1, a2, a3 = [4*pi*exact(g**-2) for g in couplings]
        t = pi*(5*a1 - 3*a2 - 2*a3)/22
        desired = pi*(-115*a1 + 333*a2 - 218*a3)/22
        return t, desired

    corners = dict(zip(map("".join, product("-+", repeat=3)), product(*box)))
    crossings = {label: crossing(g) for label, g in corners.items()}
    t_min, _ = crossings["+--"]
    t_max, _ = crossings["-++"]
    _, x_min = crossings["-+-"]
    _, x_max = crossings["+-+"]
    require(arb("24.6114") < t_min < t_max < arb("24.6598"),
            "all crossing logarithms are in the original high-scale window")
    require(arb("171.61") < x_min < x_max < arb("176.08"),
            "all required exposures are positive")
    a_min = (kk / (mu0*t_max.exp()))**2
    require(a_min > 150000, "lower proper-time endpoint over the box")
    theta_tail = periodic["flat_tail"](a_min)
    tail_bound = t_max*theta_tail
    require(theta_tail < arb("1e-65000") and tail_bound < arb("1e-65000"),
            "complete nonzero Kaluza–Klein tail and derivative")
    omitted = arb(0).union(tail_bound)

    for k in range(1, 8):
        # R = 7 delta' - k D'_m lies between -k and 7 delta'.
        require(150 - 5*k > 0 and -354 + 3*k < 0 and 204 - 14*theta_tail > 0,
                f"strict signs of the three correlated derivatives for rank {k}")

    t, x = crossings["-+-"]
    t_other, x_other = crossings["+-+"]
    no_tail_max = 7*t - x
    no_tail_min = 7*t_other - x_other
    inside(no_tail_min, "-3.53714569320", "-3.53714569319", "minimum of 7t-X")
    inside(no_tail_max, "0.74704124765", "0.74704124766", "maximum of 7t-X")
    require(no_tail_min + 7*omitted < 0, "the opposite corner has negative capacity")
    capacity = no_tail_max + 7*omitted
    require(0 < capacity < t, "each of the seven limiting equations has a finite root")
    mu = mu0*t.exp()

    def loss(mass):
        if mass == 0:
            return arb(0)
        zero_mode = periodic["exposure"](mass, mu, mu0, t, arb(0))
        return t - zero_mode + omitted

    print("maximizing corner g:", *(str(g) for g in corners["-+-"]))
    print("t, mu (GeV), X and F7:", *(y.str(26) for y in (t, mu, x, capacity)))
    print("rank, strict lower and upper mass brackets (GeV)")
    for rank, lower in enumerate(MASS_LOWER, 1):
        lo, hi = exact(lower)/10**6, exact(lower + 1)/10**6
        require(rank*loss(lo) < capacity < rank*loss(hi),
                f"opposite residual signs at the rank {rank} mass bracket")
        print(rank, f"{lower // 10**6}.{lower % 10**6:06d}",
              f"{(lower + 1) // 10**6}.{(lower + 1) % 10**6:06d}")

    loss_tev = loss(1000)
    require(2*loss_tev > capacity, "two masses at or above 1 TeV are impossible")
    require(2*loss(961) > capacity and 7*loss(475) > capacity,
            "at least six masses below 961 GeV and one below 475 GeV")
    print("2 D_1000 at the maximizing corner:", (2*loss_tev).str(26))


if __name__ == "__main__":
    main()
