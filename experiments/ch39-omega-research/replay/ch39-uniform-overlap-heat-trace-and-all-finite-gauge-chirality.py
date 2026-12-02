#!/usr/bin/env python3
"""Replay finite checks for the joint overlap-chirality and heat-weight result."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ORDINALS = "ch39-two-fixed-mass-actual-zeros.py"
INNER = "ch39-two-fixed-mass-joint-six-edge-density.py"
GROUP = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
DIGESTS = {
    ORDINALS: "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    INNER: "ca83ed56eebb842eb4c237d5b35a4bf068b026baee0862a413854990f78d3836",
    "ch39-two-fixed-mass-full-top-extended-joint-box.py":
        "a1c30f7b0ff6285967a2e835fa1bc6ad61246213bf87e6198f555a339bea984b",
    "ch39-single-cone-overlap-no-extra-chiral-pairs-smooth-bundle.md":
        "26d87ed4b6a36de3737faaf88c488bdad036451faf50e471665b6433d720788b",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
}
ETA = F(1, 50)
CELLS = (
    ("93.34", "93.38", 2, "0.000462851490"),
    ("93.38", "93.45", 16, "0.000193"),
    ("93.45", "93.49", 2, "0.000464422686"),
)
ERROR_CAP = "2e-8"
HEAT_ERROR = "1e-17"
SPREAD_CAP = "0.000465"


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def check_count():
    # One auxiliary Fourier mode has 4 spin times 2 taste components.
    # The chirality block has 2 spin times 2 taste components.
    for length in range(2, 10):
        representatives = range(-(length//2), (length+1)//2)
        for radius in (0, 1, length//2, length):
            count = sum(max(map(abs, k)) <= radius
                        for k in product(representatives, repeat=4))
            require(count == min(length, 2*radius+1)**4, "exact Fourier cube count")
        interior = (k for k in representatives if 0 < 2*abs(k) < length)
        require(all(2*length*(arb.pi()*k/length).sin().abs_lower() > 4*abs(k)
                    for k in interior),
                "strict interior coordinate difference bound")
    require(all((2*radius+1)**4-(2*radius-1)**4 == 64*radius**3+16*radius
                for radius in range(1, 20)), "exact four-dimensional shell polynomial")
    print("exact Fourier rank per chart: 8 min(L, 2R+1)^4; one chiral block: 4 per mode")


def check_free_units():
    # Test a nonzero sum and a nonintegral twist. The fifth step contributes
    # (sum x_i)^2 in the scalar limit and must appear in the dispersion.
    k = (F(5, 4), F(1, 2), F(3, 4), F(0))
    q = sum(x*x for x in k) + sum(k)**2
    require(q == F(69, 8) and q != sum(x*x for x in k), "five-step Q")
    previous = None
    for length in (128, 256, 512):
        phase = [2*arb.pi()*arb(x.numerator)/x.denominator/length
                 for x in (*k, -sum(k))]
        sin = [x.sin() for x in phase]
        w = sum(1-x.cos() for x in phase)
        s2 = sum(x*x for x in sin) - sum(sin)**2/5
        r = ((w-1)**2+s2).sqrt()
        overlap = 2*(1+(w-1)/r)*(length/(2*arb.pi()))**2
        scalar = (length/arb.pi())**2*sum((x/2).sin()**2 for x in phase)
        errors = tuple(abs(result-arb(q.numerator)/q.denominator)
                       for result in (overlap, scalar))
        require(all(0 < error < arb("0.06") for error in errors), "free mass units")
        if previous is not None:
            require(all(3*error < old for error, old in zip(errors, previous, strict=True)),
                    "low-momentum convergence at the chosen lengths")
        previous = errors
    print(f"free twisted Q={q}; both finite dispersions converge in the same units")


def check_density(cert, inner):
    require(CELLS[1] == (*inner["FULL_TOP"][:2], inner["CELLS"], "0.000193"),
            "same inner certificate")
    require(CELLS[0][1] == CELLS[1][0] and CELLS[1][1] == CELLS[2][0], "closed joins")
    lo, hi = F(CELLS[0][0])/10**9, F(CELLS[-1][1])/10**9
    require(0 < lo < hi < F(cert["RADIUS"]) <= inner["FLAVOR_RADIUS"], "common angle window")
    measure = (1-4*ETA)*2*(hi-lo)
    require(measure == F("2.76e-10"), "exact compact reflected measure")
    for n, _, _, u_bounds, d_bounds, stability in cert["ZEROS"]:
        u_lo, u_hi = map(F, u_bounds)
        abs_lo, abs_hi = sorted(abs(F(d)) for d in d_bounds)
        require(F(stability) > ETA
                and (ETA < u_lo < u_hi < F(1, 2)-ETA or F(1, 2)+ETA < u_lo < u_hi < 1-ETA)
                and lo < abs_lo <= abs_hi < hi, f"compact joint certificate at ordinal {n}")
    print(f"compact reflected measure at eta={ETA}: {measure} (2.76e-10)")


def check_group_normalization(group, reps):
    invariants = group["invariants"]
    b_dirac, matrix_dirac = group["dirac_group"](reps)
    require(b_dirac == (F(8, 3),)*3, "one Dirac layer per positive S-minus state")
    higgs_index, higgs_casimir = invariants(3, 2, 1)
    adjoint = group["ADJOINT"]
    sm_beta = tuple(F(3, 2)*b + F(1, 3)*h - F(11, 3)*a
                    for b, h, a in zip(b_dirac, higgs_index, adjoint, strict=True))
    sm_matrix = tuple(tuple(
        F(3, 2)*matrix_dirac[i][j] + 4*higgs_index[i]*higgs_casimir[j]
        + (F(2, 3)*adjoint[i]*higgs_index[i]-F(34, 3)*adjoint[i]**2 if i == j else 0)
        for j in range(3)) for i in range(3))
    require(sm_beta == group["SM_BETA"] and sm_matrix == group["SM_MATRIX"],
            "three Weyl families already present in both SM coefficients")
    print("exact group normalization: one Dirac layer, three Weyl families, spectator multiplicities")


def sector_bound(beta, matrix, row, top, two_pi):
    return (abs(top["ball"](top["dot"](row, beta)))/two_pi
            + sum(abs(top["ball"](x)) for x in top["project"](row, matrix))/(18*two_pi**2))


def check_perturbation(cert, sectors, c, d, top, end, tails):
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2
    z_bound = arb(1).exp()
    for row in cert["ROWS"]:
        total = sum(sector_bound(b, m, row, top, two_pi) for b, m in sectors[1:])
        require(total < 1000, "full vector field heat-weight coefficient")
        lipschitz = sum(abs(top["ball"](x)) for _, m in sectors[:1+len(cert["FIELDS"])]
                        for x in top["project"](row, m))/(81*norm)
        lipschitz += abs(top["ball"](top["dot"](row, c)))*z_bound/(2*two_pi*norm)
        require(lipschitz < arb("0.5"), "gauge row Lipschitz bound on enlarged tube")
    top_lipschitz = (arb(9)/2*z_bound + two_pi*sum(top["ball"](x) for x in d)/81)/norm
    require(top_lipschitz < arb("0.5"), "top row Lipschitz bound on enlarged tube")
    require(all(1000*tail < arb("1e-80") for tail in tails), "continuum omitted forcing")
    forcing = 1000*arb(HEAT_ERROR) + 2*arb("1e-80")
    bound = 2*forcing*((end/2).exp()-1)
    require(bound < arb(ERROR_CAP), "uniform ODE perturbation bound")
    require(arb(CELLS[-1][-1])+2*bound < arb(SPREAD_CAP), "joint spread margin")
    print(f"heat error <= {HEAT_ERROR}: solution error < {ERROR_CAP}, joint spread < {SPREAD_CAP}")


def replay_flow(cert):
    body = run_path(str(HERE/cert["BODY"]))
    top = body["top"]
    group = body["checked_source"](GROUP, top["prior"]["SOURCES"][GROUP])
    fields = cert["FIELDS"]
    require(fields == ((1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9),
                       (2, 1, 3, 9, 10**9), (-3, 2, 1, 15, 10**9),
                       (6, 1, 1, 9, 10**9), (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0)),
            "fixed seven scalar rows and five fermion charges")
    require((cert["KK"], cert["M0"], cert["STOP"]) == (2*10**16, 1000, "26.90320645")
            and top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "fixed energy and inputs")
    reps = tuple(row[:3] for row in fields[:5])
    check_group_normalization(group, reps)
    sectors = (
        (group["SM_BETA"], group["SM_MATRIX"]),
        *(body["scalar_coefficients"](row[:3], row[3], group) for row in fields),
        *(group["dirac_group"]((rep,)) for rep in reps),
    )
    end = arb(cert["STOP"])
    require(482963273787050 < cert["M0"]*end.exp() < 482963273787051, "fixed scale in GeV")
    c, d = top["top_coefficients"](group)
    tails = cert["spectral_tails"](body, top, end)
    flow = cert["make_flow_class"](top, sectors, c, d, *tails)
    check_perturbation(cert, sectors, c, d, top, end, tails)
    y_lo, _, y_hi = top["Y_TOP"]
    y_band = top["box"](y_lo, y_hi)
    for left, right, cells, cap in CELLS:
        start, stop = F(left)/10**9, F(right)/10**9
        edges = [start+(stop-start)*k/cells for k in range(cells+1)]
        worst = arb(0)
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            angle = top["ball"](lo).union(top["ball"](hi))
            require(0 < angle < arb(cert["RADIUS"]), "angle inside spectral tail window")
            state = flow(angle, y_band).end_state(end)
            require(all(x > arb("27.65") for x in state[:3]), "positive inverse couplings")
            d12, d23 = state[3:5]
            spread = max(abs(x).abs_upper() for x in (d12, d23, d12+d23))
            require(spread < arb(cap), f"joint spread on [{left}, {right}]")
            worst = max(worst, spread)
        print(f"closed [{left}, {right}] x 1e-9: {cells} cells, Delta <= {worst.str(16)} < {cap}",
              flush=True)


def main():
    ctx.prec, ctx.threads = 192, 1
    for name, expected in DIGESTS.items():
        require(sha256((HERE/name).read_bytes()).hexdigest() == expected, f"source digest: {name}")
    cert = run_path(str(HERE/ORDINALS))
    for name, digest in cert["DIGESTS"].items():
        cert["check_source"](name, digest)
    check_count()
    check_free_units()
    check_density(cert, run_path(str(HERE/INNER)))
    # Reuse the published total zero count and actual Hardy sign isolation.
    require(tuple(n for n, _ in cert["angles"]()) == (1665780304, 2852211511), "actual ordinals")
    replay_flow(cert)


if __name__ == "__main__":
    main()
