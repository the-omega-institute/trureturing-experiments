"""Certify the maximum clock prefix at A=16 with the calibrated six-face readings."""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, arb_series, ctx


def clock(scale, height):
    return scale**2 / (scale**2 + height*height)


def xi(s):
    return s*(s-1)/2 * (-s*arb.pi().log()/2).exp() * (s/2).gamma() * s.zeta()


def reference_clocks():
    s = arb_series([arb(1)/2, 1], prec=3)
    centre = xi(s)
    mass = centre[2]/centre[0]
    targets = []
    for j in range(1, 8):
        value = xi(s+j)
        targets.append(1 - value[1]/(2*j*mass*value[0]))
    return targets


def certify(replay_dir):
    angular = run_path(str(replay_dir / "ch39-six-face-angular-action.py"))
    flavor = angular["reference"]["invariant"]["flavor"]
    ctx.prec, ctx.cap = 320, 3
    phase_rate = flavor["geom"]["b"] - flavor["geom"]["a"]
    amplitude = angular["reference"]["C"]
    evaluate = flavor["reference_readout"]()
    targets = reference_clocks()
    bounds = [(arb(lo)**2, arb(hi)**2) for lo, hi in
              ((".003731", ".003733"), (".04182", ".04184"), (".22500", ".22502"))]
    bounds.append((arb(".00003079"), arb(".00003081")))

    # The free first mass specifies a unique probability law on these eight ordinates.
    indices = [93, 95, 96, 164, 238, 396, 752, 5330]
    heights = [acb.zeta_zero(i).imag for i in indices]
    rows = [[arb(1)]*len(heights)]
    rows.extend([clock(16*j, h) for h in heights] for j in range(1, 7))
    rows.append([1] + [0]*(len(heights)-1))
    rhs = [1, *targets[:6], arb(".11153640641347128")]
    weights = arb_mat(rows).solve(arb_mat([[v] for v in rhs])).entries()
    assert all(w > 0 for w in weights)
    readings = []
    for h in heights:
        phase = (amplitude*(phase_rate*h).cos()).acos()/3
        a, b, c, cp = evaluate(acb(0, phase).exp())
        readings.append((c*c, b*b*(1-c*c), a*a*(1-c*c), cp))
    for k, (lo, hi) in enumerate(bounds):
        mean = sum(w*row[k] for w, row in zip(weights, readings, strict=True))
        assert lo < mean < hi
    held = sum(w*clock(112, h) for w, h in zip(weights, heights, strict=True)) - targets[6]
    print("first six clocks, four strict windows; held-out seventh excess", held.str(20))
    assert arb("3.59650e-11") < held < arb("3.59651e-11")

    # t = (16 gamma_1 / h)^2. R lies in the span of the first seven clock functions.
    g2 = acb.zeta_zero(1).imag**2
    coef = [16, -39897, 1438617, -17782646, 89670841, -201367733, 197902921, -69818916]

    def basis(t):
        return [1] + [j*j*t/(g2+j*j*t) for j in range(1, 8)]

    def rational(t):
        numerator = arb(coef[-1])
        for c in reversed(coef[:-1]):
            numerator = numerator*t + c
        return numerator / prod(1+j*j*t/g2 for j in range(1, 8))

    nodes = [arb(i)/7 for i in range(8)]
    beta = arb_mat([basis(t) for t in nodes]).solve(arb_mat([[rational(t)] for t in nodes])).entries()
    mean = beta[0] + sum(b*d for b, d in zip(beta[1:], targets, strict=True))
    assert mean > 100

    def normalized(x, k):
        lo, hi = bounds[k]
        return (2*x-lo-hi)/(hi-lo)

    p = arb(".51146606")

    def score(angle):
        return (p*normalized(angular["up"](angle)-angular["up_error"], 0)
                - (1-p)*normalized(angular["cp"](angle), 3))

    # An enclosure for every phase, with the derivative evaluated over the full cell.
    pieces = 8192
    radius = arb.pi()/(2*pieces)
    for k in range(pieces):
        angle = (2*k+1)*radius
        local = arb_series([angle+arb(0, radius), 1], prec=2)
        assert score(angle) - radius*score(local)[1].abs_upper() > -25

    first = acb.zeta_zeros(1, 1025)
    for h in (v.imag for v in first[:-1]):
        assert score(phase_rate*h) - rational(256*g2/(h*h)) > -60
    top = 256*g2 / first[-1].imag**2
    for k in range(128):
        cell = (2*k+1)*top/256 + arb(0, top/256)
        assert rational(cell) < 35
    # For open or closed flavor windows E[score_true] <= 1. Combining with the
    # spectral bound gives E[R] < 61. The calibrated target instead exceeds 100.
    l1 = sum(abs(b) for b in beta[1:])
    discrepancy = (mean-61)/l1
    assert discrepancy > arb("2.8938e-16")
    assert beta[-1] < 0
    last_excess = (mean-61) / (-beta[-1])
    print("minimum seventh excess given six exact clocks", last_excess.str(17))
    print("reference rational mean", mean.str(16), "clock error lower bound", discrepancy.str(16))


if __name__ == "__main__":
    certify(Path(__file__).resolve().parent)
