"""Enclose the fixed-mass two-loop spread on the 1 TeV marginal box."""
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
FLOW = "ch39-periodic-scalars-two-loop-flow.py"
INPUTS = "ch39-periodic-scalars-marginal-input-box.py"
SOURCE_DIGESTS = {
    FLOW: "cc71c84cf431870984de4fd49d9f3990eb016f4e78dacb77b0706e6eb09f4a67",
    INPUTS: "3de82607fa648a47b19bb640d44efce81f111880d8a99e372624e62b0f67c73c",
}
D12 = (1, -1, 0)
D23 = (0, 1, -1)


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def verify(digests):
    for name, digest in digests.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)


def print_balls(label, *values):
    print(label, *(value.str(12) for value in values))


def check_early_bounds(source, old, betas, matrices, trace_five, tail):
    ball, dot, project = (source[key] for key in ("ball", "dot", "project"))
    a28 = (arb(2 * 10**13) * (-arb(28)).exp())**2
    scalar = old["flat_tail"](a28)
    # exposure_constants verifies the Gram inequality excluding s(h) <= 0.12.
    fermion = trace_five * (-(a28 - 5) * ball("0.12")).exp()
    twopi, norm = 2 * arb.pi(), 8 * arb.pi()**2
    require(all(matrix[i][j] >= 0 for matrix in matrices
                for i in range(3) for j in range(3) if i != j),
            "cooperative full and truncated fields in the positive orthant")
    for direction in ((1, 0, 0), (0, 1, 0), (0, 0, 1), source["P"]):
        rows = [project(direction, matrix) for matrix in matrices]
        omit = sum(weight * (abs(ball(dot(direction, beta))) / twopi
                             + sum(map(abs, map(ball, row))) / (10 * norm))
                   for weight, beta, row in zip((scalar, scalar, fermion),
                                                betas[1:], rows[1:], strict=True))
        require(omit < tail, "omitted forcing in each integrated row")
        lipschitz = sum(abs(ball(entry)) for row in rows[:3] for entry in row)
        require(lipschitz / (100 * norm) < ball("0.25"), "early Lipschitz bound")
    for direction, ceiling in ((D12, "-0.93"), (D23, "-0.52"), (source["P"], "-6.39")):
        beta = dot(direction, betas[0]) + sum(min(0, dot(direction, b)) for b in betas[1:3])
        adverse = sum(max(0, -entry) for matrix in matrices[:3]
                      for entry in project(direction, matrix))
        omitted = tail if direction == source["P"] else 2 * tail
        upper = -ball(beta) / twopi + ball(adverse) / (10 * norm) + omitted
        require(upper < ball(ceiling), f"early slope for {direction}: {upper}")
        print_balls(f"early derivative upper bound {direction}", upper)


def verify_marginals(evolve, ball, finish):
    split = ball("24.5625")
    endpoints = (split, arb(28))
    at_lower, at_upper = evolve(endpoints)
    lower_split, lower28 = at_lower
    upper_split, upper28 = at_upper
    d12_lower = lower_split[0] - upper_split[1]
    d23_upper = upper_split[1] - lower_split[2]
    floor = ball("0.520")
    require(d12_lower > floor and d23_upper < -floor, "whole-box spread at split")
    print_balls("split t, lower D12, upper D23", split, d12_lower, d23_upper)
    p_upper28 = 5 * upper28[0] - 3 * lower28[1] - 2 * lower28[2]
    require(p_upper28 < ball("-21.91") < -5 * floor, "late spread from the P projection")
    print_balls("upper P at t=28", p_upper28)
    finish((*lower28[:3], p_upper28))
    print("Full marginal box: max(A)-min(A) > 0.520 on 1 TeV <= mu <= M_KK.")


def verify_center_retune(evolve, ball, center, finish):
    g_measured_min, g_lo, g_hi = map(ball, ("1.0553", "1.105", "1.115"))
    t_cut, t_lo, t_hi = map(ball, ("25.02", "25.035", "25.12"))
    # All points have the same g1 and g2. Increasing g3 decreases the
    # complete initial A vector in the componentwise order.
    low_g3, low_g3_at_28 = evolve((*center[:2], g_measured_min), (t_cut, arb(28)))
    lower_face = evolve((*center[:2], g_lo), (t_cut, t_lo, t_hi, arb(28)))
    upper_face = evolve((*center[:2], g_hi), (t_lo, t_hi))
    d12_lower = lower_face[0][0] - low_g3[1]
    d23_upper = low_g3[1] - lower_face[0][2]
    require(d12_lower > ball("0.0419") and d23_upper < ball("-0.0412"),
            "no retune at or below lower g3 face")
    print_balls("below retune box at t=25.02, lower D12, upper D23", d12_lower, d23_upper)
    g_lo_at_28 = lower_face[-1]
    p_upper28 = 5 * low_g3_at_28[0] - 3 * g_lo_at_28[1] - 2 * g_lo_at_28[2]
    print_balls("below retune box, upper P at t=28", p_upper28)
    finish((*g_lo_at_28[:3], p_upper28))

    p_lo = 5 * upper_face[0][0] - 3 * lower_face[1][1] - 2 * lower_face[1][2]
    p_hi = 5 * lower_face[2][0] - 3 * upper_face[1][1] - 2 * upper_face[1][2]
    require(p_lo > ball("0.077") and p_hi < ball("-0.106"),
            "opposite time faces of P over the whole retune box")
    d23_lo = lower_face[1][1] - lower_face[1][2]
    d23_hi = upper_face[1][1] - upper_face[1][2]
    require(d23_lo < ball("-0.076") and d23_hi > ball("0.031"),
            "opposite g3 faces of D23 over the whole time interval")
    print_balls("retune P time faces, D23 g3 faces", p_lo, p_hi, d23_lo, d23_hi)
    print("Fixed central g1,g2: a crossing for every connection in",
          "1.105 < g3 < 1.115, 25.035 < t < 25.12.")


def main():
    verify(SOURCE_DIGESTS)
    source = run_path(str(HERE / FLOW))
    inputs = run_path(str(HERE / INPUTS))
    verify(source["SOURCES"])
    old = run_path(str(HERE / "ch39-periodic-scalars-zero-wilson-crossing.py"))
    old["main"]()  # Checks the exact one-loop mass definition and its bracket.
    ctx.prec = 160
    ctx.threads = 1
    model = run_path(str(HERE / old["WINDING_REPLAY"]))
    gauge = run_path(str(HERE / "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"))
    gram = run_path(str(HERE / "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"))
    verify(gram["SOURCE_HASHES"])
    _, _, _, trace_five = gram["exposure_constants"]()
    require((model["COPIES"], model["MASS"], model["KK"], model["MATCHING_INPUT"])
            == (9, 10**9, 2 * 10**16, 10**3), "fixed multiplicities and mass scales")
    betas, matrices = source["coefficients"](model, gauge)
    ball, box = source["ball"], source["box"]
    mass = box("13673.79465", "13673.79467")
    tail = ball("1e-8")
    check_early_bounds(source, old, betas, matrices, trace_five, tail)

    def evolve(couplings, endpoints):
        solver = source["Flow"](betas, matrices, mass, tail)
        solver.initial = tuple(4 * arb.pi() / g**2 for g in couplings)
        return solver.evolve(endpoints)

    g_low, g_high = (tuple(map(ball, corner)) for corner in zip(*inputs["BOX"], strict=True))

    def evolve_marginals(endpoints):
        return evolve(g_high, endpoints), evolve(g_low, endpoints)

    def finish(state):
        source["finish_to_kk"](state, betas, matrices, trace_five, model)

    verify_marginals(evolve_marginals, ball, finish)
    verify_center_retune(evolve, ball, tuple(map(ball, inputs["CENTER"])), finish)


if __name__ == "__main__":
    main()
