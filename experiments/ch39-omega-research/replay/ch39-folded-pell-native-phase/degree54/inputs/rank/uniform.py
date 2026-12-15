"""Check the rational inequalities in the all-word degree-52 proof."""
from contextlib import chdir
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import runpy

from exact import BASE, BOX, EPSILON, POSITIVE, RADIUS, REFLECT, UNIFORM, alternate_gap, strict_at


def replay(name):
    path = Path("replay") / name
    assert (path / "exit").read_bytes() == b"0\n"
    assert all((path / stream).read_bytes() == b"" for stream in ("stdin", "stderr"))
    return (path / "stdout").read_bytes()


def cutoff(depth):
    return Q(1, 2**30 * depth**2 * 124**depth)


def ranking(depth, short_and_long):
    eta = cutoff(depth)
    assert eta <= RADIUS/2 and 31*eta <= Q(1, 2)
    records = []
    for r in range(2, depth+1):
        gap = min(map(Q, short_and_long[str(r)]["positive_gaps"]))
        taylor = 128 * 31**(r-2) * eta / RADIUS**2
        restore = 64 * 31**r * eta if r < depth else 0
        records.append(dict(length=r, degree=r+1, gap=gap, error=taylor+restore,
                            ratio=(taylor+restore)/gap))
    gap = alternate_gap(depth-3)
    taylor = 64 * 31**(depth-1) * eta / RADIUS**2
    records.append(dict(length=depth, degree=depth+2, gap=gap, error=taylor, ratio=taylor/gap))
    assert all(entry["ratio"] < Q(1, 2) for entry in records)
    return records


def analytic_box(depth):
    h, z = Q(1, 10000), Q(1, 4)
    axis, dp, dt, delta = Q(13, 10), Q(51, 100), Q(7, 10), Q(34, 10)
    assert ((1+3*h)*(1+z)/axis)**2 < 1-z*z
    assert (1+2*h)/2 < dp and (axis+h)/2 < dt < axis
    assert (2+h)*axis**2 < delta
    radial_square_error = 6*h + 9*h*h + h*delta
    assert radial_square_error < Q(1, 1000)
    assert 2-3*h-radial_square_error > Q(199, 100)
    trace_error = (2*h*(1+dp)+2*(h*(1+dp))**2+radial_square_error+(h*(1+dt))**2/2)/2
    assert trace_error < Q(1, 1000)
    phase_denominator = Q(19, 10)
    assert (2*(1-3*h)/(phase_denominator+2*h*axis))**2 > 1+z*z
    b = 1+(dp+delta/Q(199, 100))/2
    q, t = 1+dp, 1+dt
    assert max(b*b, q*q/2+t*t/4, q*t)/(1-Q(1,1000)) < 5
    assert 2*(1+z)*axis/phase_denominator < 2
    assert 5*RADIUS < Q(1, 2)
    assert Q(3, 32)+2*depth*RADIUS < Q(1, 8)
    assert 2*depth*RADIUS < Q(1, 32)
    assert 30+480*RADIUS/(1-47*RADIUS) < 31 and 47*RADIUS < 1
    assert Q(15, 16)**2 < 1-Q(1, 16)**2
    assert 1+Q(16, 15)+16*RADIUS**2 < 3
    z = Q(1, 32)
    assert z*z > Q(1, 64)**2 * (1+z*z)**3
    assert (1-2*z*z)**2 > Q(3, 4)**2 * (1+z*z)**5
    assert 512*RADIUS**2 < Q(1, 64) and 32768*RADIUS**2 < Q(1, 4)
    # F_{0,y} at z=1/32 is strictly smaller than the prior displayed Cayley threshold.
    assert (z*(1-z*z)/2)**2 < Q(1, 64)**2 * (1+z*z)**3


def physical_box(depth, polynomial):
    assert cutoff(depth) < Q(1, 2**29) < BOX <= RADIUS/2
    eta = Q(1, 20)
    assert (1-eta)*(1-2*eta**2) > Q(189, 200)
    assert (Q(11, 10)/Q(189, 200))**2 < 2
    assert Q(5, 7) + 2*BOX**2 < Q(4, 5)
    assert Q(3, 4)/(1-(depth-1)*BOX) < Q(6, 7)
    assert 13**2 < 170*Q(999, 1000)**2
    assert Q(1, 16) + Q(1, 2) <= 1  # analytic pure inlet has positive U and V
    assert EPSILON/2 + depth*BOX < EPSILON and 3*BOX < EPSILON
    assert 2*depth*BOX < Q(1, 2) and 2+2*depth*BOX < 3 and 3*BOX < 1
    poly_norm = sum(abs(c)*Q(1, 2**29)**k for k, c in enumerate(polynomial))
    assert poly_norm < EPSILON**2/64 < min(Q(1, 1000), Q(1, 5))

    tools = runpy.run_path(str(BASE / "inputs/interval.py"))
    interval, dual = tools["Interval"], tools["Dual"]
    defect = dual.make(interval(0, BOX))
    coordinates = [dual.make(interval(-EPSILON, EPSILON), i) for i in range(4)]
    rounded = []
    for row in range(3):
        mass, phase = tools["scaled_row"](row, defect, *coordinates)
        mass_derivs = [tuple(g.magnitude() for g in f.gradients) for f in mass]
        phase_derivs = tuple(g.magnitude() for g in phase.gradients)
        caps = (max(sum(g[:3]) for g in mass_derivs), max(g[3] for g in mass_derivs),
                sum(phase_derivs[:3]), phase_derivs[3])
        assert all(x < cap for x, cap in zip(caps, (2,1,1,2), strict=True))
        rounded.append([str(Q(-((-v.numerator*1000)//v.denominator), 1000)) for v in caps])
    return rounded, poly_norm


def main():
    prior_outputs = {
        "r647-uniform": UNIFORM / "replay/degree51-final/stdout",
        "r647-positive-exact": POSITIVE / "runs/exact51-verified/stdout",
        "r647-positive-phase": POSITIVE / "runs/phase51/stdout",
    }
    comparisons = {}
    for name, archived in prior_outputs.items():
        fresh = replay(name)
        assert fresh == archived.read_bytes()
        comparisons[name] = {"archived_stdout_ref": str(archived),
                             "sha256": sha256(fresh).hexdigest(), "byte_identical": True}
    previous = json.loads(replay("r647-uniform"))
    exact = json.loads(replay("critical-first"))
    ranks = json.loads(replay("ranks"))
    polynomial = tuple(map(Q, exact["P52_low_to_high"]))
    assert exact["P52_low_to_high"] == ranks["P52_low_to_high"]
    assert Q(exact["old_depth50_strict_degree52"]) == Q(exact["C52"]) - Q(1, 2**104)

    for r in range(2, 52):
        old_winners = ["1"] if r == 2 else ranks["ranks"][str(r-1)]["winners_ending1"]
        strict = strict_at(r)
        assert strict in ranks["ranks"][str(r)]["winners_ending1"]
        assert strict[1:] in old_winners
        assert all((label+parent)[2:] == strict[2:] for label in "012" for parent in old_winners)

    previous_ranks = ranking(50, ranks["ranks"])
    new_ranks = ranking(51, ranks["ranks"])
    previous_max = max(row["ratio"] for row in previous_ranks)
    new_max = max(row["ratio"] for row in new_ranks)
    assert previous_max == Q(512, 1801875)
    assert previous_max == Q(previous["uniform"]["maximum_ranking_error_over_gap"])
    assert cutoff(50) == Q(previous["uniform"]["cutoff"])
    assert 9*3**50 + 6*2**832 == int(previous["uniform"]["K"])
    analytic_box(51)
    caps, norm = physical_box(51, polynomial)
    assert caps == previous["uniform"]["physical_derivative_caps"]
    strict = strict_at(51)
    assert exact["strict_depth51"] == [strict.translate(REFLECT), strict]
    pinned = BASE / "inputs/pinned.lean"
    pin = sha256(pinned.read_bytes()).hexdigest()
    assert pin == previous["pinned_model_sha256"] == "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7"
    with chdir(BASE):
        native = runpy.run_path("bounds.py")["native"](exact["strict_depth51"])
    assert native["states"] == 576 and native["addressed_transitions"] == 36864

    five_sources = [
        pinned, BASE / "inputs/interval.py", BASE / "bounds.py",
        BASE / "inputs/r643-c46-independent/exact_c46.py",
        UNIFORM / "certify51.py",
    ]
    result = {
        **exact,
        "model_commit": previous["model_commit"],
        "pinned_source": str(pinned),
        "pinned_source_sha256": pin,
        "input_sha256": {str(path): sha256(path.read_bytes()).hexdigest() for path in five_sources},
        "r647_replays": comparisons,
        "all_word_bound": {
            "depth": 51, "cutoff": cutoff(51), "cutoff_formula": "1/(2^30*51^2*124^51)",
            "remainder_exponent": 53, "K52": str(9*3**51+6*2**848),
            "K52_formula": "9*3^51+6*2^848",
            "transfer_constant": 9*3**51, "taylor_constant": str(6*2**848),
            "maximum_ranking_error_over_gap": new_max,
            "maximum_at": next(row["length"] for row in new_ranks if row["ratio"] == new_max),
            "rank_margins": new_ranks, "rounded_physical_derivative_enclosures": caps,
            "polynomial_norm_at_2m29": norm,
        },
        "native": native,
        "r647_uniform_audit": {
            "cutoff": cutoff(50), "K51": previous["uniform"]["K"],
            "maximum_ranking_error_over_gap": previous_max,
        },
    }
    print(json.dumps(result, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
