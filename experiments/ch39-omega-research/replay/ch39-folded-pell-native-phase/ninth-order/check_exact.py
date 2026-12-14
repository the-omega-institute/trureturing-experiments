"""Check the terminal-matched Pell loss through degree nine."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
from runpy import run_path


eighth = run_path(str(Path(__file__).resolve().parents[1] / "eighth-order" / "check_exact.py"))
Series = eighth["Series"]
eta, a, c, p7, z0 = (eighth[key] for key in ("eta", "a", "c", "p7", "z0"))
phase = eighth["z"]
beta, slope = Q(15, 64), Q(-301, 8192)
precision = eighth["PRECISION"]


def homogeneous_loss(rows, target, inlet_masses=(0, 0, 0)):
    """Use raw square coordinates with u, v and t scaled by sqrt(2)."""
    minor, leakage, contrast = (mass*eta**2 for mass in inlet_masses)
    parameter = Series.constant(0)
    for degree in range(1, precision+1):
        # Rationally parametrize the pure inlet circle u**2 + v**2 = 2.
        radial = (1-leakage-2*minor)/(1+parameter**2)
        u = radial*(1-parameter**2-2*parameter)
        v = radial*(1-parameter**2+2*parameter)
        p, q, t = 1-leakage, leakage, contrast
        for row in rows:
            if row == "2":
                v, t = c*v, c*t
            else:
                kick = (1-2*int(row))*eta/2
                transfer = eta*(p+q)/2
                p, q = c*p+transfer, c*q+transfer
                u, v, t = c*u, a*v+kick*t, a*t+kick*v
            p, q, u, v, t = (
                (p**2+(u**2+v**2)/2)/2, (q**2+t**2/2)/2, p*u, p*v, q*t,
            )
        residual = target-v/u
        if not residual:
            return 1-(u+v)/(2*(p+q))
        # At eta=0 the terminal ratio has derivative 4 in the parameter.
        assert degree < precision and not residual.cut(degree), (rows, degree)
        parameter += eta**degree * residual.coefficient(degree)/4
    raise AssertionError("terminal ratio was not matched")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks execute.")
    assert precision == 10
    target = eighth["exp_phase"](z0*eta**3 + phase*eta**4)
    square = (phase-beta)**2/8
    native = eighth["native_checks"]()
    losses, suffixes = {}, {}
    for first, second, tail in product("012", "012", eighth["SIX_BEST"]):
        rows = first+second+tail
        loss, _ = eighth["matched_loss"](rows, target)
        assert loss == homogeneous_loss(rows, target), rows
        assert loss.cut(8) == p7, rows
        assert set(native["suffix_witnesses"][rows]) == {"-1", "1"}, rows
        eighth_coefficient = loss.coefficient(8) - square
        eighth_value = eighth_coefficient.evaluate()
        ninth = loss.coefficient(9)
        assert ninth == ninth.evaluate(z=0) + slope*phase, rows
        losses[rows] = loss
        suffixes[rows] = {
            "eighth_coefficient_at_phase_center": str(eighth_value),
            "ninth_coefficient_in_phase_shift": ninth.polynomial(),
            "ninth_coefficient_at_phase_center": str(ninth.evaluate(z=beta)),
        }

    counts8 = Counter(case["eighth_coefficient_at_phase_center"] for case in suffixes.values())
    assert counts8 == {f"{n}/4194304": count for n, count in
                       ((1436639, 12), (1436831, 6), (1441759, 12), (1441951, 6))}
    minimum8 = min(map(Q, counts8))
    counts9 = Counter(case["ninth_coefficient_at_phase_center"] for case in suffixes.values()
                      if Q(case["eighth_coefficient_at_phase_center"]) == minimum8)
    assert counts9 == {f"{n}/33554432": count for n, count in
                       ((19062249, 4), (19062633, 2), (19076585, 4), (19076969, 2))}
    minimum9 = min(map(Q, counts9))
    assert minimum9 > 0
    minimizers = [rows for rows, case in suffixes.items()
                  if Q(case["eighth_coefficient_at_phase_center"]) == minimum8
                  and Q(case["ninth_coefficient_at_phase_center"]) == minimum9]
    assert minimizers == ["00101021", "01010120", "10101021", "11010120"]

    tail = native["blocks"]["tail"]
    best = tail["rows"][-8:]
    short = best[1:]
    assert best in minimizers
    best_loss = losses[best]
    short_loss = homogeneous_loss(short, target)
    prefix_defect = best_loss - short_loss
    center_defect = losses["2"+short] - best_loss
    assert prefix_defect == eta**9/262144
    assert center_defect == 3*eta**9/262144
    assert best_loss.coefficient(9).evaluate(z=0) == Q(19351209, 33554432)
    unshifted_excess = best_loss.coefficient(8).evaluate(z=0) - minimum8
    assert unshifted_excess == Q(225, 32768)

    mixed = (Q(1, 5), Q(1, 7), Q(1, 11))
    mixed7 = homogeneous_loss(short, target, mixed) - short_loss
    mixed8 = homogeneous_loss(best, target, mixed) - best_loss
    assert mixed7 == eta**9/20480 and mixed8 == 0

    print(json.dumps({
        "order": precision,
        "calculation": "projective recurrence and homogeneous square match through degree nine",
        "phase_shift_definition": "y = (3/16)*eta^3 + z*eta^4",
        "eighth_order_phase_square": square.polynomial(),
        "ninth_order_phase_slope": str(slope),
        "phase_center_through_degree_five": {"3": str(z0), "4": str(beta), "5": str(-4*slope)},
        "minimum_eighth_coefficient": str(minimum8),
        "minimum_ninth_coefficient": str(minimum9),
        "minimizing_eight_row_suffixes": minimizers,
        "r588_positive_reader_tail": tail,
        "suffixes": suffixes,
        "controls": {
            "eighth_coefficient_counts": counts8,
            "ninth_coefficient_counts_among_eighth_minimizers": counts9,
            "pure_eight_minus_pure_seven_degree9": str(prefix_defect.coefficient(9).evaluate()),
            "center_control_excess_degree9": str(center_defect.coefficient(9).evaluate()),
            "unshifted_phase_eighth_coefficient_excess": str(unshifted_excess),
            "matched_mixed_minus_pure_degree9": {
                short: str(mixed7.coefficient(9).evaluate()),
                best: str(mixed8.coefficient(9).evaluate()),
            },
        },
    }, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
