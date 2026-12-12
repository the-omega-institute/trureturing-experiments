"""Replay the high-spread and high-f exclusions at trial 3583/250."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

DONOR_SHA = "76bad746f6e0080a2969f9443602742b9548571d0c1163ad248667bbc4423379"
donor = Path(__file__).resolve().with_name("verify_two_coupled_directions.py")
assert sha256(donor.read_bytes()).hexdigest() == DONOR_SHA
trial = runpy.run_path(str(donor))
A, S, K4, C4 = (trial[name] for name in ("A", "S_MARK", "K4", "C4"))
budget = trial["budget"]
U, gamma, ymax = Q(2097, 10000), Q(25, 24), 4*A
K = 2+K4
old_k4, old_K = Q(20, 621), 2+Q(20, 621)
main_cut = Q(173, 1250)
y_base, y_cut, y_outer = Q(3, 10), Q(87, 200), Q(447, 1000)
assert A == 3-Q(3583, 250)/5 and S == Q(5427, 20000)
assert budget(0) == Q(50, 3)*A*A
gaps = {}

def positive(name, value):
    assert value > 0, (name, value)
    gaps[name] = str(value)

def floor_million(name, value):
    bound = Q(value*10**6 // 1, 10**6)
    positive(name, bound)
    assert bound <= value

def residual(mark, y):
    return 1-A-mark-y

def defect(values):
    return (sum(values)-2)**2+2-sum(x*x for x in values)

def marked_cost(t, g, h, k):
    return (2+k)*t*(g+h)+(2+k*(1+2*t))*g*h

def reciprocal_guard(v, y, k, name):
    reciprocal_cap = 2+3/v
    floors = []
    for units in range(6):
        rest = 5-units
        common = Q(2-units, rest-1) if units < 2 else rest/(reciprocal_cap-units)
        floors.append(units*(units-1)-4*units+6+2*rest*(units-2)*common
                      +rest*(rest-1)*common**2)
    assert min(floors) == 6*v*v
    positive(name, min(floors)-budget(y))
    assert k == 24*6/(3+2*v)*Q(1, 6)**4

def uniform_gap(t, y, name):
    positive(name+"_count_above_two", 1-A-A/t)
    positive(name+"_count_below_four", 1+A-A/t)
    positive(name+"_residual_rayleigh_floor", residual(t, ymax))
    positive(name+"_mark_trace_guard", old_K*t*(1-A-t-3*y/4)-budget(y))
    positive(name+"_mark_trace_guard_derivative", 2*gamma*y-3*old_K*t/4)
    for e in (Q(1, 5), Q(1, 2)):
        positive(name+"_perpendicular_gap_at_"+str(e), old_K*e*(1-A-e-y/2)-budget(y))
    positive(name+"_perpendicular_guard_derivative", 2*gamma*y-old_K/4)
    positive(name+"_four_high_squares_gap", Q(1, 2)-budget(y))

def pair_credit(yl, yh, zhi, D, trace_root_upper):
    assert 0 <= zhi < yl <= yh and 0 < D <= Q(1, 5)
    assert trace_root_upper**2 >= Q(5, 4)*zhi*(2*yh-zhi)
    trace_excess = -2*A+yl/2+2*D-zhi/2-trace_root_upper
    return C4*(1-D)*max(0, trace_excess)

def phase_check(rho, g, D, n_mean, n_harmonic, name):
    assert 0 < rho <= S and 0 < g < D <= Q(1, 5) and min(n_mean, n_harmonic) > 2
    a, b, c = trial["phase_coefficients"](rho, n_mean)
    positive(name+"_mean_gap", -((a*g+b)*g+c))
    phase_gap = -trial["phase_upper"](rho, n_harmonic, g, D)
    floor_million(name+"_harmonic_gap_floor", phase_gap)

def replay():
    reciprocal_guard(Q(9, 40), Q(0), old_k4, "old_reciprocal")
    v = Q(37, 200)
    reciprocal_guard(v, y_base, K4, "strong_reciprocal")
    assert C4 == 24*6/(3+2*v)*Q(5, 6)**4/35
    positive("perpendicular_gram_guard", Q(3, 4)**2+Q(23, 50)**2
             +(Q(3, 4)+Q(23, 50))**2/3-Q(5, 4))
    positive("perpendicular_trace_above_13_over_5", 3-A-Q(23, 50)*ymax-Q(13, 5))
    positive("perpendicular_residual_floor", 1-A-Q(1, 2)-ymax/2)
    vertices = product((Q(1, 2), Q(1)), (Q(1, 2), Q(1)), (Q(1, 2), Q(1)),
                       (Q(1, 2), Q(1)), (Q(0), Q(1)))
    assert min(map(defect, vertices)) == Q(1, 2)
    uniform_gap(U, y_cut, "reference")
    uniform_gap(S, y_base, "original")
    positive("reference_residual_below_one", 1-budget(y_cut)/(K*U))
    positive("original_residual_below_one", 1-budget(0)/(old_K*S))

    # The reference marked slack decreases in y and in z.
    positive("reference_slack_derivative_gap", 2*gamma*y_cut-K*U)
    positive("reference_outer_gap", K*U*residual(U, y_outer)-budget(y_outer))
    reference_slack = budget(y_cut)-K*U*residual(U, y_cut)
    zcap = reference_slack/(K*U)
    cut = Q(9, 1000)
    assert 0 < cut < zcap < y_cut
    reference_rows = [
        (0, cut, Q(3, 200), Q(41, 500), Q(87, 1000), 22, 22, Q(1, 10)),
        (cut, zcap, Q(7, 1000), Q(89, 1000), Q(19, 200), 20, 19, Q(123, 1000)),
    ]
    reference_strips = []
    for index, (zl, zh, f_cap, g, D, n_mean, n_harm, root) in enumerate(reference_rows, 1):
        name = "reference_strip_"+str(index)
        Rmin = residual(U, y_outer)+zl
        assert 0 < 2*f_cap <= Rmin < 1
        slack = reference_slack-K*U*zl
        positive(name+"_f_cap_gap", (2+K4*(1+2*U))*f_cap*(Rmin-f_cap)-slack)
        rho = min(U, Rmin-f_cap)
        phase_check(rho, g, D, n_mean, n_harm, name)
        positive(name+"_latitude_gap", pair_credit(y_cut, y_outer, zh, D, root)-slack)
        reference_strips.append(dict(z=list(map(str, (zl, zh))), f_upper=str(f_cap),
                                     rho_lower=str(rho), D=str(D), mean_phase=n_mean,
                                     harmonic_phase=n_harm, mean_deficit=str(g), sqrt_upper=str(root)))

    # The two packed branches meet at R=2b. The increasing branch extends
    # to a global affine lower bound. The join is the global packed minimum.
    b = main_cut
    join_y = residual(S, 0)-2*b
    lo, hi = join_y-Q(1, 100000), join_y+Q(1, 100000)
    assert y_base < lo < join_y < hi < y_cut
    assert residual(S, y_cut) > max(0, 3*b-1)
    left_slope = 2*(S-1+2*b)+K4*(S*b*b+2*S*b+b*b)
    right_slope = K*S+(2+K4*(1+2*S))*b
    positive("main_negative_left_packing_slope", -left_slope)
    positive("main_positive_right_packing_slope", right_slope)
    packed_min = marked_cost(S, b, b, K4)
    positive("main_left_derivative_gap", right_slope-2*gamma*lo)
    positive("main_left_gap", packed_min+right_slope*(join_y-lo)-budget(lo))
    positive("main_right_gap", packed_min-budget(hi))

    # On the small middle interval the affine marked lower bound caps z.
    z_bound = hi-join_y+(budget(lo)-packed_min)/right_slope
    middle_z = Q(1, 50000)
    assert 0 < z_bound < middle_z < lo
    D, g = Q(3, 50), Q(57, 1000)
    phase_check(b, g, D, 32, 35, "main_middle")
    positive("main_middle_latitude_gap",
             packed_min+pair_credit(lo, hi, middle_z, D, Q(1, 250))-budget(lo))

    # The weaker reciprocal coefficient works all the way down to y=0.
    old_right_slope = old_K*S+(2+old_k4*(1+2*S))*b
    positive("main_low_derivative_gap", old_right_slope-2*gamma*y_base)
    R_at_base = residual(S, y_base)
    assert R_at_base > 2*b
    positive("main_low_gap", marked_cost(S, R_at_base-b, b, old_k4)-budget(y_base))

    reference_packed_slack = reference_slack
    main_packed_slack = budget(join_y)-packed_min
    assert reference_packed_slack > 0 and main_packed_slack > 0
    return dict(trial="3583/250", original_mark=str(S), reference_mark=str(U),
                donor_sha256=DONOR_SHA, gaps=gaps, reference_y=[str(y_cut), str(y_outer)],
                outer_y=[str(y_outer), str(ymax)], reference_zcap=str(zcap),
                reference_strips=reference_strips, f_cut=str(b),
                main_y_intervals=[list(map(str, bound)) for bound in
                                  ((0, y_base), (y_base, lo), (lo, hi), (hi, y_cut))],
                main_packing_join_y=str(join_y), main_middle_z_bound=str(z_bound),
                main_middle_z_ceiling=str(middle_z),
                main_phase_check=dict(rho=str(b), mean_deficit=str(g), D=str(D),
                                      mean_phase=32, harmonic_phase=35),
                single_center_boundary_slacks=dict(reference=str(reference_packed_slack),
                                                   original=str(main_packed_slack)))

if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, sort_keys=True))
