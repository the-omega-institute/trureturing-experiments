"""Check the all-word envelope constants, integer cuts, and both budget endpoints."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import ceil, floor
from pathlib import Path
import sys


def read(path):
    return json.loads(path.read_bytes())


def value(coefficients, point):
    result = F(0)
    for coefficient in reversed(coefficients):
        result = coefficient + point * result
    return result


def log_bounds(x):
    # An even alternating sum is a lower bound, and one more term is upper.
    assert 0 < x < 1
    lower = sum((-1)**(term-1) * x**term / term for term in range(1, 97))
    return lower, lower + x**97 / 97


def main(root):
    p = root / "packet-replay/runs"
    least = read(root / "least-budget-replay/stdout")
    envelope = read(p / "r642-envelope/stdout")
    independent = [json.loads(line) for line in (p / "r643-independent/stdout").read_bytes().splitlines()]
    reader, duration, suffixes = (next(item[key] for item in independent if key in item)
                                  for key in ("reader_counts", "duration", "envelope"))
    counterexample = read(p / "physical-window/stdout")
    physical = envelope["all_word_envelope"]
    eta = F(1, 2**30)
    epsilon, radius = F(1, 2**12), F(1, 2**16)
    inputs = root / "original-r644/duration-least-budget/inputs"
    jet38, jet39 = (read(inputs / f"c{degree}-jets.json") for degree in (38, 39))
    p38, p39 = (tuple(map(F, jet[f"P{degree}_low_to_high"]))
                for degree, jet in ((38, jet38), (39, jet39)))
    y20 = tuple(map(F, jet39["phase"]["Y20_low_to_high"]))
    center = value(y20, eta)
    assert len(p39) == 40 and p39[:-1] == p38 and p39[-1] > 0

    # Reader, short, and wide-phase floors. The empty word has V/U = 3/4.
    assert envelope["native_cumulative_products"] == 576
    assert reader["positive chart required"] == 48 and reader["bounded by 2I"] == 1088
    assert sum(reader.values()) == 2*576
    assert sum(count for key, count in reader.items() if key.startswith("compatible row")) == 16
    assert envelope["signed_reader_counts"]["compatible_by_side_and_sign"] == {
        "0:-1": 4, "0:1": 4, "1:-1": 4, "1:1": 4
    }
    assert F(3, 4)**2 > F(1, 2) and F(3, 4) + 2*eta**2 < F(4, 5)
    assert F(3, 4) / (1-4*eta) <= F(6, 7)
    assert F(13)**2 < 170*F(999, 1000)**2
    assert value(tuple(map(abs, p39)), eta) + epsilon**2/128 < epsilon**2/64 < F(1, 1000)

    # Every remaining word ends on a side. Reflection pairs its five-row suffix.
    records = {entry["suffix_ending_in_1"]: entry for entry in physical["suffix_certificates"]}
    assert len(records) == 81 == len(physical["suffix_certificates"])
    assert set(records) == {"".join(prefix)+"1" for prefix in product("012", repeat=4)}
    degree_counts = dict(Counter(row["first_nonzero_degree"] for row in records.values()))
    assert degree_counts == {3: 54, 4: 9, 5: 12, 6: 4, 7: 2}
    assert F(records["01021"]["first_nonzero_coefficient"]) == F(-1, 16384)
    assert F(suffixes["degree_seven_cases"]["01021"]["coefficient"]) == F(-1, 16384)
    assert value(tuple(map(abs, y20)), radius) < epsilon/2
    assert eta <= radius/2 and 3*eta < epsilon and epsilon/2+5*eta < epsilon
    assert 12*128**2*(eta/radius)**2 + 33792*epsilon**2 < F(1, 8)
    cauchy = 2*(3 + 8*384**2)*eta**10/radius**17
    assert cauchy == F(physical["combined_analytic_tail_bound_in_units_of_eta_to_7"])
    finite_tail = sum(abs(p39[degree])*eta**(degree-7) for degree in range(17, 40))
    deficit = F(max(row["polynomial_deficit_over_eta_to_7_upper_billionths"]
                    for row in records.values()), 10**9)
    combined = 9*3**5 + cauchy + finite_tail + deficit
    assert combined < 4096 == physical["K"]
    assert suffixes["total_error_eta7_strictly_below"] == 2188

    # Test the closed upper budget. The strict inequalities survive equality in the window.
    b_min, b_max = eta**4/2**56, eta**4/2**11
    assert 32*(b_max + 4096*eta**7) < eta**4/49 < F(1, 2**26)
    assert abs(center) + eta**2/7 < eta**2/5
    n, m, q = 6_940_592_359, 2_107_599_938, 617_792_545
    assert n == q+3*m
    h_lo, h_hi = log_bounds(F(1, 3))
    ell_lo, ell_hi = log_bounds(eta/(2*(1-eta)))
    delta_lo, delta_hi = log_bounds(eta**2/(4*(1-eta)))
    mu = eta**3/8 + F(8, 5)*eta**4
    assert q*ell_hi < h_lo and h_hi < (q+1)*ell_lo
    assert ell_lo + mu > (delta_hi+2*mu)/3
    assert ell_lo > mu and delta_lo > 2*mu
    cut_low_k = -h_lo + (q-1)*(ell_hi+mu) + F(n-q+1, 3)*(delta_hi+2*mu)
    cut_high_k = -h_hi + (q+1)*(ell_lo-mu)
    cut_low_m = -h_lo + q*(ell_hi+mu) + (m-1)*(delta_hi+2*mu)
    assert max(cut_low_k, cut_low_m) < -eta**2/5 and cut_high_k > eta**2/5
    scaled_cuts = [ceil(cut_low_k*10**9/eta**2), floor(cut_high_k*10**9/eta**2),
                   ceil(cut_low_m*10**9/eta**2)]
    assert scaled_cuts == duration["count_exclusions_phase_billionths"]

    # Check the original lower budget and the rejected alternate at the upper budget.
    unit = eta**4/2**60
    for low, high in duration["near_loss_minus_polynomial_units_eta4_2_to_minus60"]:
        assert -b_min < low*unit <= high*unit < b_min
    for low, high in duration["alternate_loss_minus_polynomial_units_eta4_2_to_minus60"]:
        assert b_max < low*unit <= high*unit
    assert (p / "physical-window/exit").read_bytes() == b"3\n"
    assert (p / "physical-window/stderr").read_bytes() == b""
    assert counterexample["phase_band"] == "|y| <= eta^2/5"
    assert counterexample["positive_reader_and_common_winning_C38_C39_suffixes"]
    assert counterexample["loss_conventions"] == ["signed", "absolute"]
    far_phase = counterexample["alternate_phase_over_eta_squared_in_billionths"]
    assert far_phase == duration["alternate_phase_billionths"]
    assert max(map(abs, far_phase)) < 10**9/5
    assert (n, m, q) == tuple(counterexample[k] for k in ("minimum_length", "centers", "k"))
    assert (n, m, q) == tuple(least[k] for k in ("n", "m", "k"))
    for degree, lower, upper in ((38, 994, 1039), (39, 1024, 1069)):
        window = counterexample["rejected_closed_physical_windows"][f"C{degree}"]
        assert window["maximum_M"] == f"2^{upper}" and window["eta_exponent"] == degree+1
        assert window["excess_strictly_above_budget"]
        assert b_min == 2**lower*eta**(degree+1)
        assert b_max == 2**upper*eta**(degree+1)

    # Check the compressed native witness counts and fixed-length least-budget conclusion.
    better_budget = 3443*eta**4/2**80
    assert better_budget == F(3443, 2**200) < b_min
    words = least["witnesses"]
    assert words["alternate"]["F_pairs"] - words["near"]["F_pairs"] == 2**28
    assert words["retuned"]["F_pairs"] - words["near"]["F_pairs"] == 2
    assert least["direct_native_quartic_checks"] == 15
    for witness in words.values():
        assert len(least["attachment_rows"]) == 39 and least["attachment_rows"].count(2) == 1
        assert least["center_cluster"] + 1 == m
        assert m + 2*(witness["A_pairs"] + witness["F_pairs"]) + 39 == n
    for degree, coefficients, denominator_bits in ((38, p38, 1251), (39, p39, 1281)):
        complement = 1-value(coefficients, eta)
        assert F(1, 2) < complement < 1 and complement.denominator == 2**denominator_bits
        assert least["lower_bounds"][str(degree)] == {
            "complement_denominator_exponent": denominator_bits,
            "universal_strict_lower_bound": f"2^(-(136*2^{n}+{2*denominator_bits-124}))",
        }
        witness_bounds = {name: witness["loss_minus_Pd_in_units_eta4_times_2_to_minus_80"][str(degree)]
                          for name, witness in words.items()}
        near, alternate, retuned = (witness_bounds[name] for name in ("near", "alternate", "retuned"))
        assert 0 < retuned[0] <= retuned[1] == 3443 < near[0] <= near[1] < 2**24
        assert alternate[0] - near[1] > 2**69

    print(json.dumps({
        "eta": "2^-30",
        "native_products": 576,
        "signed_reader_cases": reader,
        "side_ending_suffixes": 162,
        "first_nonzero_degrees": degree_counts,
        "negative_degree_7_coefficient_for_01021_and_reflection": "-1/16384",
        "r642_total_envelope_error_eta7_strictly_below": 4096,
        "all_word_phase_exclusion_billionths": scaled_cuts,
        "minimum_length": n,
        "unique_centers_at_minimum": m,
        "k": q,
        "original_closed_budgets": ["2^-56 eta^4", "2^-11 eta^4"],
        "extended_closed_budgets": ["3443 * 2^-200", "2^-11 eta^4"],
        "near_and_alternate_same_length": True,
        "rejected_alternate_phase_billionths": far_phase,
        "rejected_alternate_exit": 3,
        "both_polynomials_and_both_losses": True,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
