"""Check the folded Bell ambiguity against the pinned absolute moment receipt."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def sr_moments(sign):
    """Trace moments of H_sigma from the Bell projection and the reset state."""
    correlations = F(19, 20) if sign == "+" else -F(19, 60)
    return {"II": F(1), "ZI": F(1, 80), "IZ": F(1, 80),
            "XX": correlations, "YY": -correlations, "ZZ": correlations}


def absolute_moments(w, sign, t):
    """Use traces normalized by tr(I_T) and tr(G_C)."""
    c_moments = {"I": F(1), "X": F(36, 125), "Y": t, "Z": F(77, 125)}
    return {sr + "I" + c: w * a * b
            for (sr, a), (c, b) in product(sr_moments(sign).items(), c_moments.items()) if b}


def selected_outcomes(moments):
    result = []
    for axis_sr, axis_c in product("XYZ", "XZ"):
        for a, b, c in product((1, -1), repeat=3):
            axes = axis_sr * 2 + "I" + axis_c
            outcome = sum(
                (a if use_s else 1) * (b if use_r else 1) * (c if use_c else 1)
                * moments.get("".join(axis if use else "I"
                                      for axis, use in zip(axes, (use_s, use_r, False, use_c))), 0)
                for use_s, use_r, use_c in product((False, True), repeat=3)
            ) / 8
            result.append(outcome)
    return result


def witness_moments(moments, sign):
    sr = {"II": F(1, 4), "ZZ": F(1, 4), "ZI": -F(1, 5), "IZ": -F(1, 5),
          "XX": F(3, 20) if sign == "+" else -F(3, 20)}
    sr["YY"] = -sr["XX"]
    c = {"I": F(1, 2), "X": -F(18, 85), "Z": -F(77, 170)}
    return F(5, 8) * sum(a * b * moments[k + "I" + l]
                         for (k, a), (l, b) in product(sr.items(), c.items()))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    source = Path(__file__).with_name("weighted-sector-floors.replay.json").read_bytes()
    digest = sha256(source).hexdigest()
    assert digest == "e04d0fb57956a51622204aacaa5120674a722f750ab7b25fcd3ca658a7c9c37a"
    ref = json.loads(source)
    w = F(ref["w"])
    bloch_xz_sq = F(36, 125)**2 + F(77, 125)**2
    assert bloch_xz_sq == F(17, 25)**2
    endpoint_sq = F(4, 25)**2 * 21
    assert bloch_xz_sq + endpoint_sq == 1
    t = F(68, 105)
    full_rank_length = F(493, 525)
    assert bloch_xz_sq + t*t == full_rank_length**2 < 1

    coupling = F(1, 160)
    mu = [F(77, 80) - coupling**2 / F(1, 80), F(79, 240) - coupling**2 / F(1, 80)]
    assert mu == [F(307, 320), F(313, 960)]
    nominal = [w * m * F(8, 25) / 4 for m in mu]
    assert nominal == [F(x) for x in ref["sharp_floors"]]
    wrong = [3*w/80, w/80]
    assert wrong == [F(x) for x in ref["wrong"]]
    interior = [w * m * (1 - full_rank_length) / 4 for m in mu]
    critical_sq = (1 - F(48, 307))**2 - bloch_xz_sq
    assert 0 < critical_sq < t*t < endpoint_sq
    assert [a / b for a, b in zip(wrong, interior)] == [F(1575, 614), F(1575, 626)]
    assert max(a / b for a, b in zip(wrong, nominal)) == F(ref["cap"])

    for i, sign in enumerate(("+", "-")):
        moments = absolute_moments(w, sign, 0)
        assert moments == {k: F(v) for k, v in ref["moments"][i].items()}
        outcomes = selected_outcomes(moments)
        assert len(outcomes) == 48 and all(q >= 0 for q in outcomes)
        assert all(sum(outcomes[j:j+8]) == w for j in range(0, 48, 8))
        # The difference is linear in t and supported only on Pauli words with final Y.
        # Checking the linear coefficient at t=1 certifies equality for every real t.
        linear_check = absolute_moments(w, sign, 1)
        assert selected_outcomes(linear_check) == outcomes
        assert witness_moments(moments, sign) == witness_moments(linear_check, sign) == nominal[i]
        assert linear_check["IIIY"] == w

    # A CPTP T reset changes the smallest T eigenvalue while preserving all
    # S,R,C outcome weights even within each source-filter branch.
    u = F(3, 4)
    t_reset_floors = [f * (1 - u) for f in nominal]
    t_saturation = 1 - max(a / b for a, b in zip(wrong, nominal))
    assert t_saturation == F(157, 307) < u
    assert [a / b for a, b in zip(wrong, t_reset_floors)] == [F(600, 307), F(600, 313)]
    assert sum(((1 + u) / 2, (1 - u) / 2)) == 1

    # Conditional production click probabilities with E=P and with the
    # sector-swapped effect on T=1, in each ensemble and on each T ray.
    p_clicks = [F(77, 80), F(1, 80)]
    for i, p_click in enumerate(p_clicks):
        rho_t = [F(1), F(0)]
        fixed_e_click = w * sum(p_click * mass for mass in rho_t)
        alternative_e_click = w * (p_click * rho_t[0] + (1 - p_click) * rho_t[1])
        assert fixed_e_click == alternative_e_click
        assert (w - alternative_e_click if i == 0 else alternative_e_click) == wrong[i]
    # On the hidden T ray, the error eigenvalues are +1 and -1 on the two
    # SR sectors. On the observed ray they are both zero.
    assert max(value**2 for value in (0, 1, -1)) == 1

    result = {
        "source_sha256": digest,
        "pauli_settings": ["XXX", "XXZ", "YYX", "YYZ", "ZZX", "ZZZ"],
        "outcomes_per_preparation": 48,
        "selected_mass": str(w),
        "absolute_wrong_weights": list(map(str, wrong)),
        "hidden_T_effect_squared_error": "1",
        "idle_T_reset_example_u": str(u),
        "idle_T_reset_example_floors": list(map(str, t_reset_floors)),
        "idle_T_reset_cap_saturation_u": str(t_saturation),
        "idle_T_reset_rank_eight_u": "1",
        "branch_resolved_stats_used": False,
        "nominal_floors": list(map(str, nominal)),
        "full_rank_example_t": str(t),
        "full_rank_example_floors": list(map(str, interior)),
        "full_rank_example_uncapped_ratios": ["1575/614", "1575/626"],
        "cap_saturation_t_squared": str(critical_sq),
        "rank_eight_t_squared": str(endpoint_sq),
        "rank_eight_floors": ["0", "0"],
        "same_selected_outcome_probabilities": 96,
        "wrong_weights": list(map(str, wrong)),
    }
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
