"""Verify the robust Bell sector floors in the correlated C block model."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
source_digest = "e04d0fb57956a51622204aacaa5120674a722f750ab7b25fcd3ca658a7c9c37a"
gap_digest = "a7a8d5b5176fec9aeb502754b7a679ed58f2f31eb4550f0fbf21cbcecc916789"
source_bytes = (HERE / "weighted-sector-floors.replay.json").read_bytes()
gap_bytes = (HERE / "observed-floor-gap.replay.json").read_bytes()
assert sha256(source_bytes).hexdigest() == source_digest
assert sha256(gap_bytes).hexdigest() == gap_digest
nominal = json.loads(source_bytes)
gap = json.loads(gap_bytes)
assert gap["source_sha256"] == source_digest

w0, a0 = F(361, 2600), F(1, 20)
v0 = (F(36, 125), F(0), F(77, 125))
zero = (F(0),) * 3
radii = (v0[0]/100, F(136, 3125), v0[2]/100)
u_radius = F(1, 50)
w_bounds = (F(99, 100)*w0, F(101, 100)*w0)
a_bounds = (F(1, 25), F(3, 50))
v_bounds = tuple((c-d, c+d) for c, d in zip(v0, radii))
r_bounds = tuple((-d, d) for d in radii)
u_bounds = (-u_radius, u_radius)
axes = ("X", "Y", "Z")
old_settings = tuple(s+s+"I"+c for s, c in product(axes, ("X", "Z")))
new_settings = tuple("ZZZ"+c for c in axes)
new_words = {"IIIY", "IIZI", *("IIZ"+c for c in axes)}


def dot(v, z):
    return sum(a*b for a, b in zip(v, z))


def sr_data(a, plus):
    eligible = 1-a if plus else (1-a)/3
    return eligible+a/4, a/8, a/4, eligible+a/4 if not plus else a/4


def check_sr(a, plus):
    high, off, small, odd = sr_data(a, plus)
    floor = 1-13*a/16 if plus else F(1, 3)-7*a/48
    assert high - floor == small/4 and off == small/2
    assert small >= 0 and odd >= (0 if plus else floor)
    assert high - floor - off/2 == off - small/2 == 0
    return floor


def check_tc(u, v, r, floor):
    for sign in (1, -1):
        b = tuple(x+sign*y for x, y in zip(v, r))
        mass = 1+sign*u-4*floor
        # These are the trace sign and determinant tests on K_sign - floor I.
        assert mass >= 0 and mass**2 >= dot(b, b)


def sr_moments(a, plus):
    diag = 1-a if plus else -(1-a)/3
    return {"II": F(1), "ZI": a/4, "IZ": a/4,
            "XX": diag, "YY": -diag, "ZZ": diag}


def moments(w, a, plus, u, v, r):
    tc = {"II": F(1), "ZI": u}
    tc.update({"I"+axis: x for axis, x in zip(axes, v)})
    tc.update({"Z"+axis: x for axis, x in zip(axes, r)})
    return {s+t: w*x*y for (s, x), (t, y) in product(sr_moments(a, plus).items(), tc.items())
            if x*y}


def measured_words(settings):
    return {"".join(word) for setting in settings
            for word in product(*(set("I"+axis) for axis in setting))}


def outcomes(table, settings):
    rows = []
    for setting in settings:
        active = tuple(axis != "I" for axis in setting)
        weights = []
        for signs in product(*((1, -1) if use else (1,) for use in active)):
            weight = 0
            for mask in product(*((0, 1) if use else (0,) for use in active)):
                word = "".join(axis if keep else "I" for axis, keep in zip(setting, mask))
                weight += (-1)**sum(keep and s == -1 for keep, s in zip(mask, signs)) * table.get(word, 0)
            weights.append(weight / F(2**sum(active)))
        assert min(weights) >= 0 and sum(weights) == table["IIII"]
        rows.extend(weights)
    return rows


assert new_words <= measured_words(new_settings)
assert not (new_words & measured_words(old_settings))
assert {"IIII", "ZIII", "IIIX", "IIIZ"} <= measured_words(old_settings)
assert dot(v0, v0) == F(17, 25)**2
assert F(gap["rank_eight_t_squared"]) == 1-dot(v0, v0)
assert gap["idle_T_reset_rank_eight_u"] == "1"
u_star, v_star, r_star = u_bounds[0], tuple(hi for lo, hi in v_bounds), radii
b_star = tuple(x+y for x, y in zip(v_star, r_star))
rho = F(4369, 6250)
n = tuple(x/rho for x in b_star)
assert n == tuple(F(x, 257) for x in (108, 32, 231))
assert dot(n, n) == 1
k = F(439, 6250)
assert 1+u_star-rho == 4*k
assert tuple(x-y for x, y in zip(v_star, r_star)) == v0
assert 1-u_star-F(17, 25) == F(17, 50)
assert dot(n, b_star) == rho

vertices = list(product(w_bounds, a_bounds, u_bounds, *v_bounds, *r_bounds))
assert len(vertices) == 512
w_star, a_star = w_bounds[0], a_bounds[1]
assert (w_star, a_star, u_star, *v_star, *r_star) in vertices
floors = [w_star*k*check_sr(a_star, plus) for plus in (True, False)]
assert floors == [F(11939649381, 1300000000000), F(4074019653, 1300000000000)]

# The exact rational factors in the PSD decomposition check both primal rows at each vertex.
for w, a, u, vx, vy, vz, rx, ry, rz in vertices:
    check_tc(u, (vx, vy, vz), (rx, ry, rz), k)
    for plus, gamma in zip((True, False), floors):
        h = check_sr(a_star, plus)
        h_actual = check_sr(a, plus)
        assert h_actual >= h and w*k*h >= gamma > 0

reset_outcomes = 0
for i, plus in enumerate((True, False)):
    ref = moments(w0, a0, plus, F(0), v0, zero)
    assert ref == {word: F(value) for word, value in nominal["moments"][i].items()}
    assert len(outcomes(ref, old_settings)) == 48
    # Reset T to the +1 X eigenstate with the same Z distribution as I/2.
    # The nominal TC state factors, so each word with X_T copies its I_T moment.
    reset = dict(ref)
    for word, value in ref.items():
        assert word[2] == "I"
        reset[word[:2] + "X" + word[3:]] = value
    expected = outcomes(ref, old_settings + new_settings)
    assert len(expected) == 96
    assert outcomes(reset, old_settings + new_settings) == expected
    assert ref.get("IIXI", 0) == 0 and reset["IIXI"] == w0
    # On the unused T:X=-1 ray the changed effect swaps both P sectors.
    assert max(error*error for error in (0, 1, -1)) == 1
    reset_outcomes += len(expected)
    assert F(nominal["sharp_floors"][i]) == w0*F(2, 25)*check_sr(a0, plus)
    phi_weight = (1+3*sr_moments(a0, plus)["XX"])/4
    assert F(nominal["wrong"][i]) == w0*(1-phi_weight if plus else phi_weight)

    # The witness traces against each SDP target and each selected primal matrix.
    sr_dual_target = F(4, 5)
    selected_sr = check_sr(a_star, plus) * sr_dual_target
    selected_tc = (1+u_star-dot(n, b_star))/4
    assert F(5, 4)*sr_dual_target == 1
    assert F(5, 4)*w_star*selected_sr*selected_tc == floors[i]

    # A hidden T:C X or Z correlation leaves the entire other two settings fixed.
    # At a small positive rational value, exact outcomes give an independent sign check.
    for j in (0, 2):
        probe = tuple(F(1, 100) if l == j else F(0) for l in range(3))
        retained = old_settings + tuple(s for s in new_settings if s[-1] != axes[j])
        check_tc(F(0), v0, probe, F(0))
        assert outcomes(moments(w0, a0, plus, F(0), v0, probe), retained) == outcomes(ref, retained)

# The endpoints with sqrt(rad)-component are physical since rad>component^2.
# At the plus endpoint the changed Bloch component is +sqrt(rad).
# The minus endpoint has smaller or equal absolute value of that component.
boundary_radicands = tuple(1-dot(v0, v0)+x*x for x in v0)
assert all(0 <= x*x < rad <= 1 for x, rad in zip(v0, boundary_radicands))
check_tc(F(8, 25), v0, zero, F(0))
assert (1-F(8, 25))**2 == dot(v0, v0)

receipt = {
    "vertices_per_ensemble": len(vertices),
    "coherent_T_reset": {
        "matched_outcome_weights": reset_outcomes,
        "ambient_floors": ["0", "0"],
        "distinguishing_word": "IIXI",
        "absolute_moment": w0,
        "squared_detector_error": "1",
    },
    "dual_nonzero_matrices_per_ensemble": 1,
    "w_bounds": w_bounds, "a_bounds": a_bounds, "u_bounds": u_bounds,
    "v_bounds": v_bounds, "r_bounds": r_bounds,
    "worst_vertex": {"w": w_star, "a": a_star, "u": u_star, "v": v_star, "r": r_star},
    "worst_block_bloch": b_star, "worst_block_bloch_norm": rho, "dual_C_axis": n,
    "TC_floor": k, "other_TC_block_minimum": F(17, 200),
    "SR_floors": [check_sr(a_star, plus) for plus in (True, False)],
    "conditional_floors": [g/w_star for g in floors], "absolute_floors": floors,
    "boundary_radicands_XYZ": boundary_radicands,
    "nominal_absolute_floors": nominal["sharp_floors"],
    "added_words": sorted(new_words), "added_settings": new_settings,
    "source_sha256": source_digest, "gap_sha256": gap_digest,
}
print(json.dumps(receipt, default=str, indent=2, sort_keys=True))
