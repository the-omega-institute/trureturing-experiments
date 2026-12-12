"""Replay sharp transverse Bell floors and singular omission controls."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

here = Path(__file__).resolve().parent
if len(sys.argv) > 2:
    raise SystemExit("Usage: verify_transverse_coherence.py [bell-folded-cut directory]")
directory = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else here
source = directory / "verify_correlated_sector_floors.py"
fixture = directory / "correlated-sector-floors.replay.json"
source_hash = "edf8611e76a5548f1e33517e0f986dc38880ec45ea09cc7f24d965b7c76f11a9"
fixture_hash = "ac18b3e95473b4c68053cfb246cd41af3ffc91fc97a5108a6310018bc79e18e2"
assert sha256(source.read_bytes()).hexdigest() == source_hash
assert sha256(fixture.read_bytes()).hexdigest() == fixture_hash
with redirect_stdout(StringIO()) as output:
    model = run_path(str(source))
assert output.getvalue().encode() == fixture.read_bytes()
base = json.loads(fixture.read_bytes())
mat = model["mat"]
mul = model["complex_product"]
outcomes, moments = model["outcomes"], model["moments"]


def norm_sq(vector):
    return sum(value**2 for value in vector)


def negative(matrix):
    return mat.scale(-1, matrix)


def complex_scale(q, matrix):
    return tuple(mat.scale(q, part) for part in matrix)


def dagger(matrix):
    real, imag = matrix
    return mat.transpose(real), negative(mat.transpose(imag))


def complex_add(*matrices):
    return tuple(mat.add(*parts) for parts in zip(*matrices))


identity = mat.identity(2)
zero_matrix = mat.scale(0, identity)
paulis = dict(zip("IXYZ", ((identity, zero_matrix), (mat.X, zero_matrix),
                         (zero_matrix, negative(mat.J)), (mat.Z, zero_matrix))))


for pauli in paulis.values():
    assert dagger(pauli) == pauli and mul(pauli, pauli) == paulis["I"]


def pauli_sum(coefficients):
    return complex_add(*(complex_scale(q, paulis[axis])
                         for axis, q in zip("IXYZ", coefficients)))


def transverse_moments(block):
    coordinates = {}
    for axis, pauli in paulis.items():
        real, imag = mul(block, pauli)
        coordinates["IIX" + axis] = 2 * mat.pairing(real, identity)
        coordinates["IIY" + axis] = -2 * mat.pairing(imag, identity)
    return coordinates


def check_reconstruction(block, coordinates):
    assert transverse_moments(block) == coordinates
    x = [coordinates["IIX" + axis] for axis in paulis]
    y = [coordinates["IIY" + axis] for axis in paulis]
    yr, yi = pauli_sum(y)
    reconstructed = complex_add(pauli_sum(x), (yi, negative(yr)))
    assert reconstructed == complex_scale(4, block)
    real, imag = mul(dagger(reconstructed), reconstructed)
    assert (real[0][0] + real[1][1], imag[0][0] + imag[1][1]) == (2 * (norm_sq(x) + norm_sq(y)), 0)
    signed = (1, -1, -1, -1)
    det_real = sum(s * (a*a-b*b) for s, a, b in zip(signed, x, y))
    det_imag = -2 * sum(s*a*b for s, a, b in zip(signed, x, y))
    gram_det = real[0][0]*real[1][1] - real[0][1]**2 - imag[0][1]**2
    assert gram_det == det_real**2 + det_imag**2
    return gram_det


def sqrt_upper(value):
    grid = 10**12
    scaled = value * grid**2
    root = isqrt(scaled.numerator // scaled.denominator)
    return F(root + (root**2 < scaled), grid)


k, b = F(base["TC_floor"]), F(base["other_TC_block_minimum"])
w_min, a_max = model["w_bounds"][0], model["a_bounds"][1]
v0, w0, a0 = (model[name] for name in ("v0", "w0", "a0"))
box = (model["u_bounds"], *model["v_bounds"], *model["r_bounds"])
gaps = []
for u, *coords in product(*box):
    v, r = coords[:3], coords[3:]
    alpha, beta = ((1+sign*u-sqrt_upper(norm_sq(tuple(x+sign*y for x, y in zip(v, r)))))/4
                   for sign in (1, -1))
    assert min(alpha, beta) >= k
    assert alpha*beta >= k*b
    gaps.append(alpha*beta - k*b)
assert len(gaps) == 128 and gaps.count(0) == 4


def weak_ray(axis):
    assert norm_sq(axis) == 1
    return complex_scale(F(1, 2), pauli_sum((1, *(-x for x in axis))))


worst = base["worst_vertex"]
u = F(worst["u"])
v, r = (list(map(F, worst[name])) for name in ("v", "r"))
axis_a, axis_d = tuple(map(F, base["dual_C_axis"])), tuple(x/F(17, 25) for x in v0)
p_a, p_d = weak_ray(axis_a), weak_ray(axis_d)
for sign, ray, floor in ((1, p_a, k), (-1, p_d, b)):
    diagonal = complex_scale(F(1, 4), pauli_sum((1+sign*u, *(x+sign*y for x, y in zip(v, r)))))
    assert ray == dagger(ray) == mul(ray, ray)
    assert mat.pairing(ray[0], identity) == 1
    assert mul(diagonal, ray) == complex_scale(floor, ray)

# A rational matrix proportional to the unit-norm map between the weak rays.
coupler = mul(p_a, p_d)
coupler_square = mul(dagger(coupler), coupler)
norm_factor = mat.pairing(coupler_square[0], identity)
assert norm_factor > 0 and coupler_square == complex_scale(norm_factor, p_d)
assert mul(coupler, dagger(coupler)) == complex_scale(norm_factor, p_a)
assert mul(p_a, coupler) == mul(coupler, p_d) == coupler
critical_square = k*b
assert critical_square == F(7463, 1250000)

sr_floors = [model["check_sr"](a_max, plus) for plus in (True, False)]
for plus, floor in zip((True, False), sr_floors):
    overlap, score = model["sr_dual"](a_max, plus)
    assert overlap > 0 and score/overlap == floor
absolute_multipliers = [w_min * floor for floor in sr_floors]
assert [q*k for q in absolute_multipliers] == list(map(F, base["absolute_floors"]))
example_cap, example_floor = F(1, 100), F(13, 200)
slack = (k-example_floor)*(b-example_floor)-example_cap**2
assert slack == F(3, 625000)
assert norm_sq(v0) == F(17, 25)**2

old = model["old_settings"] + model["new_settings"]
added = tuple("ZZ"+t+c for t, c in product("XY", "XYZ"))
words = {"II"+t+c for t, c in product("XY", "IXYZ")}
span = model["measured_words"]
assert len(words) == 8 and not words & span(old) and words <= span(added)
nominal = [moments(w0, a0, plus, F(0), v0, model["zero"]) for plus in (True, False)]


def matching_rows(changed_records, settings):
    total = 0
    for reference, changed in zip(nominal, changed_records):
        expected = outcomes(reference, settings)
        assert outcomes(changed, settings) == expected
        total += len(expected)
    return total


def shifted_records(changes):
    return [{**record, **{word: w0 * value for word, value in changes.items()}}
            for record in nominal]


# At nominal A=D, the perturbed diagonal blocks are A +/- t sigma_j.
# For j != I, t=(sqrt(c*c+1-|v0|^2)-c)/4, c=|v0_j|.
root_data = {"I": ("2/25", 3)}
for axis, coordinate, scale, offset, radicand in zip(
        "XYZ", v0, (125, 25, 500), (9, 0, 77), (606, 21, 14329)):
    c = abs(coordinate)
    assert c*scale/4 == offset
    assert (c*c+1-norm_sq(v0)) * (F(scale, 4)**2) == radicand
    # The opposite block has squared Bloch length 1-16*c*t.
    # t <= 1/4 follows from the defining quadratic and c >= 0.
    assert 0 <= c < 1 and c*c <= norm_sq(v0)
    expression = f"(sqrt({radicand})-{offset})/{scale}" if offset else f"sqrt({radicand})/{scale}"
    root_data[axis] = (expression, 2 if c == 0 else 3)
nominal_weak, nominal_strong = (1-F(17, 25))/4, (1+F(17, 25))/4
assert nominal_weak == F(root_data["I"][0])
assert sorted((0, 2*nominal_weak, nominal_strong-nominal_weak, nominal_strong+nominal_weak)) == [
    0, F(4, 25), F(17, 50), F(1, 2)]

omissions = {}
test_scale = F(1, 100)
assert test_scale < nominal_weak
for t, c in product("XY", "IXYZ"):
    word = "II"+t+c
    real, imag = paulis[c]
    block = (real, imag) if t == "X" else (imag, negative(real))
    changes = dict.fromkeys(words, F(0))
    changes[word] = F(4)
    check_reconstruction(block, changes)
    # The Born-weight change has zero coefficient of t for every retained
    # row. Testing at a small rational scale evaluates that affine coefficient.
    changed_records = shifted_records({word: 4*test_scale})
    norm, rank = root_data[c]
    result = {"norm": norm, "TC_rank": rank, "ambient_floors": [0, 0],
              "retained_transverse_moments": len(words - {word}),
              "matched_baseline_outcome_weights": matching_rows(changed_records, old)}
    if c != "I":
        retained = tuple(setting for setting in added if setting[2:] != t+c)
        assert words - span(retained) == {word}
        result["matched_outcome_weights_with_one_setting_omitted"] = matching_rows(
            changed_records, old + retained)
    omissions[word] = result

# The R344 planar layout and its one-setting extension both miss IIYY.
planar = tuple(setting for setting in added if setting[-1] in "XZ")
yy_control = shifted_records({"IIYY": 4*test_scale})
planar_rows = matching_rows(yy_control, old + planar)
extended_planar_rows = matching_rows(yy_control, old + planar + ("ZZXY",))
assert (planar_rows, extended_planar_rows) == (320, 352)

# One corner of the symmetric moment box realizes the Frobenius upper bound.
box_corner = dict.fromkeys(words, example_cap)
box_corner["IIYZ"] = -example_cap
block_real = pauli_sum([box_corner["IIX"+axis] for axis in paulis])
yr, yi = pauli_sum([box_corner["IIY"+axis] for axis in paulis])
box_block = complex_scale(F(1, 4), complex_add(block_real, (yi, negative(yr))))
assert check_reconstruction(box_block, box_corner) == 0
assert sum(value**2 for value in box_corner.values())/8 == example_cap**2
# Nominal diagonals are >= 2/25 I, so this rank-one corner is PSD on the cut.
assert example_cap < nominal_weak

# Common SR-controlled T reset on the two unobserved odd Bell tags.
odd_plus, odd_minus = (mat.projector((0, 1, sign, 0)) for sign in (1, -1))
subtract = model["subtract"]
tag = subtract(odd_plus, odd_minus)
t_plus, t_minus = (mat.projector((1, sign)) for sign in (1, -1))
half_identity = mat.scale(F(1, 2), identity)
assert mat.transpose(tag) == tag and mat.pairing(tag, mat.identity(4)) == 0
assert mat.multiply(odd_plus, odd_minus) == mat.scale(0, tag)
assert subtract(t_plus, t_minus) == mat.X
assert mat.multiply(t_plus, t_minus) == zero_matrix
assert subtract(mat.multiply(mat.Z, mat.multiply(mat.X, mat.Z)), negative(mat.X)) == zero_matrix

# Each measured Pauli word with X_T has only I/Z on SR.
# The entire raw record is determined by these words, including marginals.
differences = {}
real_paulis = {"I": identity, "Z": mat.Z}
c_moments = dict(zip("IXYZ", (1, *v0)))
for word in sorted(span(old + added)):
    s, r, t, c = word
    if t == "X":
        differences[word] = mat.pairing(mat.tensor(real_paulis[s], real_paulis[r]), tag) * c_moments[c]
assert differences and not any(differences.values())

tagged_records = []
tagged_floor = None
nominal_wrong = [F(value) for value in model["nominal"]["wrong"]]
for i, plus in enumerate((True, False)):
    state, target = model["sr_state"](a0, plus)
    population = mat.pairing(state, odd_plus)
    assert population > 0 and population == mat.pairing(state, odd_minus)
    for ray in (odd_plus, odd_minus):
        assert mat.multiply(state, ray) == mat.scale(population, ray)

    even_state = subtract(state, mat.scale(population, mat.add(odd_plus, odd_minus)))
    # The even compression and the two positive reset terms make this PSD.
    even = subtract(mat.identity(4), mat.add(odd_plus, odd_minus))
    assert even_state == mat.multiply(even, mat.multiply(state, even))
    sr_t = mat.add(mat.tensor(even_state, half_identity),
                   mat.scale(population, mat.tensor(odd_plus, t_plus)),
                   mat.scale(population, mat.tensor(odd_minus, t_minus)))
    nominal_sr_t = mat.tensor(state, half_identity)
    assert subtract(sr_t, nominal_sr_t) == mat.scale(population/2, mat.tensor(tag, mat.X))
    assert sr_t != nominal_sr_t and mat.pairing(sr_t, mat.identity(8)) == 1
    same_cut_wrong = w0 * mat.pairing(sr_t, mat.tensor(subtract(mat.identity(4), target), identity))
    assert same_cut_wrong == nominal_wrong[i]
    if not plus:
        kernel = mat.tensor(odd_plus, t_minus)
        target_overlap = mat.pairing(kernel, mat.tensor(target, identity))
        assert target_overlap == 1 and mat.multiply(sr_t, kernel) == mat.scale(0, sr_t)
        tagged_floor = w0 * mat.pairing(sr_t, kernel) / target_overlap
        assert tagged_floor == 0

    record = nominal[i]
    tagged_records.append({**record, **{word: record.get(word, 0) + w0 * population * value
                                       for word, value in differences.items()}})

matched_tagged_rows = matching_rows(tagged_records, old + added)
assert matched_tagged_rows == 384 and tagged_floor == 0

receipt = {
    "model": "conditional SR|TC product at the common selected cut",
    "baseline_source_sha256": source_hash,
    "baseline_fixture_sha256": fixture_hash,
    "baseline_replay_byte_identical": True,
    "checked_diagonal_vertices": len(gaps),
    "product_equalities": gaps.count(0),
    "strict_product_gap_lower_bound": min(gap for gap in gaps if gap),
    "weak_block_minima": [k, b],
    "weak_ray_coupler_squared_norm_before_normalization": norm_factor,
    "critical_cap_squared": critical_square,
    "sharp_TC_floor": "max(0,(k+b-sqrt((k-b)^2+4*epsilon^2))/2)",
    "absolute_floor_multipliers": absolute_multipliers,
    "zero_coherence_absolute_floors": [q*k for q in absolute_multipliers],
    "example": {"moment_abs_cap": example_cap, "norm_cap": example_cap,
                "rational_TC_lower_bound": example_floor, "determinant_slack": slack,
                "absolute_floor_lower_bounds": [q*example_floor for q in absolute_multipliers]},
    "baseline_settings": old,
    "added_settings": added,
    "conditional_moments": sorted(words),
    "omitted_coordinates": omissions,
    "planar_control": {"omitted_word": "IIYY", "matched_outcome_weights": planar_rows,
                       "with_ZZXY": extended_planar_rows, "sharp_norm_at_nominal_data": root_data["Y"][0]},
    "outside_product_control": {
        "matched_outcome_weights": matched_tagged_rows,
        "nominal_wrong_weights": nominal_wrong,
        "TC_reduction_and_ZT_pinching_equal_nominal": True,
        "minus_ambient_floor": tagged_floor,
    },
}
print(json.dumps(receipt, default=str, indent=2, sort_keys=True))
