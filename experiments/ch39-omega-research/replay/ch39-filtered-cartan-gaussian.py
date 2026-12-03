"""Replay the rank-five Wilson Cartan masses and the separate local YM mode sum."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys

from flint import arb, ctx

PINS = {
    "ch39-filtered-diagonal-hessian.md": ("fbe472eed32833ec748b38b681cdede4dc8debe9", "b130ef69a4ee6e281b752cad0f4b20ef8e5768e64fa88741541356e469aea92b"),
    "ch39-filtered-diagonal-hessian.json": ("fbe472eed32833ec748b38b681cdede4dc8debe9", "ef28852e9c52501afda5d6055229819688023b03309f196a1b96d38305579744"),
    "ch39-rank-five-dynamical-wilson-boson.md": ("1b3e0270eb3f6a1be71e541f719614968c5e8491", "e5ba9a11ae20d82ea2179fc6005ebe4b8ca47d98dba0123e49bfd53c1c063bc0"),
    "ch39-one-loop-radial-curvature.md": ("62937875bde841108d52aab15ed10d4bc4c8763a", "5f77016d4bc945fcba1b50bbc9489a998c4456d3b4e257882f49f0d6091ded50"),
    "ch39-rank-five-local-ym-morse.md": ("d4a8ec186a6f0f0e3e9b7e241eae938fbfff8795", "619384dabb9db1fed832dc8f40613c40b9fa6d3538c2a9e8c9540c95021b0f21"),
    "ch39-rank-five-local-ym-morse.json": ("d4a8ec186a6f0f0e3e9b7e241eae938fbfff8795", "fb6a6d09c8d70e47f500053b782a63a4c9889f5813fb5dbd5f672bff2d9f46d0"),
}

FACES = tuple(combinations(range(5), 2))
N = 169
L = 13


def pinned_inputs(directory):
    data = {}
    for name, (_, digest) in PINS.items():
        path = directory / name
        payload = path.read_bytes() if path.is_file() else __loader__.get_data(str(path))
        assert sha256(payload).hexdigest() == digest, name
        if name.endswith(".json"):
            data[name] = json.loads(payload)
    return data


def a(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def enclosed(value, lower, upper):
    assert a(lower) < value < a(upper), (value, lower, upper)
    return [lower, upper]


def decimal_cell(value, digits=10):
    scale = 10**digits
    left = int((value.lower()*scale).floor().unique_fmpz())
    right = int((value.upper()*scale).ceil().unique_fmpz())
    def show(integer):
        whole, remainder = divmod(abs(integer), scale)
        return f"{'-' if integer < 0 else ''}{whole}.{remainder:0{digits}d}"
    return [show(left), show(right)]


def dot(x, y):
    return sum(p*q for p, q in zip(x, y))


def face_coefficients(k, v):
    return tuple(k[i]*v[j]-k[j]*v[i] for i, j in FACES)


def diagonal_modes(source, pi):
    assert source["reference"]["weights"] == [66, 26, 17, 66, 66]
    short_faces = tuple(tuple(x) for x in source["reference"]["face_fluxes"])
    assert short_faces[0] == short_faces[3] == tuple(-x for x in short_faces[4])
    active = {ij for ij, number in zip(FACES, short_faces[0]) if number}
    assert active == {(0, 1), (0, 4), (1, 4)}
    assert sum((r-s)**2 for r in range(N) for s in range(N)) == N*N*4760
    tau2 = (2*pi)**2
    response = 21*4760*tau2/N**2
    r = ((pi/L).sin()/(pi/L))**2

    # Covectors are represented by their values on the five steps.
    k = (0, 0, 1, 0, -1)
    v = (0, 0, F(-1,2), 1, F(-1,2))
    c = (1, 0, 0, -1, 0)
    for p in (k, v, c):
        assert sum(p) == 0
    assert dot(k, v) == 0 and dot(k, k) == 2 and dot(v, v) == F(3,2)
    # Check the inverse four-coordinate metric independently of the five-step norm.
    assert dot(v[:4], v[:4]) + sum(v[:4])**2 == F(3,2)
    norm_h = F(dot(c, c)*dot(v, v), 2)
    norm_b = 66*norm_h
    assert norm_h == F(3,2) and norm_b == 99
    physical_mass_denominator = 2*norm_b
    f = face_coefficients(k, v)
    assert sum(x*x for x in f) == 3
    assert {ij for ij, x in zip(FACES, f) if x} == {(2,3), (2,4), (3,4)}
    assert all(not x or ij not in active for ij, x in zip(FACES, f))

    def zero_face_form(k, p, q):
        # |k(D_i)| is 0 or 1 for these frequencies.
        return sum(a(x*y)*r**(abs(k[i])+abs(k[j]))
                   for (i,j), x, y in zip(FACES, face_coefficients(k, p), face_coefficients(k, q))
                   if x*y)

    window = zero_face_form(k, v, v)
    assert abs(window-(2*r+r*r)) < arb("1e-50")
    hess = dot(c,c)*tau2*(66*3-response*window)
    enclosed(hess, *source["witness"]["E_B_second_derivative"])
    enclosed(hess/a(norm_h), *source["witness"]["E_B_Rayleigh"])
    mu_witness = hess/a(physical_mass_denominator)
    assert mu_witness < 0

    # Check six distinct signed-frequency classes related by the permutations
    # preserving the three supported u faces. Each carries two Cartan colors.
    mixed_modes = []
    for pos, neg in product((2,3), (0,1,4)):
        other = 5-pos
        k_other = tuple((i == pos)-(i == neg) for i in range(5))
        s = tuple(F(int(i == other)) - F(int(i == pos or i == neg),2) for i in range(5))
        assert sum(s) == dot(k_other,s) == 0
        assert dot(s,s) == norm_h
        faces = face_coefficients(k_other,s)
        assert all(not x or ij not in active for ij, x in zip(FACES,faces))
        assert sum(x*x for x in faces) == 3
        assert abs(zero_face_form(k_other,s,s)-window) < arb("1e-50")
        mixed_modes.append(k_other[:4])
    assert len(set(mixed_modes)) == 6

    # At k=e3-e4, check all polarizations by an orthogonal step-coordinate basis.
    k = (0,0,1,-1,0)
    basis = [(1,-1,0,0,0), (1,1,0,0,-2), (-2,-2,3,3,-2)]
    assert all(sum(p) == dot(k,p) == 0 for p in basis)
    for i, j in combinations(range(3),2):
        assert dot(basis[i],basis[j]) == 0
        assert abs(zero_face_form(k,basis[i],basis[j])) < arb("1e-50")
    for p in basis:
        assert all(not x or ij not in active for ij, x in zip(FACES,face_coefficients(k,p)))
        assert dot(face_coefficients(k,p),face_coefficients(k,p)) == 2*dot(p,p)
    responses = [2*r, 2*r, (4*r+6*r*r)/5]
    masses = [tau2*(2-response*zero_face_form(k,p,p)/(66*dot(p,p))) for p in basis]
    for mass, p, expected in zip(masses, basis, responses):
        assert mass < 0
        assert abs(zero_face_form(k,p,p)/dot(p,p)-expected) < arb("1e-50")

    real_trial_count = 6*2*2
    real_exact_count = 3*2*2
    imag_coefficient = (real_trial_count*mu_witness**2 + 8*masses[0]**2 + 4*masses[2]**2)/(64*pi)
    beta = a(F(15*29,320))/(arb(5).sqrt()*pi**4)
    return {
        "witness_weighted_Haar_norm_squared_turn": str(norm_b),
        "witness_mass_denominator_turn": str(physical_mass_denominator),
        "witness_mass_R_squared_upper_bound": decimal_cell(mu_witness),
        "witness_mass_over_MKK_squared_upper_bound": decimal_cell(mu_witness/tau2),
        "six_mixed_frequency_representatives": mixed_modes,
        "real_modes_bounded_by_witness": real_trial_count,
        "real_modes_exact_at_e3_minus_e4": real_exact_count,
        "exact_masses_R_squared_with_real_multiplicity": [
            [decimal_cell(masses[0]), 8], [decimal_cell(masses[2]), 4]
        ],
        "real_negative_modes_at_least": real_trial_count+real_exact_count,
        "imag_lower_bound_coefficient_in_both_matched_frames": decimal_cell(imag_coefficient),
        "fermion_K_times_R0_to_four": decimal_cell(beta),
        "imag_lower_bound_over_K_y_cubed": decimal_cell(imag_coefficient/beta),
        "imag_lower_bound_over_D_y_cubed": decimal_cell(2*imag_coefficient/beta),
    }


def ym_comparator(source, pi):
    roots = source["roots"]
    height_numerators = source["zero"]["height_numerators"]
    denominator = source["zero"]["height_denominator"]
    height = (arb(height_numerators[0])/denominator).union(arb(height_numerators[1])/denominator)
    tau = 2*pi
    def residue(value):
        return value-int(value.floor().unique_fmpz())

    theta = [(1-arb(d)/1734).acos() for d in (244,724,804)]
    x, y = [residue(height*(angle-theta[0])/tau) for angle in theta[1:]]
    phases = {"15": (2*x+a(F(1,6)),2*y+a(F(1,3))), "35": (-x,-y),
              "45": (2*x+a(F(1,3)),2*y+a(F(2,3)))}
    energy_sum = {"rank_four": arb(0), "rank_two": arb(0)}
    real_count = 0
    by_root = {}
    for name, root in roots.items():
        strong, weak = sorted(root["squared_frequencies"], reverse=True)
        total = arb(0)
        if root["rank"] == 4:
            levels = [n for n in range(8) if (2*n+1)**2*weak < strong]
            assert levels == root["negative_weak_levels"] and 17**2*weak > strong
            multiplicity = 2*abs(root["pfaffian"])
            for n in levels:
                eigenvalue = ((2*n+1)*arb(weak).sqrt()-arb(strong).sqrt())/tau
                total += multiplicity*eigenvalue**2
                real_count += multiplicity
            energy_sum["rank_four"] += total
        elif root["rank"] == 2:
            alpha = tuple(map(residue, phases[name]))
            expected = {tuple(row["n"]): row["mass_squared_times_1e6"] for row in root["negative_momenta"]}
            seen = set()
            assert arb(strong).sqrt()/tau < 2  # The published trace bound excludes the exterior.
            for n, m in product(range(-4,5), repeat=2):
                u, v = alpha[0]+n, alpha[1]+m
                q = ((4*u*u+2*u*v+4*v*v)/3 if name != "35" else 2*u*u-2*u*v+2*v*v/3)
                eigenvalue = q - arb(strong).sqrt()/tau
                assert eigenvalue < 0 or eigenvalue > 0
                if eigenvalue < 0:
                    seen.add((n,m))
                    lo, hi = expected[n,m]
                    assert lo < eigenvalue*10**6 < hi
                    total += 2*root["degree"]*eigenvalue**2
                    real_count += 2*root["degree"]
            assert seen == set(expected)
            energy_sum["rank_two"] += total
        by_root[name] = decimal_cell(total, digits=7)
    closed_form = (1386-162*arb(45).sqrt())/(2*pi**2)
    assert abs(energy_sum["rank_four"]-closed_form) < arb("1e-50")
    assert real_count == source["actual_real"] == 80
    total = sum(energy_sum.values())
    return {
        "zero_ordinal": source["zero"]["ordinal"],
        "real_negative_count": real_count,
        "sum_m_four_over_MKK_four_by_root": by_root,
        "sum_m_four_over_MKK_four_full_rank": decimal_cell(energy_sum["rank_four"], digits=7),
        "sum_m_four_over_MKK_four_rank_two": decimal_cell(energy_sum["rank_two"], digits=7),
        "sum_m_four_over_MKK_four": decimal_cell(total, digits=7),
        "abs_Im_V_over_MKK_four": decimal_cell(total/(64*pi), digits=9),
    }


def main():
    ctx.prec = 224
    ctx.threads = 1
    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    data = pinned_inputs(directory)
    pi = arb.pi()
    result = {
        "sources": {name: {"commit": commit, "sha256": digest} for name, (commit,digest) in PINS.items()},
        "filtered": diagonal_modes(data["ch39-filtered-diagonal-hessian.json"], pi),
        "ordinary_YM_comparator": ym_comparator(data["ch39-rank-five-local-ym-morse.json"], pi),
        "evidence": "written derivation and rational geometry with outward Arb intervals",
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
