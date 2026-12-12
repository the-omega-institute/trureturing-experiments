"""Replay the finite action from ordered spin products using rational Taylor jets."""

from fractions import Fraction as Q
from hashlib import sha1
from itertools import combinations, pairwise
import json
from pathlib import Path
import runpy
import subprocess
import sys


COMMIT = "a9ac9e735c3adc34d289a1d1b93172aa9601854e"
BLOBS = {
    "cycle-dynamics.md": "10c13f8111c7e99642dc60446795858717082f1e",
    "replay-cycle-dynamics.py": "55f9d503ebed05a9702705973eddec5fb48b6584",
    "replay-cycle-dynamics.json": "97e0f1149c65cda26948c33b90d2a4e9918da88e",
    "replay.py": "b362f15cee9e08908ab34143cfdb3a61213f9794",
    "replay.json": "fa4a8acd571d311beaf3185508ab24f322ed9bee",
}
FACES = ((0, 1, 2, 0), (0, 1, 3, 0), (0, 2, 1, 3, 0),
         (0, 2, 1, 4, 0), (0, 3, 1, 5, 0))
EDGES = ((0, 1), (2, 1), (3, 1), (4, 1), (5, 1))
I, J, X, Y = tuple(tuple(Q(i == j) for j in range(4)) for i in range(4))
ZERO = (Q(0),) * 4
T0 = (Q(4, 5), Q(3, 5), Q(0), Q(0))
M = Q(25, 14)
ETA_STAR = Q(15625, 7378)
ORDER = 3


def verify_sources(source):
    for name, blob in BLOBS.items():
        raw = (source / name).read_bytes()
        assert sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == blob, name
    expected = (source / "replay-cycle-dynamics.json").read_bytes()
    result = subprocess.check_output([sys.executable, "-IBS", source / "replay-cycle-dynamics.py"])
    assert result == expected
    return json.loads(result)


def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def qconj(q):
    return (q[0], -q[1], -q[2], -q[3])


def qscale(q, scale):
    return tuple(scale * component for component in q)


def qsum(quaternions):
    return tuple(map(sum, zip(*quaternions)))


def const(q):
    return (q,) + (ZERO,) * ORDER


def jet_product(p, q):
    return tuple(qsum(qmul(p[j], q[i-j]) for j in range(i+1))
                 for i in range(ORDER+1))


def rotor_jet(q, tangent):
    # Left exponential with derivative tangent at q. Taylor coefficients through t^3.
    left = qmul(tangent, qconj(q))
    assert left[0] == 0
    norm_sq = sum(component**2 for component in left)
    return q, tangent, qscale(q, -norm_sq/2), qscale(tangent, -norm_sq/6)


def loop_jet(edges, face):
    result = const(I)
    for edge in pairwise(face):
        if edge in edges:
            rotor = edges[edge]
        else:
            rotor = tuple(map(qconj, edges[edge[::-1]]))
        result = jet_product(rotor, result)
    return result


def face_jets(rotors, direction):
    axial = [qmul(J, q) for q in rotors]
    tangents = [qsum((qscale(axial[i], a), qscale(X, b), qscale(Y, c)))
                for i, (a, b, c) in enumerate(zip(*direction))]
    edges = {(0, i): const(I) for i in range(2, 6)}
    edges.update({edge: rotor_jet(q, t) for edge, q, t in zip(EDGES, rotors, tangents)})
    values = []
    for face in FACES:
        s = [coefficient[0] for coefficient in loop_jet(edges, face)]
        values.append(tuple(Q(i == 0) - sum(s[j] * s[i-j] for j in range(i+1))
                            for i in range(ORDER+1)))
    return values


def direction(*positions):
    return [[Q(sum(value for axis, index, value in positions if (axis, index) == (a, i)))
             for i in range(5)] for a in range(3)]


ODD = direction((0, 1, 1), (0, 2, -1))


def energy_jet(rotors, weights, vector):
    return tuple(sum(weight * value for weight, value in zip(weights, row))
                 for row in zip(*face_jets(rotors, vector)))


def hessian(rotors, weights):
    coordinates = [(axis, edge) for axis in range(3) for edge in range(3)]
    diagonal = [energy_jet(rotors, weights, direction((*pos, 1))) for pos in coordinates]
    matrix = [[Q(0)] * 9 for _ in coordinates]
    for i, row in enumerate(diagonal):
        matrix[i][i] = 2 * row[2]
    for i, j in combinations(range(9), 2):
        pair = direction((*coordinates[i], 1), (*coordinates[j], 1))
        value = energy_jet(rotors, weights, pair)[2] - diagonal[i][2] - diagonal[j][2]
        matrix[i][j] = matrix[j][i] = value
    return [row[1] for row in diagonal], matrix


def quadratic(matrix, a, b):
    return sum(a[i] * matrix[i][j] * b[j] for i in range(len(a)) for j in range(len(b)))


def positive_pivot_det(matrix):
    work = [list(row) for row in matrix]
    determinant = Q(1)
    for k in range(len(work)):
        pivot = work[k][k]
        assert pivot > 0
        determinant *= pivot
        for i in range(k+1, len(work)):
            for j in range(k+1, len(work)):
                work[i][j] -= work[i][k] * work[k][j] / pivot
    return determinant


def transport_face_data(source, rotors):
    # All listed samples have real spin matrices. Differentiate in all three
    # quaternion directions above, and verify the actual compatible samples here.
    m, mul, scale, inv, trace, congruence, pauli, det = (
        source[name] for name in ("matrix", "multiply", "scale", "inverse_sl2", "trace",
                                  "congruence", "pauli_coefficients", "determinant")
    )
    identity = m(1, 0, 0, 1)
    frames = (identity, m(2, 0, 0, "1/2"), scale(m(5, 3, 3, 5), Q(1, 4)),
              m("1/2", 0, 0, 2), identity, identity)
    lifts = [mul(frame, frame) for frame in frames]
    rest = {(0, i): identity for i in range(2, 6)}
    for edge, (a, b, c, d) in zip(EDGES, rotors):
        assert c == d == 0
        rest[edge] = m(a, b, -b, a)
    links = {}
    trace_factors = {}
    for (v, w), rotor in rest.items():
        link = mul(mul(frames[w], rotor), inv(frames[v]))
        for (a, b), oriented in (((v, w), link), ((w, v), inv(link))):
            assert congruence(oriented, lifts[a]) == lifts[b]
            links[a, b] = oriented
            density = scale(lifts[a], 1 / trace(lifts[a]))
            trace_factors[a, b] = trace(congruence(oriented, density))
            assert trace_factors[a, b] == trace(lifts[b]) / trace(lifts[a])
    data = []
    for face in FACES:
        loop = identity
        trace_factor = Q(1)
        for v, w in pairwise(face):
            loop = mul(links[v, w], loop)
            trace_factor *= trace_factors[v, w]
        assert trace_factor == 1
        basis = (identity, m(0, 1, 1, 0), m(0, -1, 1, 0), m(1, 0, 0, -1))
        cols = [pauli(congruence(loop, element)) for element in basis]
        full_trace = sum(col[i] for i, col in enumerate(cols))
        assert all(cols[i] == basis_col for i, basis_col in ((0, (1, 0, 0, 0)),
                                                           (2, (0, 0, 1, 0))))
        assert det(((cols[1][1], cols[3][1]), (cols[1][3], cols[3][3]))) == 1
        data.append({"cost": 1 - trace(loop)**2/4, "lorentz_trace": full_trace,
                     "lorentz_determinant": 1})
    assert [face["cost"] for face in data] == [j[0] for j in face_jets(rotors, direction())]
    assert all(face["lorentz_trace"] == 4*(1-face["cost"]) for face in data)
    return data


def weights(lam, eta):
    return Q(1), Q(1), eta, lam, lam


def axial_rotors(t, anchor):
    return I, t, qconj(t), anchor, qconj(anchor)


def sample(source, rotors, lam, eta, sign, secondary=True):
    wts = weights(lam, eta)
    gradient, matrix = hessian(rotors, wts)
    assert gradient == [0]*9
    odd = [Q(0), Q(1), Q(-1)] + [Q(0)]*6
    even = [Q(0), Q(1), Q(1)] + [Q(0)]*6
    units = [[Q(i == j) for j in range(9)] for i in range(9)]
    complement = [units[0], even, *units[3:]]
    assert all(quadratic(matrix, vector, odd) == 0 for vector in complement)
    eigenvalue = quadratic(matrix, odd, odd)/2
    assert (eigenvalue > 0) - (eigenvalue < 0) == sign
    comp = [[quadratic(matrix, a, b) for b in complement] for a in complement]
    comp_det = positive_pivot_det(comp)
    # The determinant in the complement basis has a factor of two from even.
    # Together with the odd basis norm this gives det(H) = comp_det*eigenvalue/2.
    det = comp_det * eigenvalue / 2
    faces = transport_face_data(source, rotors)
    energy = sum(w * f["cost"] for w, f in zip(wts, faces))
    trial = (J, rotors[3], rotors[4], rotors[3], rotors[4])
    gap = energy - energy_jet(trial, wts, direction())[0]
    assert all(f["cost"] > 0 for f in faces)
    assert gap > 0 if secondary else gap < 0
    for coordinate in range(3):
        values = face_jets(rotors, direction((0, coordinate, 1)))
        for face, weight, jet in zip(faces, wts, values):
            face.setdefault("weighted_axial_derivatives", []).append(weight * jet[1])
    result = dict(lam=lam, eta=eta, axial_odd_eigenvalue=eigenvalue, hessian_det=det,
                  energy=energy, trial_energy_gap=gap, faces=faces,
                  axial_slice_third_derivative=6*energy_jet(rotors, wts, ODD)[3],
                  inertia_positive_zero_negative=[8+(sign > 0), int(sign == 0), int(sign < 0)],
                  hessian=matrix)
    if secondary and eta == 2:
        shifted = [[h - eigenvalue*sum(x*y for x, y in zip(a, b))
                    for h, b in zip(row, complement)] for row, a in zip(comp, complement)]
        positive_pivot_det(shifted)
        result["smallest_hessian_eigenvalue"] = eigenvalue
    return result


def verify_fold(rotors):
    base = energy_jet(rotors, weights(M+ETA_STAR, ETA_STAR), ODD)
    nu = energy_jet(rotors, (0, 0, 0, 1, 1), ODD)
    mu = energy_jet(rotors, (0, 0, 1, 1, 1), ODD)
    assert base[1] == base[2] == mu[1] == 0
    f_nu, f_xmu, f_xx, f_xnu = nu[1], 2*mu[2], 6*base[3], 2*nu[2]
    assert (f_nu, f_xmu, f_xx, f_xnu) == (
        Q(-672, 625), Q(-2108, 625), Q(-14400, 527), Q(2108, 625)
    )
    fold = f_xmu**2/(2*f_xx*f_nu)
    assert fold == Q(146363183, 756000000)
    return {"F_nu": f_nu, "F_xmu": f_xmu, "F_xx": f_xx, "F_xnu": f_xnu,
            "det_d_F_Fx_over_d_x_nu": -f_nu*f_xx,
            "det_restricted_hessian_of_F": -f_xmu**2,
            "fold_nu_coefficient_of_mu_squared": fold}


def main():
    source = Path(__file__).resolve().parent
    accepted = verify_sources(source)
    primitives = runpy.run_path(str(source / "replay.py"))
    anchor_matrix = json.loads((source / "replay.json").read_text())["cases"]["rotating"]["spin_loop"]
    anchor = tuple(map(Q, anchor_matrix[0])) + (Q(0), Q(0))
    assert anchor == (Q(3, 5), Q(4, 5), 0, 0)
    fixed = axial_rotors(T0, anchor)

    pinned = (J, anchor, qconj(anchor), anchor, qconj(anchor))
    pinned_faces = face_jets(pinned, direction((0, 0, 1)))[:2]
    assert str(sum(face[0] for face in pinned_faces)) == accepted["pinned"]["total_energy"] == "18/25"
    assert [str(face[1]) for face in pinned_faces] == accepted["pinned"]["axial_derivatives"]
    all_free = axial_rotors(anchor, anchor)
    original_rows = [[14*p[1], 14*q[1], 25*r[1]]
                     for coordinate in range(3)
                     for p, q, r in [face_jets(all_free, direction((0, coordinate, 1)))[:3]]]
    assert all(sum(row) == 0 for row in original_rows)
    assert [str(v) for v in original_rows[0]] == [
        row[0] for row in accepted["all_free"]["weighted_axial_derivatives"]
    ]
    original_weights = (14, 14, 25, 0, 0)
    original_gradient, original_hessian = hessian(all_free, original_weights)
    assert original_gradient == [0]*9
    assert original_hessian[0][0] == Q(-392, 25)
    assert original_hessian[3][3] == original_hessian[6][6] == Q(504, 25)

    report = {"source_commit": COMMIT, "source_git_blobs": BLOBS, "accepted_replay_byte_match": True}
    report["accepted_pinned_energy"] = Q(18, 25)
    report["accepted_all_free_axial_and_transverse_second_derivatives"] = [
        original_hessian[i][i] for i in (0, 3, 6)
    ]
    report["fixed"] = [sample(primitives, fixed, M+eta, eta, sign)
                       for eta, sign in ((Q(2), 1), (ETA_STAR, 0), (Q(3), -1))]
    assert report["fixed"][0]["energy"] == Q(1973, 625)
    assert report["fixed"][0]["smallest_hessian_eigenvalue"] == Q(869, 4375)
    assert [sample["trial_energy_gap"] for sample in report["fixed"]] == [
        98*sample["lam"]/625 for sample in report["fixed"]
    ]
    report["paired"] = []
    for r, sign in ((Q(-1, 1000), 1), (Q(1, 1000), -1)):
        offset = ((1-r*r)/(1+r*r), 2*r/(1+r*r), Q(0), Q(0))
        shifted = axial_rotors(qmul(T0, offset), anchor)
        base = energy_jet(shifted, weights(M, Q(0)), ODD)[1]
        slope = energy_jet(shifted, (0, 0, 1, 1, 1), ODD)[1]
        eta = -base/slope
        assert (eta > ETA_STAR) == (sign > 0)
        report["paired"].append(dict(r=r, fixed=sample(primitives, fixed, M+eta, eta, -sign),
                                     shifted=sample(primitives, shifted, M+eta, eta, sign)))
    report["fold"] = verify_fold(fixed)

    v = (Q(5, 13), Q(12, 13), 0, 0)
    w = (Q(-5, 13), Q(12, 13), 0, 0)
    lam = Q(50875, 14196)
    global_min = sample(primitives, (J, v, w, anchor, qconj(anchor)), lam, Q(1), 1, False)
    assert global_min["energy"] == Q(740330, 599781)
    report["released_global_sample"] = global_min

    anchor_torques = [energy_jet(fixed, (0, 0, 0, 1, 1), direction((0, i, 1)))[1]
                      for i in (3, 4)]
    assert anchor_torques == [Q(336, 625), Q(-336, 625)]
    zero_energies = {}
    for label, common, anchors, wts in (
        ("both_comparison_terms_removed", I, fixed[3:], (1, 1, 2, 0, 0)),
        ("only_first_comparison_term", anchor, fixed[3:], (1, 1, 2, 1, 0)),
        ("only_second_comparison_term", qconj(anchor), fixed[3:], (1, 1, 2, 0, 1)),
        ("coincident_anchors", anchor, (anchor, anchor), (1, 1, 2, 1, 1)),
        ("first_comparison_path_free", qconj(anchor), (qconj(anchor),)*2, (1, 1, 2, 1, 1)),
        ("second_comparison_path_free", anchor, (anchor,)*2, (1, 1, 2, 1, 1)),
        ("both_comparison_paths_free", I, (I, I), (1, 1, 2, 1, 1)),
    ):
        zero_energies[label] = energy_jet((common, common, common, *anchors), wts, direction())[0]
    assert all(value == 0 for value in zero_energies.values())
    report["boundary"] = {"zero_energy_trials": zero_energies,
                          "unweighted_anchor_axial_derivatives_on_fixed_branch": anchor_torques}

    print(json.dumps(report, indent=2, default=str, sort_keys=True))


if __name__ == "__main__":
    main()
