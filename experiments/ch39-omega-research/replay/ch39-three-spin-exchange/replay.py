"""Exact three-spin exchange-control calculation and spectator comparison."""

import json
from itertools import product

import sympy as sp


I2, I8 = sp.eye(2), sp.eye(8)
SX = sp.Matrix([[0, 1], [1, 0]])
SY = sp.Matrix([[0, -sp.I], [sp.I, 0]])
SZ = sp.diag(1, -1)
PAULIS = (SX, SY, SZ)
KET = tuple(I8[:, index] for index in range(8))
KET_ZERO, KET_ONE = I2[:, 0], I2[:, 1]
PLUS = (KET_ZERO + KET_ONE) / sp.sqrt(2)
MINUS = (KET_ZERO - KET_ONE) / sp.sqrt(2)


def equal(actual, expected):
    difference = actual - expected
    if isinstance(difference, sp.MatrixBase):
        assert difference.applyfunc(sp.expand) == sp.zeros(*difference.shape), difference
    else:
        assert sp.expand(difference) == 0, difference


def site_swap(first, second):
    column_targets = []
    for bits in product((0, 1), repeat=3):
        target = list(bits)
        target[first], target[second] = target[second], target[first]
        column_targets.append(KET[4 * target[0] + 2 * target[1] + target[2]])
    return sp.Matrix.hstack(*column_targets)


def quaternion_product(left, right):
    lv, rv = sp.Matrix(left[1:]), sp.Matrix(right[1:])
    vector = left[0] * rv + right[0] * lv + lv.cross(rv)
    return (left[0] * right[0] - lv.dot(rv), *vector)


def quaternion_conjugate(point):
    return (point[0], *(-component for component in point[1:]))


def quaternion_operator(point, support, axes):
    return point[0] * support - sp.I * sum(
        (value * axis for value, axis in zip(point[1:], axes)), sp.zeros(*support.shape)
    )


def t8(operator):
    return sp.expand(sp.trace(operator) / 8)


def norm_squared(ket):
    return sp.expand((ket.H * ket)[0])


def port_probabilities(left, right, probe):
    # Direct 16-dimensional state evolution and projective control measurement.
    state = sp.diag(left, right) * sp.kronecker_product(PLUS, probe)
    return tuple(norm_squared(sp.kronecker_product(port.H, I8) * state) for port in (PLUS, MINUS))


def exact_matrix(matrix):
    return [[str(entry) for entry in row] for row in matrix.tolist()]


def main():
    s12, s23, s13 = site_swap(0, 1), site_swap(1, 2), site_swap(0, 2)
    p = (s12 + s23 + s13) / 3
    q = I8 - p
    dicke = sp.Matrix.hstack(KET[0], (KET[1] + KET[2] + KET[4]) / sp.sqrt(3),
                            (KET[3] + KET[5] + KET[6]) / sp.sqrt(3), KET[7])
    equal(dicke.H * dicke, sp.eye(4))
    equal(p, dicke * dicke.H)
    assert (p.rank(), q.rank()) == (4, 4)

    x_axis = (s23 - s13) / sp.sqrt(3)
    z_axis = s12 - p
    y_axis = -sp.I * z_axis * x_axis
    axes = (x_axis, y_axis, z_axis)
    for index, axis in enumerate(axes):
        next_axis, last_axis = axes[(index + 1) % 3], axes[(index + 2) % 3]
        equal(axis.H, axis)
        equal(axis * p, sp.zeros(8))
        equal(axis**2, q)
        equal(axis * next_axis, sp.I * last_axis)
        equal(next_axis * axis, -sp.I * last_axis)

    b12, b23, b13 = (2 * swap - I8 for swap in (s12, s23, s13))
    for bond, local_axes in zip((b12, b23, b13), ((0, 1), (1, 2), (0, 2))):
        pauli_bond = sum((sp.kronecker_product(*(
            sigma if site in local_axes else I2 for site in range(3)
        )) for sigma in PAULIS), sp.zeros(8))
        equal(bond, pauli_bond)
    exchange_x = (b23 - b13) / (2 * sp.sqrt(3))
    exchange_z = (2 * b12 - b23 - b13) / 6
    equal(exchange_x, x_axis)
    equal(exchange_z, z_axis)

    def pulse(axis, area):
        # Exact exponential because the generator vanishes on P and squares to Q.
        return p + sp.cos(area) * q - sp.I * sp.sin(area) * axis

    def rho(point):
        return quaternion_operator(point, I2, PAULIS)

    def gate(point):
        return p + quaternion_operator(point, q, axes)

    one, axis_i, axis_j, axis_k = (tuple(row) for row in sp.eye(4).tolist())
    minus_one = tuple(-component for component in one)
    points = (one, minus_one, axis_i, axis_j, axis_k)
    names = ("1", "-1", "i", "j", "k")
    quarter_z = pulse(exchange_z, sp.pi / 4)
    equal(quarter_z * exchange_x * quarter_z.H, y_axis)
    gates = (I8, pulse(exchange_z, sp.pi), pulse(exchange_x, sp.pi / 2),
             quarter_z * pulse(exchange_x, sp.pi / 2) * quarter_z.H,
             pulse(exchange_z, sp.pi / 2))
    for point, implemented_gate in zip(points, gates):
        equal(implemented_gate, gate(point))
    identity, antipode, gi, gj, gk = gates
    equal(gi * gj, gk)
    equal(gj * gi, gate(tuple(-component for component in axis_k)))
    equal(gi * identity.H * gj, gk)

    u, x, y, z = (sp.symbols(f"{name}0:4", real=True) for name in "uxyz")
    rotation = sp.kronecker_product(rho(u), rho(u), rho(u))
    equal(rotation * gate(x), gate(x) * rotation)
    equal(gate(x) * gate(y), gate(quaternion_product(x, y)))
    equal(gate(y).H, gate(quaternion_conjugate(y)))
    equal(gate(x) * gate(y).H * gate(z),
          gate(quaternion_product(quaternion_product(x, quaternion_conjugate(y)), z)))

    singlet_zero = (KET[2] - KET[4]) / sp.sqrt(2)
    singlet_one = (KET[3] - KET[5]) / sp.sqrt(2)
    v = sp.Matrix.hstack(x_axis * singlet_zero, singlet_zero,
                         x_axis * singlet_one, singlet_one)
    equal(v.H * v, sp.eye(4))
    equal(v * v.H, q)
    for axis, sigma in zip(axes, PAULIS):
        equal(axis * v, v * sp.kronecker_product(I2, sigma))
    u_squared = sp.Matrix(u).dot(sp.Matrix(u))
    equal(rotation * v, u_squared * v * sp.kronecker_product(rho(u), I2))

    def phi(point):
        return v * sp.Matrix(list(rho(point) * (sp.I * SY))) / sp.sqrt(2)

    equal(rotation * phi(y), u_squared * phi(quaternion_product(u, y)))
    equal(gate(x) * phi(y), phi(quaternion_product(y, quaternion_conjugate(x))))
    dot = sp.Matrix(x).dot(sp.Matrix(y))
    equal((phi(x).H * phi(y))[0], dot)

    relative = gate(x).H * gate(y)
    equal((relative + relative.H) / 2, p + dot * q)
    equal(t8(relative), (1 + dot) / 2)
    equal(2 * t8(p * relative), 1)
    equal(2 * t8(q * relative), dot)
    equal(t8((p - q) * relative), (1 - dot) / 2)
    equal(antipode, p - q)
    equal(antipode, (b12 + b23 + b13) / 3)

    point_span = (p, q, *(-sp.I * axis for axis in axes))
    equal(sp.Matrix([[t8(a.H * b) for b in point_span] for a in point_span]), sp.eye(5) / 2)
    coeffs = sp.symbols("a b0:4")
    candidate = sum((coefficient * basis for coefficient, basis in zip(coeffs, point_span)), sp.zeros(8))
    equal(t8(gate(x).H * candidate), (coeffs[0] + sp.Matrix(x).dot(sp.Matrix(coeffs[1:]))) / 2)
    equal(t8(gate(x).H * (sp.I * I8)), sp.I * (1 + x[0]) / 2)
    equal(t8((sp.I * I8).H * (sp.I * I8)), 1)
    doubled_profile = (t8(gate(x).H * I8), t8(gate(x).H * -I8))
    equal(sum(doubled_profile) / 2, 0)
    local_z = sp.kronecker_product(SZ, I2, I2)
    cross_sector = norm_squared(q * local_z * dicke[:, 1])
    equal(cross_sector, sp.Rational(8, 9))
    # Single-site products generate the central imaginary unit over R.
    equal(sp.kronecker_product(SX, I2, I2) * sp.kronecker_product(SY, I2, I2) * local_z,
          sp.I * I8)

    gram = sp.Matrix([[t8(left.H * right) for right in gates] for left in gates])
    features = sp.Matrix([(1, *point) for point in points]) / sp.sqrt(2)
    equal(gram, features * features.T)
    equal(gram.det(), sp.Rational(1, 8))

    probe = KET[0] / 2 + sp.sqrt(3) * KET[1] / 2
    equal(norm_squared(probe), 1)
    weight = norm_squared(p * probe)
    equal(weight, sp.Rational(1, 2))
    norm_sum = sp.Matrix(x).dot(sp.Matrix(x)) + sp.Matrix(y).dot(sp.Matrix(y))
    for sign in (1, -1):
        port_map = (gate(x) + sign * gate(y)) / 2
        equal(port_map.H * port_map, ((2 + 2 * sign) * p + (norm_sum + 2 * sign * dot) * q) / 4)
    plus_ports = sp.Matrix([[port_probabilities(a, b, probe)[0] for b in gates] for a in gates])
    equal(2 * plus_ports - sp.ones(5), gram)
    order_ports = [port_probabilities(gk, arm, probe) for arm in (gi * gj, gj * gi)]
    assert order_ports == [(1, 0), (sp.Rational(1, 2), sp.Rational(1, 2))]
    phase_flip_ports = port_probabilities(gk, -gi * gj, probe)
    assert phase_flip_ports == (0, 1)
    input_calibration = (dicke[:, 0], probe, singlet_zero)
    calibration_weights = [norm_squared(p * state) for state in input_calibration]
    antipodal_ports = [port_probabilities(identity, antipode, state) for state in input_calibration]
    assert calibration_weights == [1, sp.Rational(1, 2), 0]
    assert [ports[0] for ports in antipodal_ports] == calibration_weights

    # For the Book's Hopf convention, right multiplication by i is phase on |+>.
    ray_overlap = (PLUS.H * rho(x).H * rho(y) * PLUS)[0]
    fibre_axis = sp.Matrix(quaternion_product(x, axis_i)).dot(sp.Matrix(y))
    equal(ray_overlap, dot - sp.I * fibre_axis)
    ray_pairs = [(one, point) for point in (minus_one, axis_i, axis_j)]
    ray_weights = [norm_squared(PLUS.H * rho(a).H * rho(b) * PLUS) for a, b in ray_pairs]
    assert ray_weights == [1, 1, 0]

    # Spectator comparison uses the same P but imposes a restriction on all inputs.
    spectator_1 = sp.kronecker_product(sp.eye(4), KET_ONE * KET_ONE.H)
    witness_out = gi * singlet_zero
    equal(witness_out, -sp.I * (2 * KET[1] - KET[2] - KET[4]) / sp.sqrt(6))
    spectator_probs = [norm_squared(spectator_1 * state) for state in (singlet_zero, witness_out)]
    assert spectator_probs == [0, sp.Rational(2, 3)]
    spectator_paulis = [sp.kronecker_product(sp.eye(4), sigma) for sigma in PAULIS]
    spectator_constraints = sp.Matrix.hstack(*(
        sp.Matrix([entry for sigma in spectator_paulis for entry in (basis * sigma - sigma * basis)])
        for basis in point_span
    ))
    spectator_local_dimension = 5 - spectator_constraints.rank()
    assert spectator_local_dimension == 2
    for sigma in spectator_paulis:
        equal(s12 * sigma, sigma * s12)

    print(json.dumps({
        "sympy_version": sp.__version__,
        "point_order": names,
        "sector_ranks": [p.rank(), q.rank()],
        "commutant_complex_dimension": len(point_span),
        "twice_gram": [[int(value) for value in row] for row in (2 * gram).tolist()],
        "gram_determinant": str(gram.det()),
        "calibrated_control_plus_ports": exact_matrix(plus_ports),
        "probe_symmetric_weight": str(weight),
        "probe_calibration_against_antipode": [
            {"probe": name, "P_weight": str(p_weight), "control_X_mean": str(2 * ports[0] - 1),
             "plus_port": str(ports[0])}
            for name, p_weight, ports in zip(("000", "balanced_product", "12_singlet_times_0"),
                                             calibration_weights, antipodal_ports)
        ],
        "order_reference": {"reference": "g(k)", "comparison_arms": ["g(i)g(j)", "g(j)g(i)"],
                            "control_X_means": [str(2 * ports[0] - 1) for ports in order_ports],
                            "plus_ports": [str(ports[0]) for ports in order_ports],
                            "matched_arm_pi_phase_flip_plus_port": str(phase_flip_ports[0])},
        "W_antipodal_witness": {"whole_trace": str(t8(antipode)), "sector_traces":
                                [str(2 * t8(p * antipode)), str(2 * t8(q * antipode))],
                                "signed_trace": str(t8((p - q) * antipode))},
        "closure_complex_probe_of_iI_at_identity": str(t8(sp.I * I8)),
        "closure_real_probe_of_iI_at_identity": str(sp.re(t8(sp.I * I8))),
        "closure_doubled_antisymmetric_identity_probe": {
            "center": [str(entry.subs(x[0], 1)) for entry in doubled_profile],
            "average": str(sum(doubled_profile) / 2),
        },
        "local_Z_on_Dicke_1_Q_weight": str(cross_sector),
        "Hopf_ray_Born_weights_from_1_to_minus1_i_j": [str(value) for value in ray_weights],
        "spectator_probe_12_singlet_times_0": {"point_gate": "g(i)",
                                             "site_3_one_probability_before_after": list(map(str, spectator_probs)),
                                             "spectator_local_commutant_complex_dimension": spectator_local_dimension},
    }, indent=2))


if __name__ == "__main__":
    main()
