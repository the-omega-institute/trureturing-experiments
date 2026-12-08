"""Certify the real baselines for a continuous relative phase in four guarded steps."""

from itertools import permutations
from pathlib import Path
from runpy import run_path

from mpmath import iv


source = run_path(str(Path(__file__).with_name('native-purifier-four-loop-cover-replay.py')))
sympy = source['sympy']
spin = source['spin']
enclose = source['enclose']
adjoint = source['adjoint']
trace = source['trace']
factor = source['factor']
identity = iv.eye(3)

# Address 7 has exactly one changed sign, in the first right coordinate.
gate = sympy.kronecker_product(spin((-1, -1, -1)), spin((1, -1, -1)).conjugate())
gate_box = iv.matrix([[enclose(gate[i, j]) for j in range(4)] for i in range(4)])
overlap = adjoint(factor) * gate_box * factor
normal = adjoint(overlap) * overlap


def determinant3(matrix):
    return sum((-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
               * matrix[0, p[0]] * matrix[1, p[1]] * matrix[2, p[2]] for p in permutations(range(3)))


def interval_from_bounds(bounds):
    return iv.mpf([iv.mpf(bounds[0]).a, iv.mpf(bounds[1]).b])


spectrum_bounds = (('0.56163713', '0.56163718'), ('0.23321668', '0.23321674'),
                   ('0.02197769', '0.02197777'))
spectrum = [interval_from_bounds(bounds) for bounds in spectrum_bounds]
assert all(high.a > low.b for high, low in zip(spectrum, spectrum[1:]))
for lower, upper in spectrum_bounds:
    left = determinant3(normal - iv.mpf(lower) ** 2 * identity).real
    right = determinant3(normal - iv.mpf(upper) ** 2 * identity).real
    assert (left * right).b < 0

diagonal = iv.diag(spectrum)
center = tuple(map(iv.mpf, (
    '-0.98424172337', '-0.20533895128', '0.27098397532',
    '0.96927211997', '-0.33055173181', '0.18179641143',
    '-0.77757263477', '-0.39877943025', '0.22522542901',
)))
free = (0, 2, 3, 5, 7, 8)
marked_axes = (1, 2, 0)
edges = tuple(identity[:, index] for index in range(3))


def skew(v):
    x, y, z = v
    return iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def cayley(v):
    skew_v = skew(v)
    square = skew_v * skew_v
    denominator = 1 + sum(x ** 2 for x in v)
    prefactor = 2 / denominator
    rotation = identity + prefactor * (skew_v + square)
    partials = []
    for index in range(3):
        unit_skew = skew(edges[index])
        partials.append((-4 * v[index] / denominator ** 2) * (skew_v + square)
                        + prefactor * (unit_skew + unit_skew * skew_v + skew_v * unit_skew))
    return rotation, partials


def equations(coordinates):
    prefix = identity
    derivatives = [iv.zeros(3) for _ in free]
    values, jacobian = [], []
    for stage, axis in enumerate(marked_axes):
        rotation, partials = cayley(coordinates[3 * stage:3 * stage + 3])
        local = [partials[index % 3] if index // 3 == stage else iv.zeros(3) for index in free]
        p = prefix.T * edges[axis]
        weighted = rotation * diagonal
        values.extend((trace(diagonal * rotation) - iv.mpf('0.5'), (p.T * weighted * p)[0]))
        jacobian.append([trace(diagonal * derivative) for derivative in local])
        second_row = []
        for derivative, prefix_derivative in zip(local, derivatives):
            dp = prefix_derivative.T * edges[axis]
            second_row.append((dp.T * weighted * p + p.T * derivative * diagonal * p + p.T * weighted * dp)[0])
        jacobian.append(second_row)
        derivatives = [derivative * rotation + prefix * change for derivative, change in zip(derivatives, local)]
        prefix = prefix * rotation
    return iv.matrix(values), iv.matrix(jacobian)


# A decimal inverse is merely a candidate preconditioner. Both the inverse residual
# and the displacement of this fixed map are bounded by outward interval arithmetic.
values, jacobian_at_center = equations(center)
candidate = sympy.Matrix([[float(jacobian_at_center[i, j].mid) for j in range(6)] for i in range(6)]).inv()
preconditioner = iv.matrix([[iv.mpf(f'{float(candidate[i, j]):.10f}') for j in range(6)] for i in range(6)])
radius = iv.mpf('0.00001')
box = [x + iv.mpf([-radius.b, radius.b]) if index in free else x for index, x in enumerate(center)]
_, jacobian_box = equations(box)
identity_error = iv.eye(6) - preconditioner * jacobian_box
lipschitz = max(sum(abs(identity_error[i, j]).b for j in range(6)) for i in range(6))
delta = preconditioner * values
displacement = max(abs(delta[i]).b for i in range(6))
assert lipschitz < iv.mpf('0.02')
assert displacement + lipschitz * radius < radius
print('PASS. The address-7 singular-value intervals and a unique six-variable baseline are certified.')
print('Contraction bound:', lipschitz, 'center displacement bound:', displacement)
