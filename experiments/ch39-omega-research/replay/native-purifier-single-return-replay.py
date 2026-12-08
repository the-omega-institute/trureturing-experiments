"""Certify a closed baseline for two guarded native letters on each arm."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from mpmath import iv


source = run_path(str(Path(__file__).with_name('native-purifier-continuous-phase-replay.py')))
sympy = source['sympy']
cayley = source['cayley']
trace = source['trace']
diagonal = source['diagonal']
identity = source['identity']
edges = source['edges']
center = tuple(map(iv.mpf, (
    '-0.905710917114', '-0.426801376340', '-0.049715990561',
    '-0.047304828233', '0.162129517473', '-0.480633190781',
    '1.160654167529', '0.140874249783', '0.175512409449',
)))
free = (0, 1, 2, 3, 4, 6, 7)
marked_axes = (2, 1, 0)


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
    values.append(trace(diagonal * prefix) - iv.mpf('0.5'))
    jacobian.append([trace(diagonal * derivative) for derivative in derivatives])
    return iv.matrix(values), iv.matrix(jacobian)


values, jacobian_at_center = equations(center)
candidate = sympy.Matrix([[float(jacobian_at_center[i, j].mid) for j in range(7)] for i in range(7)]).inv()
preconditioner = iv.matrix([[iv.mpf(f'{float(candidate[i, j]):.11f}') for j in range(7)] for i in range(7)])
radius = iv.mpf('0.00003')
box = [x + iv.mpf([-radius.b, radius.b]) if index in free else x for index, x in enumerate(center)]
_, jacobian_box = equations(box)
error = iv.eye(7) - preconditioner * jacobian_box
move = preconditioner * values
lipschitz = max(sum(abs(error[i, j]).b for j in range(7)) for i in range(7))
displacement = max(abs(move[i]).b for i in range(7))
assert lipschitz < iv.mpf('0.4'), lipschitz
assert displacement + lipschitz * radius < radius, displacement
print('PASS. Seven guard equations, including the closed baseline, hold exactly in the stated box.')
print('Contraction bound:', lipschitz, 'center displacement bound:', displacement)

fiber_bound = Fraction(53, 100)
forward_speed = Fraction(29, 20)
assert 1 + 3 * fiber_bound ** 2 < forward_speed ** 2
assert 1 + fiber_bound ** 2 + (1 + fiber_bound ** 2) ** 2 / 2 < forward_speed ** 2
assert Fraction(5, 3) < Fraction(13, 10) ** 2
assert forward_speed + Fraction(1, 2) + Fraction(2, 3) * Fraction(13, 10) == Fraction(169, 60) < 3
print('PASS. Both clock speeds fit the original total laboratory duration.')
