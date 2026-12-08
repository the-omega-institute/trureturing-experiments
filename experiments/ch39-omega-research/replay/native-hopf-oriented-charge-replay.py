"""Verify the guarded conjugation and the two-sector phase representation."""

from pathlib import Path
from runpy import run_path

import sympy as sp


proof = run_path(str(Path(__file__).with_name('native-quotient-landau-spin-flip-replay.py')))
stationary = proof['expected']
theta = sp.Symbol('theta', real=True)
phase = sp.Symbol('phase', nonzero=True)
identity = sp.eye(2)
fiber_axis = sp.kronecker_product(identity, proof['axes'][0])
rotation = sp.cos(theta) * sp.eye(4) - sp.I * sp.sin(theta) * fiber_axis
assert stationary * fiber_axis * stationary == -fiber_axis
assert stationary * rotation * stationary == rotation.subs(theta, -theta)

orientation_phase = sp.diag(phase, 1 / phase)
exchange = sp.Matrix([[0, 1], [1, 0]])
assert exchange * orientation_phase * exchange == orientation_phase.inv()
transport = sp.kronecker_product(stationary, exchange)
assert transport**2 == sp.eye(8)
charged_rotation = sp.kronecker_product(rotation, orientation_phase)
inverse = sp.kronecker_product(rotation.subs(theta, -theta), orientation_phase.inv())
assert transport * charged_rotation * transport == inverse
print('PASS. The guarded stabilizer conjugates the geometric fiber rotation to its inverse.')
print('The two-sector marked implementation preserves the conjugation identity exactly.')
