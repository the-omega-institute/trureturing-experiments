"""Show that all exact optimizers come from the same rank-three density."""

from pathlib import Path
from runpy import run_path

import sympy as sp


proof = run_path(str(Path(__file__).with_name('native-quotient-exact-optimum-replay.py')))
adjugate = proof['adjugate']
reduce_radical = proof['reduce_radical']
normals = proof['constraint_normals']
directions = normals.T.nullspace()
assert len(directions) == 2

# Equality in the canonical dual forces every selected score equality
# and the vanishing trace of adj(G*) against G'. Since both are PSD,
# G' annihilates adj(G*), so any difference H satisfies H adj(G*) = 0.
entries = []
for direction in directions:
    difference = sum((coefficient * operator for coefficient, operator in
                      zip(direction, proof['operators'])), sp.zeros(4))
    difference = difference.applyfunc(proof['reduce_quotient'])
    leading_entry = (difference * adjugate)[0, 0]
    entries.append([reduce_radical(part) for part in leading_entry.as_real_imag()])

minor = reduce_radical(sp.Matrix(entries).det())
assert proof['interval'](minor)[1] < 0

# A nonzero minor forces H = 0. Every optimizer reaches a surviving
# algebraic leaf, whose certified map preserves rank in both directions.
print('PASS. Each optimal reference is a certified image of the rank-three density.')
print('The minimum spectator dimension for an exactly optimal pure preparation is three.')
