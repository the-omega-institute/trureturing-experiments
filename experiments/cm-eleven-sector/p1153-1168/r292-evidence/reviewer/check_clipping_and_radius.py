"""Read-only independent review of the owner's exact cone and radius code."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import itertools
import json
import random

B = Path(__file__).parent
source = B.parent/'concave-tent.py'
spec = importlib.util.spec_from_file_location('owner_concave', source)
owner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(owner)
checks = 0


def check(value):
    global checks
    assert value
    checks += 1


def independent_feasibility(rows):
    """Enumerate every constraint intersection, independent of clipping."""
    lines = [(F(1), F(0), F(0)), (F(0), F(1), F(0)),
             (F(-1), F(-1), F(1))]
    lines += [(F(a-c), F(b-c), F(c)) for a, b, c in rows]
    candidates = set()
    for a, b in itertools.combinations(lines, 2):
        det = a[0]*b[1]-a[1]*b[0]
        if det:
            x = (a[1]*b[2]-a[2]*b[1])/det
            y = (a[2]*b[0]-a[0]*b[2])/det
            if all(p*x+q*y+r >= 0 for p, q, r in lines):
                candidates.add((x, y))
    return bool(candidates and any(x > 0 for x, y in candidates)
                and any(y > 0 for x, y in candidates))


vectors = list(itertools.product([-1, 0, 1], repeat=3))
exhaustive_systems = 0
for length in range(3):
    for rows in itertools.combinations_with_replacement(vectors, length):
        answer = owner.feasible(rows)
        check(answer['admitted'] == independent_feasibility(rows))
        if answer['admitted']:
            a, b, g = map(F, answer['weights'])
            check(a > 0 and b > 0 and g >= 0 and a+b+g == 1)
            check(all(aa*a+bb*b+cc*g >= 0 for aa, bb, cc in rows))
        exhaustive_systems += 1


def mv(matrix, vector):
    return [sum(x*y for x, y in zip(row, vector)) for row in matrix]


# Use unit P only within this imported module/process; the source stays intact.
owner.P = 1
rng = random.Random(29217)
monotonic_families = radius_cases = witness_rows = 0
for case in range(100):
    n = rng.randrange(3, 9)
    v = sorted(rng.sample(range(1, 40), n))
    matrix = [[rng.randrange(5) for _ in range(n)] for _ in range(n)]
    matrix = [[matrix[min(i, j)][max(i, j)] for j in range(n)] for i in range(n)]
    block = dict(weights=v, fourth_rows=mv(matrix, [1]*n),
                 weighted_row_numerators=list(map(str, mv(matrix, v))),
                 residue_rows=[rng.randrange(6) for _ in range(n)])
    already_admitted = False
    for radius in range(9):
        rows = list(owner.row_data(block, radius))
        answer = owner.feasible(rows)
        check(answer['admitted'] == independent_feasibility(rows))
        check(not already_admitted or answer['admitted'])
        if any(2*radius*radius-h < 0 for h in block['residue_rows']):
            check(not answer['admitted'])
        if answer['admitted']:
            checked = owner.audit(block, radius, answer)
            check(checked['rows'] == n)
            # Independently evaluate the actual M*w, not its moment bound.
            a, b, g = map(F, answer['weights'])
            m, q = min(v), max(v)
            w = [a*(x-m)+b*(q-x)+2*g*min(x-m, q-x) for x in v]
            actual = mv(matrix, w)
            for i in range(n):
                d = 2*radius*radius-block['residue_rows'][i]
                check(w[i] > 0 and d >= 0 and d*d*w[i] >= 2*actual[i])
                witness_rows += 1
            already_admitted = True
        radius_cases += 1
    check(already_admitted)
    monotonic_families += 1

result = dict(status='pass', assertions=checks,
              exhaustive_small_halfplane_systems=exhaustive_systems,
              monotonic_radius_families=monotonic_families,
              radius_cases=radius_cases, actual_matrix_witness_rows=witness_rows,
              source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
              Lean_verified=False, new_native_CM_kernels=0)
(B/'clipping_and_radius_review.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
