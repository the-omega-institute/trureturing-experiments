"""Use transverse inert-prime intersections to detect mixed-symbol ramification."""

from pathlib import Path
from runpy import run_path

from flint import fmpz, fmpz_mpoly_ctx, nmod_poly


ROOT = Path(__file__).resolve().parent
COMPONENTS = run_path(str(ROOT / "waist-three-six-projective-fibre-bound.py"))

# Coefficients in the order 1, a, b, ab.
GRAPHS = (
    (0, -1, 1, 0),   # b - a
    (0, 1, 1, 0),    # b + a
    (1, 0, 0, -1),   # 1 - ab
    (1, 0, 0, 1),    # 1 + ab
    (1, -1, -1, -1), # 1 - a - b - ab
    (1, 1, -1, 1),   # 1 + a - b + ab
    (1, -1, 1, 1),   # 1 - a + b + ab
    (1, 1, 1, -1),   # 1 + a + b - ab
)


def value(graph, a, b):
    c, x, y, xy = graph
    return (c+x*a)+(y+xy*a)*b


def witness(graph, others, rows):
    c, x, y, xy = graph
    for prime in range(3, 500, 4):
        if not fmpz(prime).is_prime():
            continue
        coefficients = [nmod_poly(row, prime) for row in rows]
        derivatives = [row.derivative() for row in coefficients]
        for a in range(prime):
            derivative_b = (y+xy*a) % prime
            if not derivative_b:
                continue
            b = -(c+x*a)*pow(derivative_b,-1,prime) % prime
            if a in (0, 1, prime-1) or b in (0, 1, prime-1):
                continue
            if any(value(other,a,b) % prime == 0 for other in others):
                continue
            fibre = nmod_poly([row(a) for row in coefficients],prime)
            if fibre(b):
                continue
            a_derivative = nmod_poly([row(a) for row in derivatives],prime)
            derivative_a = x+xy*b
            determinant = int(a_derivative(b))*derivative_b-int(fibre.derivative()(b))*derivative_a
            if determinant % prime:
                return prime, a, b, determinant % prime
    raise ArithmeticError(f"No transverse witness for graph {graph}")


def verify():
    ring = fmpz_mpoly_ctx.get(("a", "b"), "lex")
    a, b = ring.gens()
    r, s, t, u, v, w, x, y = (value(graph, a, b) for graph in GRAPHS)
    ca, cb, sa, sb = 1-a*a, 1-b*b, 2*a, 2*b
    da, db = 1+a*a, 1+b*b
    assert ca*db-cb*da == 2*r*s
    assert ca*db+cb*da == 2*t*u
    assert sa*db-sb*da == -2*r*t
    assert sa*db+sb*da == 2*s*u
    assert ca*db-sb*da == v*w
    assert ca*db+sb*da == x*y
    assert sa*db-cb*da == -v*x
    assert sa*db+cb*da == w*y
    for index, middle, rows in COMPONENTS["select_components"]():
        for position, graph in enumerate(GRAPHS,1):
            others = [entry for entry in GRAPHS if entry != graph]
            prime, a, b, determinant = witness(graph,others,rows)
            print(f"Target {index}, middle {middle:+d}, graph {position}: "
                  f"p={prime}, a={a}, b={b}, det={determinant}.", flush=True)


if __name__ == "__main__":
    verify()
