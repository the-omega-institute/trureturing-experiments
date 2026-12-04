"""Search for integral certificates of geometric irreducibility after reduction."""

from argparse import ArgumentParser
from collections import defaultdict
from math import gcd, prod
from pathlib import Path
from random import Random
from runpy import run_path

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, nmod_mat


ROOT = Path(__file__).resolve().parent
COMPONENTS = run_path(str(ROOT / "waist-three-six-projective-fibre-bound.py"))
DEGREE = 20
PRIME = 1_000_003
SMALL_PRIME_LIMIT = 530_000


def closed_form_matrix(coefficients):
    terms = [(a,b,value) for b,row in enumerate(coefficients)
             for a,value in enumerate(row) if value]
    rows = defaultdict(dict)
    columns = 0
    for i in range(DEGREE):
        for j in range(DEGREE+1):
            for a,b,value in terms:
                entry = value*(j-b)
                if entry:
                    rows[i+a,j+b-1][columns] = entry
            columns += 1
    for i in range(DEGREE+1):
        for j in range(DEGREE):
            for a,b,value in terms:
                entry = value*(a-i)
                if entry:
                    rows[i+a-1,j+b][columns] = entry
            columns += 1
    return [[row.get(column,0) for column in range(columns)]
            for _,row in sorted(rows.items())]


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    pivots = []
    for row in range(rank):
        start = 1+pivots[-1] if pivots else 0
        pivot = next(column for column in range(start,matrix.ncols()) if reduced[row,column])
        pivots.append(pivot)
    return pivots


def select_minor(rows):
    reduced = nmod_mat(rows, PRIME)
    selected_rows = pivot_columns(reduced.transpose())
    selected_columns = pivot_columns(reduced)
    assert len(selected_rows) == len(selected_columns) == 839
    return [[rows[i][j] for j in selected_columns] for i in selected_rows]


def strip_small_primes(value, primorial):
    value = abs(value)
    small_divisors = gcd(value, primorial)
    common = small_divisors
    while common > 1:
        value //= common
        common = gcd(value, small_divisors)
    return value


def local_residue(coefficients, prime):
    ring = fmpz_mod_poly_ctx(prime)
    for a in range(100):
        powers = [pow(a, i, prime) for i in range(DEGREE + 1)]
        fibre = ring([sum(c * power for c, power in zip(row, powers, strict=True))
                      for row in coefficients])
        if not fibre:
            continue
        for root, multiplicity in fibre.roots():
            if multiplicity == 1:
                assert fibre(root) == 0 and fibre.derivative()(root) != 0
                return a, int(root)
    raise ArithmeticError(f"No simple root in the searched fibres at {prime}")


def exact_determinant(matrix, checkpoint):
    expected = int(nmod_mat(matrix, PRIME).det())
    assert expected
    if checkpoint is not None and checkpoint.is_file():
        result = int(checkpoint.read_text(), 16)
        assert result % PRIME == expected
        return result
    result = int(fmpz_mat(matrix).det())
    assert result % PRIME == expected
    if checkpoint is not None:
        pending = checkpoint.with_suffix(".pending")
        pending.write_text(hex(result) + "\n")
        pending.replace(checkpoint)
    return result


def check(run_exact, selected_target, selected_sign, checkpoint_dir):
    primorial = None
    if run_exact:
        primorial = int(prod(fmpz(p) for p in range(2, SMALL_PRIME_LIMIT + 1) if fmpz(p).is_prime()))
    target_four = None
    for target, sign, coefficients in COMPONENTS["select_components"]():
        if (target, sign) == (4, -1):
            target_four = coefficients
        if (target, sign) == (4, 1):
            transformed = [[row[20-a]*(-1)**a for a in range(21)] for row in target_four]
            assert transformed == coefficients or transformed == [[-c for c in row] for row in coefficients]
            print("The two target-4 projective models are isomorphic by a -> -1/a.", flush=True)
        if ((selected_target and target != selected_target)
                or (selected_sign and sign != selected_sign)):
            continue
        rows = closed_form_matrix(coefficients)
        orders = (0, 771) if target == 4 else (771, 0)
        possible = 0
        for seed in orders:
            ordered = rows[:]
            if seed:
                Random(seed).shuffle(ordered)
            minor = select_minor(ordered)
            assert nmod_mat(minor, PRIME).det()
            if not run_exact or (target, sign) == (4, 1):
                print(target, sign, f"rank 839 at {PRIME}", flush=True)
                break
            checkpoint = (checkpoint_dir / f"{target}-{sign:+d}-{seed}.hex"
                          if checkpoint_dir is not None else None)
            exact = exact_determinant(minor, checkpoint)
            possible = strip_small_primes(exact, primorial) if not possible else gcd(possible, exact)
            print(target, sign, "checked minor from row order", seed,
                  "common large-prime cofactor bits", possible.bit_length(), flush=True)
            if possible == 1:
                break
        if not possible:
            continue
        factors = fmpz(possible).factor()
        assert prod(p**e for p, e in factors) == possible
        for prime, _ in factors:
            assert prime > SMALL_PRIME_LIMIT and prime.is_prime()
            point = local_residue(coefficients, prime)
            print(target, sign, prime, "simple residue", *point, flush=True)
        print(target, sign, "all exceptional primes verified", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rank-only", action="store_true")
    parser.add_argument("--target", type=int, choices=(4, 6))
    parser.add_argument("--sign", type=int, choices=(-1, 1))
    parser.add_argument("--checkpoint-dir", type=Path)
    args = parser.parse_args()
    if args.checkpoint_dir is not None:
        args.checkpoint_dir.mkdir(parents=True, exist_ok=True)
    check(not args.rank_only, args.target, args.sign, args.checkpoint_dir)
