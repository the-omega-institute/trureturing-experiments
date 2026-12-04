"""Certify geometric irreducibility of the Kummer model using four parity blocks."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import product
from math import gcd
from pathlib import Path
from random import Random
from runpy import run_path

from flint import fmpz_mat, nmod_mat


HERE = Path(__file__).resolve().parent
COVER = run_path(str(HERE / 'waist-three-six-cover-hensel.py'))
COMPONENTS = run_path(str(HERE / 'waist-three-six-projective-fibre-bound.py'))
PRIME = 1_000_003


def closed_form_block(polynomial, character):
    dx, dy = tuple(polynomial.degrees())
    character_x, character_y = character
    terms = [(a,b,int(value)) for (a,b),value in polynomial.to_dict().items()]
    assert all(a % 2 == b % 2 == 0 for a,b,_ in terms)
    rows = defaultdict(dict)
    columns = 0
    for i in range(1-character_x, dx, 2):
        for j in range(character_y, dy+1, 2):
            for a,b,value in terms:
                if j != b:
                    rows[i+a,j+b-1][columns] = value*(j-b)
            columns += 1
    for i in range(character_x, dx+1, 2):
        for j in range(1-character_y, dy, 2):
            for a,b,value in terms:
                if a != i:
                    rows[i+a-1,j+b][columns] = value*(a-i)
            columns += 1
    return columns, [row for _,row in sorted(rows.items())]


def pivots(matrix):
    reduced, rank = matrix.rref()
    result = []
    for row in range(rank):
        start = result[-1]+1 if result else 0
        result.append(next(c for c in range(start,matrix.ncols()) if reduced[row,c]))
    return result


def minor_at_prime(rows, columns, expected_rank, seed):
    ordered = rows[:]
    if seed:
        Random(seed).shuffle(ordered)
    reduced = nmod_mat([[row.get(col,0) % PRIME for col in range(columns)] for row in ordered], PRIME)
    basis = pivots(reduced)
    row_indices = pivots(reduced.transpose())
    assert len(basis) == len(row_indices) == expected_rank
    minor = [[ordered[row].get(col,0) for col in basis] for row in row_indices]
    assert nmod_mat([[value % PRIME for value in row] for row in minor], PRIME).det()
    return minor


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--target', type=int)
    parser.add_argument('--sign', type=int)
    parser.add_argument('--character', nargs=2, type=int, choices=(0,1))
    parser.add_argument('--checkpoint-dir', type=Path)
    args = parser.parse_args()
    store = args.checkpoint_dir
    if store is not None:
        store.mkdir(parents=True, exist_ok=True)
    characters = [tuple(args.character)] if args.character else list(product((0,1), repeat=2))
    for target,middle,rows in COMPONENTS['select_components']():
        if (args.target and target != args.target) or (args.sign and middle != args.sign):
            continue
        polynomial = COVER['primitive'](COVER['model'](rows,1,1))
        for character in characters:
            columns, matrix = closed_form_block(polynomial, character)
            rank = columns - int(character == (0,0))
            possible = 0
            for seed in ((0,771) if store is not None else (0,)):
                minor = minor_at_prime(matrix, columns, rank, seed)
                print(target,middle,character,rank,seed,'rank verified modulo',PRIME,flush=True)
                if store is None:
                    continue
                name = store / f'{target}-{middle:+d}-{character[0]}{character[1]}-{seed}.hex'
                expected = int(nmod_mat([[value % PRIME for value in row] for row in minor], PRIME).det())
                if name.is_file():
                    determinant = int(name.read_text(),16)
                else:
                    determinant = int(fmpz_mat(minor).det())
                    provisional = name.with_suffix('.partial')
                    provisional.write_text(hex(determinant)+'\n')
                    provisional.replace(name)
                assert determinant % PRIME == expected
                possible = gcd(possible,determinant)
                print(target,middle,character,seed,'gcd bit length',possible.bit_length(),flush=True)
            if store is not None:
                name = store / f'{target}-{middle:+d}-{character[0]}{character[1]}-gcd.hex'
                name.write_text(hex(possible)+'\n')


if __name__ == '__main__':
    main()
