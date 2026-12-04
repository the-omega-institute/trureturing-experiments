"""Exhaust the signed residues for one fixed mirror-plane slot and three pairs."""

from collections import defaultdict
from itertools import product


def diagonal(row, modulus):
    squares = [entry**2 for entry in row]
    norm = sum(squares)
    # A primitive ternary norm has valuation 0 or 1. Cancel the 2 first.
    if norm % 2 == 0:
        assert norm % 4 == 2
        scale = pow(norm // 2, -1, modulus)
    else:
        scale = 2 * pow(norm, -1, modulus)
    return tuple(entry * scale % modulus for entry in squares)


def enumerate_solutions(modulus):
    residues = range(modulus)
    profiles = defaultdict(list)
    for row in product(residues, repeat=3):
        if any(entry % 2 for entry in row):
            profiles[diagonal(row, modulus)].append(row)

    # By permuting the two odd entries of x into positions 0 and 1, the
    # target below is always (0,0,4). Check all possible profile complements.
    target_profile = (0, 0, 4)
    compatible = {p for p in profiles if tuple((a-b) % modulus for a, b in
                  zip(target_profile, p)) in profiles}
    if modulus == 32:
        assert len(profiles) == 88 and compatible == {(0, 0, 2)}
        assert all(y[0] % 4 == y[1] % 4 == 0 and y[2] % 2 for y in profiles[(0, 0, 2)])
    else:
        assert compatible == {(0, 0, 2), (0, 8, 10), (8, 0, 10), (8, 8, 2)}

    inverse_seven = pow(7, -1, modulus)
    x_count = signed_solutions = 0
    witness = None
    for x in product(residues, repeat=3):
        if (3*sum(entry**2 for entry in x) - 2) % modulus:
            continue
        x_count += 1
        target = tuple(12*(1-entry**2)*inverse_seven % modulus for entry in x)
        assert sorted(target) == [0, 0, 4]
        for y_diag, y_rows in profiles.items():
            v_diag = tuple((a-b) % modulus for a, b in zip(target, y_diag))
            v_rows = profiles.get(v_diag)
            if v_rows is None:
                continue
            for y in y_rows:
                if sum(a*b for a, b in zip(x, y)) % modulus == 0:
                    signed_solutions += len(v_rows)
                    if witness is None:
                        witness = (x, y, v_rows[0])
    return x_count, sum(map(len, profiles.values())), signed_solutions, witness


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for modulus in (16, 32):
        count, primitive, solutions, witness = enumerate_solutions(modulus)
        assert primitive == modulus**3 - (modulus//2)**3
        print(f"mod {modulus}: {count} first rows, {primitive} primitive rows, "
              f"{solutions} signed triples")
        if modulus == 16:
            assert (count, solutions) == (384, 3145728)
            print(f"mod 16 witness (x,y,v): {witness}")
        else:
            assert (count, solutions) == (1536, 0)
