"""Exact second-jet and Gram witness for periodic STF momentum."""
from fractions import Fraction as Q


def diagonal_stf(i):
    return tuple(Q(int(i == j)) - Q(1, 3) for j in range(3))


def difference(a, b):
    return tuple(x-y for x, y in zip(a, b))


def main():
    # A cosine minus one has only a -1 pure second derivative at zero.
    # sin(x)sin(y) and sin(x)sin(z) have mixed derivative +1.
    d1, d2, d3 = (diagonal_stf(i) for i in range(3))
    jet_terms = (
        (1, 1, -2, d2),
        (2, 2, -Q(5, 4), d3),
        (0, 1, -Q(15, 8), difference(d1, d2)),
        (0, 2, Q(15, 8), difference(d1, d3)),
    )
    hess = [[[Q(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for i, j, coefficient, diagonal in jet_terms:
        assert sum(diagonal) == 0
        for row, value in enumerate(diagonal):
            hess[row][i][j] += coefficient*value
            if i != j:
                hess[row][j][i] += coefficient*value

    db = [[-3*hess[i][i][j] for j in range(3)] for i in range(3)]
    assert db == [[0,Q(45,8),-Q(45,8)],[-Q(45,8),4,0],[Q(45,8),0,Q(5,2)]]
    g = [[Q(int(i == j),16)-(db[i][j]+db[j][i])/144 for j in range(3)]
         for i in range(3)]
    s = [[(db[i][j]-db[j][i])/36 for j in range(3)] for i in range(3)]
    lengths = (Q(1,4),Q(1,12),Q(1,6))
    assert g == [[lengths[i]**2 if i == j else 0 for j in range(3)] for i in range(3)]
    assert s == [[0,Q(5,16),-Q(5,16)],[-Q(5,16),0,0],[Q(5,16),0,0]]
    assert sum(s[i][j]**2 for i in range(3) for j in range(i+1,3)) == Q(25,128)
    assert Q(25,128) < 4*max(length**2 for length in lengths)
    for i in range(3):
        for j in range(i+1,3):
            assert abs(s[i][j]) < lengths[i]+lengths[j]

    v = (Q(0), Q(3,5), -Q(4,5))
    assert sum(x*x for x in v) == 1 and v[0] == 0
    skew_entry = abs(sum(s[0][i]*v[i] for i in range(3)))
    v_gram = sum(v[i]*g[i][j]*v[j] for i in range(3) for j in range(3))
    assert v_gram <= Q(1,36)
    assert skew_entry == Q(7,16) > Q(5,12) == lengths[0]+lengths[2]
    print("positive distinct Gram spectrum, all strict eigenplane checks, "
          "and rotated-plane obstruction verified exactly")


if __name__ == "__main__":
    main()
