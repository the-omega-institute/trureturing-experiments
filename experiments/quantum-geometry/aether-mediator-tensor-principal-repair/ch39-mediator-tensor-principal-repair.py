from fractions import Fraction as Q


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def check_flat_identity():
    k = (Q(1, 3), Q(2, 5), Q(-1, 2))
    field = (Q(2, 7), Q(1, 4), Q(3, 8))
    exterior = sum((k[i] * field[j] - k[j] * field[i])**2
                   for i in range(3) for j in range(i + 1, 3))
    divergence = dot(k, field)
    assert exterior + divergence**2 == dot(k, k) * dot(field, field)


def check_principal_metric_variation():
    k = (Q(1), Q(2), Q(2))
    first = (Q(2), Q(-1), Q(0))
    second = (Q(2, 3), Q(4, 3), Q(-5, 3))
    x = (Q(2, 5), Q(3, 7), Q(-4, 11))
    assert dot(k, first) == dot(k, second) == dot(first, second) == 0
    assert dot(first, first) == dot(second, second)
    assert dot(k, x) != 0
    polarizations = (
        [[first[i] * first[j] - second[i] * second[j] for j in range(3)] for i in range(3)],
        [[first[i] * second[j] + second[i] * first[j] for j in range(3)] for i in range(3)],
    )
    for tensor in polarizations:
        assert sum(tensor[i][i] for i in range(3)) == 0
        assert all(dot(row, k) == 0 for row in tensor)
        # Suppress the common factor i in the principal spatial symbol.
        rough = [
            [-sum(x[r] * (k[i] * tensor[j][r] + k[j] * tensor[i][r] - k[r] * tensor[i][j])
                  for r in range(3)) / 2 for j in range(3)]
            for i in range(3)
        ]
        assert any(value != 0 for row in rough for value in row)
        assert sum(rough[i][i] for i in range(3)) == 0
        assert all(rough[i][j] - rough[j][i] == 0 for i in range(3) for j in range(3))


if __name__ == "__main__":
    check_flat_identity()
    check_principal_metric_variation()
    print("Exact flat kinetic equivalence and two metric tensor principal polarizations verified.")
