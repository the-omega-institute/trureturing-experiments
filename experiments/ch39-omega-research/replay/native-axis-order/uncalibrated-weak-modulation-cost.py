"""A pair of partition laws with identical moments through degree nine.

The support indices below refer to the restricted-growth order of partitions(6).
Given the two supports, the normalized weights are uniquely determined by the
moment equations. With ten labeled trials per batch the pair gives a lower
bound on the cost of estimating a six-clock partition law at unknown weak
modulation. Run beside the native-axis-order replays with python-flint 0.9.0.
"""

from importlib import import_module

from flint import arb, arb_mat, ctx

inverse = import_module("uncalibrated-partition-inverse")

P_SUPPORT = (
    0, 1, 2, 5, 7, 9, 10, 11, 12, 15, 16, 18, 20, 21, 23, 24, 25, 27, 30, 33, 34, 35,
    36, 37, 41, 43, 44, 49, 50, 51, 53, 56, 61, 63, 64, 66, 68, 70, 72, 76, 77, 78,
    80, 81, 82, 86, 87, 88, 90, 91, 93, 98, 101, 102, 106, 109, 110, 112, 113, 114,
    115, 116, 118, 121, 122, 123, 125, 126, 128, 131, 132, 133, 134, 136, 138, 139,
    140, 141, 143, 144, 145, 150, 152, 155, 158, 159, 160, 162, 164, 165, 167, 168,
    170, 175, 180, 181, 183, 185, 190, 191, 192, 193, 195, 196, 197, 199, 201,
)

Q_SUPPORT = (
    0, 1, 3, 4, 6, 7, 8, 12, 13, 14, 16, 17, 18, 19, 22, 25, 26, 28, 29, 31, 32, 33,
    35, 38, 39, 42, 45, 46, 47, 48, 52, 54, 55, 56, 57, 59, 60, 65, 66, 67, 69, 70,
    71, 73, 74, 75, 78, 79, 83, 84, 85, 86, 87, 89, 90, 92, 94, 95, 96, 97, 99, 100,
    103, 104, 105, 107, 108, 111, 113, 117, 119, 120, 124, 126, 127, 129, 130, 131,
    135, 137, 142, 146, 147, 148, 149, 151, 154, 156, 157, 158, 160, 161, 163, 169,
    171, 172, 173, 174, 175, 176, 177, 178, 179, 182, 184, 186, 187, 188, 189, 194,
    198, 200, 201, 202,
)

def main():
    ctx.prec = 640
    model = inverse.model
    partitions = model.three.partitions(6)
    coordinates, _ = model.partition_coordinates(partitions)
    degrees, moments = inverse.evaluate(list(zip(*coordinates, strict=True)), 9)
    assert moments.nrows() == 220 and moments.ncols() == 203 and degrees[0] == 0
    for support in (P_SUPPORT, Q_SUPPORT):
        assert list(support) == sorted(set(support))
        assert all(0 <= index < len(partitions) for index in support)
    ratio = inverse.exact("10051/10000")
    assert len(P_SUPPORT) + len(Q_SUPPORT) == len(degrees) + 1
    # Each row equates one mixed moment at amplitudes eta and ratio*eta.
    rows = [[moments[i, j] for j in P_SUPPORT]
            + [-ratio**degree * moments[i, j] for j in Q_SUPPORT]
            for i, degree in enumerate(degrees)]
    rows.append([0] * len(P_SUPPORT) + [1] * len(Q_SUPPORT))
    solution = inverse.solve_nonsingular(arb_mat(rows), [0] * len(degrees) + [1])
    # The last row normalizes q, while the degree-zero row normalizes p.
    p = {j: solution[i, 0] for i, j in enumerate(P_SUPPORT)}
    q = {j: solution[len(P_SUPPORT) + i, 0] for i, j in enumerate(Q_SUPPORT)}
    assert all(weight > 0 for weight in (*p.values(), *q.values()))
    distance = sum(abs(p.get(j, arb(0)) - q.get(j, arb(0)))
                   for j in range(len(partitions))) / 2
    assert inverse.exact("0.98955523786474") < distance < inverse.exact("0.98955523786475")
    print("Amplitudes eta and 10051 eta / 10000; total variation distance", distance)


if __name__ == "__main__":
    main()
