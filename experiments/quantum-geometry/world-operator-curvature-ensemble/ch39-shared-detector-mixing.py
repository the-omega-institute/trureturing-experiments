"""Exact Born posterior covariance for four detectors on eight pointer states."""

from fractions import Fraction as F


# Real scalars a+b*sqrt(17) represented by pairs of rational numbers.
ZERO = (F(0), F(0))
ONE = (F(1), F(0))


def real(value):
    return F(value), F(0)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def multiply(x, y):
    a, b = x
    c, d = y
    return a*c + 17*b*d, a*d + b*c


def scale(value, factor):
    return value[0]*factor, value[1]*factor


def dot(left, right):
    total = ZERO
    for x, y in zip(left, right):
        total = add(total, multiply(x, y))
    return total


def walsh(index, mask):
    return (-1)**bin(index & mask).count("1")


def pointers():
    # Columns in the Walsh coordinates of sqrt(G) have norm one and
    # pair overlap 1/2. Calculate the outcomes directly from these columns.
    states = [tuple(real(F(3 if i == 0 else walsh(j,i),4)) for i in range(8))
              for j in range(8)]
    assert all(dot(left,right) == real(1 if j == k else F(1,2))
               for j,left in enumerate(states) for k,right in enumerate(states))
    return states


def walsh_block(offset):
    return [tuple(real(walsh(i-offset,mask)) if offset <= i < offset+4 else ZERO
                  for i in range(8))
            for mask in range(4)]


def axis_basis(mask):
    return [tuple(real(1) if i == base else real(sign) if i == base^mask else ZERO
                  for i in range(8))
            for base in range(8) if base < base^mask for sign in (1,-1)]


def mixed_basis(sign):
    # The two nonzero eigenvectors in the first block are u ± sqrt(17)*v.
    main = [
        (real(3), (F(0), F(1)), (F(0), F(sign)), real(5*sign)),
        (real(3), (F(0), F(-1)), (F(0), F(-sign)), real(5*sign)),
        (real(5), ZERO, ZERO, real(-3*sign)),
        (ZERO, real(1), real(-sign), ZERO),
    ]
    return [(*vector, ZERO, ZERO, ZERO, ZERO) for vector in main]+walsh_block(4)


def projective_outcomes(basis, states):
    """Return joint probabilities of detector outcomes and pointer labels."""
    assert len(basis) == 8
    outcomes = []
    for i, vector in enumerate(basis):
        norm = dot(vector,vector)
        assert norm[0] > 0 and norm[1] == 0
        assert all(dot(vector,other) == ZERO for other in basis[:i])
        overlaps = [dot(vector,state) for state in states]
        outcomes.append([scale(multiply(value,value),F(1,8)/norm[0]) for value in overlaps])
    assert all(sum(outcome[j][0] for outcome in outcomes) == F(1,8)
               and sum(outcome[j][1] for outcome in outcomes) == 0 for j in range(8))
    return outcomes


def spectral_outcomes(mixed, sign):
    # Merge all eigenvectors of eigenvalue zero into one detector outcome.
    zero = (2, 3, 5, 6) if sign == 1 else (2, 3, 4, 7)
    zero_outcome = [
        tuple(sum(mixed[i][j][coordinate] for i in zero) for coordinate in (0, 1))
        for j in range(8)
    ]
    return [joint for i, joint in enumerate(mixed) if i not in zero] + [zero_outcome]


def covariance(outcomes):
    matrix = [[ZERO, ZERO], [ZERO, ZERO]]
    for joint in outcomes:
        probability = sum(value[0] for value in joint)
        assert probability > 0 and sum(value[1] for value in joint) == 0
        numerators = []
        for mask in (1,2):
            numerators.append(tuple(sum(walsh(j,mask)*value[coordinate]
                                        for j,value in enumerate(joint))
                                    for coordinate in (0,1)))
        for i in range(2):
            for j in range(2):
                contribution = scale(multiply(numerators[i],numerators[j]),1/probability)
                matrix[i][j] = add(matrix[i][j],contribution)
    assert all(value[1] == 0 for row in matrix for value in row)
    return tuple(tuple(value[0] for value in row) for row in matrix)


def direction_score(matrix, first, second):
    direction = (first,second)
    return sum(matrix[i][j]*direction[i]*direction[j] for i in range(2) for j in range(2)) / (
        first**2 + second**2)


def main():
    states = pointers()
    free = covariance([[real(F(1,8))]*8])
    shared = covariance(projective_outcomes(walsh_block(0)+walsh_block(4),states))
    axis = covariance(projective_outcomes(axis_basis(1),states))
    plus_vectors = projective_outcomes(mixed_basis(1), states)
    minus_vectors = projective_outcomes(mixed_basis(-1), states)
    plus = covariance(spectral_outcomes(plus_vectors, 1))
    minus = covariance(spectral_outcomes(minus_vectors, -1))
    refined_plus = covariance(plus_vectors)
    assert free == ((0,0),(0,0))
    assert shared == ((F(7,12),0),(0,F(7,12)))
    assert axis == ((F(3,5),0),(0,0))
    assert plus == ((F(3,10),F(3,10)),(F(3,10),F(3,10)))
    assert minus == ((F(3,10),F(-3,10)),(F(-3,10),F(3,10)))

    assert refined_plus == ((F(17,40),F(7,40)),(F(7,40),F(17,40)))
    assert direction_score(refined_plus,1,1) == F(3,5)
    assert direction_score(refined_plus,1,-1) == F(1,4)

    # The equal-and-opposite diagonal settings exchange optimal and zero
    # variance when projected onto the same normalized contrast.
    mixed_score = direction_score(plus,1,1)
    orthogonal_score = direction_score(plus,1,-1)
    assert mixed_score == direction_score(minus,1,-1) == F(3,5)
    assert orthogonal_score == direction_score(minus,1,1) == 0
    directional_gap = mixed_score-orthogonal_score
    shared_deficit = F(3,5)-shared[0][0]
    assert shared_deficit == F(1,60) and 2*shared_deficit == F(1,30)
    for name, matrix in (("certain outcome",free), ("block Hadamard",shared),
                         ("first-axis SLD",axis), ("sum SLD",plus), ("difference SLD",minus),
                         ("rank-one refinement of sum SLD",refined_plus)):
        rows = (" ".join(map(str, row)) for row in matrix)
        print(f"{name:<32} [{'] ['.join(rows)}]")
    print(f"Diagonal detector swap {directional_gap}. Sharp common isotropic deficit {shared_deficit}.")


if __name__ == "__main__":
    main()
