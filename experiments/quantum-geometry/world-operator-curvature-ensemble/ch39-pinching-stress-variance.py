"""Reproduce single-contrast and shared-record variance for a pinching channel."""

from fractions import Fraction as F
from math import fsum, sqrt
from random import Random


def solve(matrix, rhs):
    rows = [list(row)+[value] for row,value in zip(matrix,rhs)]
    for column in range(len(rows)):
        pivot = max(range(column,len(rows)),key=lambda row: abs(rows[row][column]))
        rows[pivot], rows[column] = rows[column], rows[pivot]
        scale = rows[column][column]
        rows[column] = [value/scale for value in rows[column]]
        for row in range(column+1,len(rows)):
            scale = rows[row][column]
            rows[row] = [a-scale*b for a,b in zip(rows[row],rows[column])]
    result = [0.0]*len(rows)
    for i in reversed(range(len(rows))):
        result[i] = rows[i][-1]-fsum(rows[i][j]*result[j] for j in range(i+1,len(rows)))
    return result


def check_general():
    """Solve directly in the original pointer basis for arbitrary contrasts."""
    checked = 0
    for d in (2,3,5,8):
        contrast = [j*j-fsum(k*k for k in range(d))/d for j in range(d)]
        variance = fsum(value**2 for value in contrast)/d
        for overlap in (0.0,0.2,0.5,0.9):
            uniform = 1+(d-1)*overlap
            transverse = 1-overlap
            off_diagonal = (sqrt(uniform)-sqrt(transverse))/d
            pointer = [[off_diagonal+(sqrt(transverse) if i==j else 0)
                        for j in range(d)] for i in range(d)]
            rho = [[(1 if i==j else overlap)/d for j in range(d)] for i in range(d)]
            contrast_state = [fsum(pointer[i][k]*contrast[k]*pointer[j][k]/d
                                   for k in range(d))
                              for i in range(d) for j in range(d)]
            equation = [[((rho[i][a] if b==j else 0)+(rho[b][j] if a==i else 0))/2
                         for a in range(d) for b in range(d)]
                        for i in range(d) for j in range(d)]
            sld = solve(equation,contrast_state)
            actual = fsum(a*b for a,b in zip(sld,contrast_state))
            coefficient = (4*uniform*transverse/(uniform+transverse)+(d-2)*transverse)/d
            assert abs(actual/variance-coefficient) < 1e-12
            checked += 1
    print(f"{checked} direct SLD solves agree with the uniform-dimension coefficient.")


RHO = (F(9,16),)+(F(1,16),)*7


def signed_shift(index, mask):
    return (-1)**bin(index & mask).count("1")


def contrast_weight(i, mask):
    return F(3,16) if i in (0,mask) else F(1,16)


def sld_weight(i, mask):
    return 2*contrast_weight(i,mask)/(RHO[i]+RHO[i^mask])


def explained(records, mask):
    score = F(0)
    for vector in records:
        probability = sum(rho*value*value for rho,value in zip(RHO,vector))
        if not probability:
            continue
        weighted_contrast = sum(contrast_weight(i,mask)*vector[i]*vector[i^mask] for i in range(8))
        score += weighted_contrast**2/probability
    return score


def sld_eigenvectors(mask):
    # Return unnormalized two-component vectors scaled as effects in the
    # caller, so the square root of 2 never enters the rational calculation.
    for i in range(8):
        partner = i^mask
        if i < partner:
            for sign in (-1,1):
                yield tuple(1 if j==i else sign if j==partner else 0 for j in range(8))


def block_hadamard():
    return [tuple(F(signed_shift(i-offset,mask),2) if offset <= i < offset+4 else F(0)
                  for i in range(8))
            for offset in (0,4) for mask in range(4)]


def pointer_vectors():
    # In the Walsh basis, sqrt(lambda_i/d) is 3/4 at i=0 and 1/4 elsewhere.
    return [tuple(F(3 if i==0 else signed_shift(j,i),4) for i in range(8))
            for j in range(8)]


def bayesian_variances(records, mask, effect_scale=F(1)):
    """Calculate the posterior moments directly from Born probabilities."""
    explained_score = F(0)
    expected_residual = F(0)
    total_probability = F(0)
    pointers = pointer_vectors()
    for vector in records:
        joint = [sum(x*y for x,y in zip(vector,pointer))**2*effect_scale/8
                 for pointer in pointers]
        probability = sum(joint)
        if not probability:
            continue
        posterior = sum(value*signed_shift(j,mask) for j,value in enumerate(joint))/probability
        explained_score += probability*posterior**2
        expected_residual += probability*(1-posterior**2)
        total_probability += probability
    assert total_probability == 1
    return explained_score, expected_residual


def check_walsh():
    pointers = pointer_vectors()
    assert all(sum(x*y for x,y in zip(a,b)) == (1 if i==j else F(1,2))
               for i,a in enumerate(pointers) for j,b in enumerate(pointers))
    for mask in (1,2):
        individual = sum(RHO[i]*sld_weight(i,mask)**2 for i in range(8))
        assert individual == F(3,5)
        eigenspaces = list(sld_eigenvectors(mask))
        assert explained(eigenspaces,mask)/2 == individual
        assert bayesian_variances(eigenspaces,mask,F(1,2)) == (F(3,5),F(2,5))
        # A record with one certain outcome leaves the prior unchanged.
        prior = [F(signed_shift(i,mask),8) for i in range(8)]
        assert sum(prior) == 0 and sum(F(signed_shift(i,mask)**2,8) for i in range(8)) == 1
    commutator = [
        sld_weight(i,1)*sld_weight(i^1,2)-sld_weight(i,2)*sld_weight(i^2,1)
        for i in range(8)
    ]
    assert [x for x in commutator if x] == [F(-16,25),F(16,25)]
    squared_hilbert_schmidt = sum(x*x for x in commutator)
    lower_loss = min(RHO)*squared_hilbert_schmidt/8
    assert lower_loss == F(4,625)
    print("Record-free explained 0 and posterior residual 1. SLD explained 3/5 and posterior residual 2/5.")
    print(f"Commutator Hilbert–Schmidt squared {squared_hilbert_schmidt}. "
          f"Guaranteed sum loss {lower_loss}.")


def check_shared():
    records = block_hadamard()
    assert all(sum(left*right for left,right in zip(a,b)) == int(i==j)
               for i,a in enumerate(records) for j,b in enumerate(records))
    scores = tuple(explained(records,mask) for mask in (1,2))
    assert scores == (F(7,12),F(7,12))
    for mask in (1,2):
        assert bayesian_variances(records,mask) == (F(7,12),F(5,12))

    # The rank-one majorant is homogeneous, so integer seeds suffice here.
    rng = Random(3915)
    for _ in range(500):
        vector = [F(rng.randrange(-10,11)) for _ in range(4)]+[F(0)]*4
        score = sum(explained([vector],mask) for mask in (1,2))
        dual = (5*(vector[1]**2+vector[2]**2)+2*vector[3]**2)/18
        assert score <= dual

    # The majorant sums to 2/3 on a complete main-block POVM.
    main_bound = F(5+5+2,18)
    complement_bound = 2*sum(RHO[4:])
    assert sum(scores) == main_bound+complement_bound == F(7,6)
    assert F(6,5)-sum(scores) == F(1,30)
    for vector in records[:4]:
        score = sum(explained([vector],mask) for mask in (1,2))
        assert score == (5*(vector[1]**2+vector[2]**2)+2*vector[3]**2)/18
    print("500 exact rank-one checks of the main-block diagonal majorant passed.")
    print("Shared record reaches 7/12 per contrast and 7/6 in sum, with minimum sum loss 1/30.")


if __name__ == "__main__":
    check_general()
    check_walsh()
    check_shared()
