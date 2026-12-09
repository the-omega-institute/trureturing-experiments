"""Exact rational checks of the tilted Walsh support and projective witness."""

from fractions import Fraction as F
from random import Random


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def walsh(j, k):
    return (-1)**bin(j & k).count("1")


def derivatives(t):
    return ((3+t)*(5-3*t)/(4*(5+t*t)**2),
            (3*t+1)*(3-5*t)/(4*(5*t*t+1)**2))


def coefficients(t):
    plus, minus = derivatives(t)
    tilt = (-minus-plus)/(-minus+plus)
    assert 0 <= tilt <= 1
    assert (1+tilt)*plus+(1-tilt)*minus == 0
    return tilt,(1+tilt,1-tilt)


def support(t, weights):
    p = (3+t)**2/(8*(5+t*t))
    m = (3*t+1)**2/(8*(5*t*t+1))
    return F(1,2)+dot(weights,(p,m)),p-m


def dual(t, weights):
    norm = 1+t*t
    evens = ((1,t),(-t,1))
    branches = []
    columns = []
    for even, target, weight in zip(evens,((3,1),(3,-1)),weights):
        q_even = (9*even[0]**2+even[1]**2)/norm
        amplitude = dot(even,target)
        contact = weight*amplitude**2/(4*norm*(q_even+1)**2)
        odd_price = contact*q_even
        column = [
            weight*amplitude*component/(4*(q_even+1))-contact*diagonal*value
            for component,diagonal,value in zip(target,(9,1),even)
        ]
        columns.append(column)
        branches.append((target,weight,contact,odd_price))
    matrix = [[sum(col[i]*even[j] for col,even in zip(columns,evens))/norm
               for j in range(2)] for i in range(2)]
    assert matrix[0][1] == matrix[1][0]
    a,b = matrix[0]
    d = matrix[1][1]
    determinant = a*d-b*b
    assert a >= 0 and d >= 0 and determinant >= 0

    # At every tau the remaining scalar Schur complement has the sign
    # of this cubic determinant in x=tau². Match its exact factorization.
    for (v,w,x,price) in branches:
        base = determinant
        linear = a+9*d
        adjugate_zero = d*v[0]**2-2*b*v[0]*v[1]+a*v[1]**2
        adjugate_linear = v[0]**2+9*v[1]**2
        cubic = (price*base, base+price*linear-w*adjugate_zero/4,
                 linear+9*price-w*adjugate_linear/4, F(9))
        if w:
            trailing_factor = cubic[0]/(9*x*x)
            assert trailing_factor >= 0 and x > 0
            assert cubic == (9*x*x*trailing_factor,
                             9*(x*x-2*x*trailing_factor),
                             9*(trailing_factor-2*x),F(9))
        else:
            assert price == x == 0 and min(cubic) >= 0
    return matrix,tuple(branch[-1] for branch in branches)


def born_score(t, weights):
    """Square exact pointer overlaps in Q(sqrt((1+t^2)/2))."""
    norm = 1+t*t
    radical = norm/2
    zero = F(0)
    outcomes = []
    for even, odd in (((1,t),(1,1)),((-t,1),(1,-1))):
        for sign in (-1,1):
            # Joint masses are pairs representing a+b sqrt(radical).
            # The unnormalized vectors have norm squared 2*norm.
            masses = []
            for j in range(8):
                even_overlap = (3*even[0]+walsh(j,3)*even[1])/4
                odd_overlap = F(sign*(odd[0]*walsh(j,1)+odd[1]*walsh(j,2)),4)
                masses.append(((even_overlap**2+radical*odd_overlap**2)/(16*norm),
                               2*even_overlap*odd_overlap/(16*norm)))
            outcomes.append(masses)
    for label in range(4):
        masses = []
        for j in range(8):
            overlap = F(sum(walsh(i-4,label)*walsh(j,i) for i in range(4,8)),4)
            masses.append((overlap**2/32,zero))
        outcomes.append(masses)
    for j in range(8):
        assert sum(outcome[j][0] for outcome in outcomes) == F(1,8)
        assert sum(outcome[j][1] for outcome in outcomes) == 0

    score = zero
    for masses in outcomes:
        probability = sum(a for a,b in masses)
        assert probability > 0 and sum(b for a,b in masses) == 0
        for sign,weight in zip((1,-1),weights):
            a,b = [sum((walsh(j,1)+sign*walsh(j,2))*value[k]
                       for j,value in enumerate(masses)) for k in (0,1)]
            assert a*b == 0
            score += weight*(a*a+radical*b*b)/(2*probability)
    return score


def random_complex_checks(matrix, prices, weights, rng):
    for _ in range(100):
        real = [F(rng.randrange(-7,8)) for _ in range(4)]
        imaginary = [F(rng.randrange(-7,8)) for _ in range(4)]
        denominator = sum(9*a*a+d*d+y*y+z*z for a,d,y,z in (real,imaginary))
        if not denominator:
            continue
        plus = sum((3*a+d)*y for a,d,y,z in (real,imaginary))
        minus = sum((3*a-d)*z for a,d,y,z in (real,imaginary))
        explained = dot(weights,(plus**2,minus**2))/(4*denominator)
        dual_value = sum(dot(v[:2],[dot(row,v[:2]) for row in matrix])
                         +dot(prices,(v[2]**2,v[3]**2)) for v in (real,imaginary))
        assert explained <= dual_value


def main():
    rng = Random(3916)
    cases = (F(1), F(101,100), F(11,10), F(6,5), F(4,3), F(3,2), F(8,5), F(5,3))
    previous_tilt, previous_slope = F(-1),F(-1)
    print("t          tilt           support         slope")
    for t in cases:
        tilt, weights = coefficients(t)
        target, slope = support(t,weights)
        matrix, prices = dual(t,weights)
        assert target == F(1,2)+matrix[0][0]+matrix[1][1]+sum(prices)
        assert born_score(t,weights) == target
        random_complex_checks(matrix,prices,weights,rng)
        assert tilt > previous_tilt and slope > previous_slope
        previous_tilt, previous_slope = tilt,slope
        print(f"{str(t):<10} {float(tilt):<14.10f} {float(target):<15.10f} {float(slope):.10f}")
    assert support(F(1),(F(1),F(1))) == (F(7,6),0)
    assert support(F(5,3),(F(2),F(0))) == (F(6,5),F(16,335))
    print("Eight exact Born/dual matches, 800 complex-seed checks, and both endpoint slopes verified.")


if __name__ == "__main__":
    main()
