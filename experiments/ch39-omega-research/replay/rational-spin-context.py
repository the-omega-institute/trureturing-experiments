from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


graph = run_path(str(Path(__file__).with_name('rational-spin-shared-triangles.py')))
product, conjugate, dot = (graph[key] for key in ('product', 'conjugate', 'dot'))
left, right, identity = (graph[key] for key in ('left', 'right', 'identity'))
edges = {'L': left, 'R': right, 'l': conjugate(left), 'r': conjugate(right)}


def chronological_return(sequence):
    result = identity
    for symbol in sequence:
        result = product(edges[symbol], result)
    return result


def power(quaternion, exponent):
    result = identity
    while exponent:
        if exponent % 2:
            result = product(quaternion, result)
        quaternion = product(quaternion, quaternion)
        exponent //= 2
    return result


def positive_gram(matrix):
    size = len(matrix)
    for i in range(size):
        pivot = matrix[i][i]
        assert pivot > 0
        for row in range(i+1, size):
            for column in range(i+1, size):
                matrix[row][column] -= matrix[row][i]*matrix[i][column]/pivot


first_order = chronological_return('RL')
second_order = chronological_return('LR')
common_reverse = chronological_return('lr')
assert product(common_reverse, first_order) == identity
other_return = product(common_reverse, second_order)
assert 1-other_return[0] == F(61952, 332150625)
assert F(4, 3)*(1-other_return[0]**2) == F(164603811958784, 330972113063671875)

left_ten = power(left, 10)
right_nine = power(right, 9)
controls = (power(left, 19), power(right, 19), product(left_ten, right_nine), product(right_nine, left_ten))
gram = [[dot(a, b)-(F(13, 25)**2 if i == j else 0) for j, b in enumerate(controls)]
        for i, a in enumerate(controls)]
positive_gram(gram)
print('Exact common-return trace deficits verified.')
print('Four controls of 19 equal-clock triangles each have smallest trace-map singular value greater than 13/25.')
