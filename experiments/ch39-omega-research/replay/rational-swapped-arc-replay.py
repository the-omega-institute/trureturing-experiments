from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


library = run_path(str(Path(__file__).with_name('rational-spin-two-squares.py')))
frame, combination, dot = (library[key] for key in ('frame', 'combination', 'dot'))
identity = [[F(i == j) for j in range(4)] for i in range(4)]


def transpose(matrix):
    return list(zip(*matrix))


def multiply(left, right):
    return [[dot(row, column) for column in transpose(right)] for row in left]


def cleared_normal(point):
    norm_quarter = dot(point, point)/4
    weights = (1-norm_quarter, *point)
    return combination(tuple(weight/(1+norm_quarter) for weight in weights), frame)


def rotor(source, target):
    c = dot(source, target)/2
    assert c > F(7, 8)
    assert dot(source, source) == 2 and dot(target, target) == 2
    assert max(abs(source[0]), abs(target[0]))**2 < (1+c)/2
    skew = [[(target[i]*source[j]-source[i]*target[j])/2 for j in range(4)] for i in range(4)]
    squared = multiply(skew, skew)
    return [[identity[i][j]+skew[i][j]+squared[i][j]/(1+c) for j in range(4)] for i in range(4)]


def path_transport(vertices):
    result = identity
    for source, target in zip(vertices, vertices[1:]):
        result = multiply(rotor(source, target), result)
    return result


def readout(scale):
    triple = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 4)]
    pair = [(0, 0, 0), (2, -1, 2), (1, 1, 4)]
    vertices = [[cleared_normal(tuple(scale*coordinate for coordinate in point)) for point in path]
                for path in (pair, triple)]
    assert vertices[0][0] == vertices[1][0] and vertices[0][-1] == vertices[1][-1]
    short, long = (path_transport(path) for path in vertices)
    closed = multiply(transpose(short), long)
    backward = transpose(closed)
    difference = [[a-b for a, b in zip(row, other)] for row, other in zip(closed, backward)]
    probe = combination((F(1, 2), F(-1, 2), F(0)), frame[1:])
    analyzer = combination((F(2, 3), F(2, 3), F(-1, 3)), frame[1:])
    return dot(analyzer, tuple(dot(row, probe) for row in difference)) / scale**2


if __name__ == '__main__':
    for denominator in (20, 40, 80, 160):
        step = F(1, denominator)
        response = readout(step)
        assert abs(response-F(4, 3)) < 10*step
        print(denominator, float(response))
    print('Exact rational equal-clock swapped closure approaches scaled chord readout 4/3.')
