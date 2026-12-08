"""Outward enclosure of the two arclength and endpoint phase constraints."""

from mpmath import iv


iv.dps = 32
cells = 8192
center = (iv.mpf('0.2785054594795'), iv.mpf('-0.2430655541703'))
radius = iv.mpf('0.004')
box = tuple(x + iv.mpf([-radius.b, radius.b]) for x in center)
preconditioner = iv.matrix([['0.93831921', '0.89089653'], ['9.05110534', '-1.91293153']])
data = []
for index in range(cells):
    angle = iv.pi * iv.mpf([index, index + 1]) / (2 * cells)
    p = iv.sin(angle)
    q = iv.cos(angle)
    cosine_ratio = p ** 2 / (1 + q ** 2)
    b = 1 - cosine_ratio ** 2
    h = (1 + cosine_ratio) ** 2 / 4
    floor = (1 + cosine_ratio) ** 3 * (2 - cosine_ratio) / 32
    cross = p * b / (4 * (1 + q ** 2))
    coefficient = 1 - cosine_ratio ** 2 / 4
    data.append((p, q, cosine_ratio, b, h, floor, cross, coefficient))


def enclose(parameters, *, derivative):
    eta, xi = parameters
    values = iv.matrix(2, 1)
    jacobian = iv.matrix(2, 2)
    for p, q, c, b, h, floor, cross, coefficient in data:
        for sign in (-1, 1):
            k = eta + sign * xi * q
            a = c * p * k + sign * b / 2
            rate = iv.sqrt(h + 3 * a ** 2)
            square = floor + coefficient * k ** 2 - sign * cross * k
            assert square.a > 0
            outer = iv.sqrt(square)
            if derivative:
                along = 3 * a * c * p / rate
                phase = p * (1 + (2 * coefficient * k - sign * cross) / (2 * outer))
                for row, partial in enumerate((along, phase)):
                    jacobian[row, 0] += partial
                    jacobian[row, 1] += sign * q * partial
            else:
                values[0] += rate
                values[1] += p * (k + outer)
    if derivative:
        return jacobian / (2 * cells)
    return values / (2 * cells) - iv.matrix([1, '0.5'])


error = iv.eye(2) - preconditioner * enclose(box, derivative=True)
move = preconditioner * enclose(center, derivative=False)
lipschitz = max(sum(abs(error[i, j]).b for j in range(2)) for i in range(2))
displacement = max(abs(move[i]).b for i in range(2))
assert lipschitz < iv.mpf('0.2')
assert displacement + lipschitz * radius < radius
print('PASS. The two exact dual-clock constraints have a unique solution in the stated box.')
print('Contraction bound:', lipschitz, 'center displacement bound:', displacement)
