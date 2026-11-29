"""用有理系数检查弱磁通背景的二次型，以及两项高斯响应给出的瞬子倍率。"""

from fractions import Fraction as F


def second_derivative(polynomial):
    weights = (F(-205, 72), F(8, 5), F(-1, 5), F(8, 315), F(-1, 560))
    return weights[0]*polynomial(0) + sum(
        w*(polynomial(i) + polynomial(-i)) for i, w in enumerate(weights[1:], 1)
    )


def verify():
    for degree in range(9):
        assert second_derivative(lambda t: F(t)**degree) == (2 if degree == 2 else 0)
    f, scale, eta = F(1), F(2), F(1)

    def density(t, u, v, mixed):
        # mixed 表示一个单位混合二形式；本检验选取其自配对为零。
        x, y, z = f+t*u, t*v, t*mixed
        q, p = x*x+y*y+z*z, 2*x*y
        return q/2 + eta*(q*q-p*p)*q*q/(4*scale**12)

    for u, v, mixed in ((1, 0, 0), (0, 1, 0), (1, 2, 3), (-2, 1, -4)):
        value = second_derivative(lambda t: density(t, u, v, mixed))
        expected = u*u+v*v+mixed*mixed + eta*f**6*(14*u*u+2*mixed*mixed)/scale**12
        assert value == expected
    response_ratio = second_derivative(lambda t: density(t, 1, 0, 0)) / second_derivative(
        lambda t: density(t, 0, 1, 0)
    )
    assert response_ratio == F(2055, 2048)
    instanton_two_modes = 1/(1+F(108, 7)*(response_ratio-1))
    assert instanton_two_modes == F(512, 539)
    print("两磁响应之比与同半径二模瞬子倍率", response_ratio, instanton_two_modes)


if __name__ == "__main__":
    verify()
