"""重放恒等规范联络下临界体积分布的计数、局部展开和尺度变换。"""
import sympy as sp


def verify():
    vertices, edges = 512, 7680
    angular_modes = 3 * (vertices - 1)
    field_exponent = vertices + sp.Rational(angular_modes, 2)
    shape = (edges - field_exponent) / 2
    assert field_exponent == sp.Rational(2557, 2)
    assert shape == sp.Rational(12803, 4)

    # 任一切向坐标的公式相同，三项相加给出三维切空间的平方范数。
    weights = sp.symbols("b0:4")
    weights = (*weights, 1 - sum(weights))
    angles = sp.symbols("z0:5")
    radii = sp.symbols("y0:5")
    v = sp.Symbol("v", positive=True)
    mean_radius = sum(w * y for w, y in zip(weights, radii))
    mean_angle = sum(w * z for w, z in zip(weights, angles))
    mean_square = sum(w * z**2 for w, z in zip(weights, angles))
    normal = mean_radius - v * mean_square / 2
    tangent = v * mean_angle
    pair_variance = sum(weights[i] * weights[j] * (angles[i] - angles[j])**2
                        for i in range(5) for j in range(i))
    assert (2*v*normal + tangent**2 - 2*v*mean_radius + v**2*pair_variance).expand() == 0

    # x = ε V(u) a² 后，大尺度径向密度只余 Gamma 密度的矩积分。
    x, rate = sp.symbols("x rate", positive=True)
    scale = sp.sqrt(x / rate)
    jacobian_weight = scale**(edges - field_exponent - 1) * scale.diff(x)
    assert sp.simplify(jacobian_weight - x**(shape - 1) / (2 * rate**shape)) == 0
    d = sp.Symbol("d", positive=True)
    mean = sp.expand_func(sp.gamma(d + 1)) / sp.gamma(d)
    assert mean.subs(d, shape) == shape
    print(f"{vertices} 个径向变量、{angular_modes} 个相对切向变量，"
          f"净体积的 Gamma 形状参数为 {shape}。")


if __name__ == "__main__":
    verify()
