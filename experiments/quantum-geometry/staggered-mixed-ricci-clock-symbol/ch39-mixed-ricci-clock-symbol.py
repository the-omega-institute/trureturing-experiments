"""Exact checks of the frozen clock-scalar and matter symbol."""

from fractions import Fraction as F


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def contract(left, tensor, right):
    return sum(left[i] * tensor[i][j] * right[j] for i in range(3) for j in range(3))


def main():
    # The wave is longitudinal in x. Both background gradients have
    # a longitudinal component and can also have transverse components.
    direction = (F(1), F(0), F(0))
    gradients = ((F(1, 8), F(1, 16), F(0)), (F(-1, 16), F(0), F(1, 8)))
    coupling = F(1)
    scalar_ricci = tuple(tuple(direction[i] * direction[j] + int(i == j)
                               for j in range(3)) for i in range(3))
    tensor_ricci = ((F(0), F(0), F(0)), (F(0), F(1, 2), F(0)), (F(0), F(0), F(-1, 2)))
    cubic = tuple(coupling * contract(gradient, scalar_ricci, direction) for gradient in gradients)
    assert cubic == (F(1, 4), F(-1, 8))
    assert cubic == tuple(2 * coupling * dot(gradient, direction) for gradient in gradients)
    assert all(contract(gradient, tensor_ricci, direction) == 0 for gradient in gradients)
    cubic_norm_square = dot(cubic, cubic)

    # Finite positive second-order stiffnesses in one admissible local
    # scalar-matter symbol. Both matter modes use unit stiffness here.
    clock_stiffness = F(2)
    matter_stiffness = F(1)
    trace_stiffness_factor = 2 * 4**2
    stable_curvature_square = F(1, 64)
    marginal_curvature_square = cubic_norm_square / (trace_stiffness_factor * matter_stiffness)
    assert stable_curvature_square > marginal_curvature_square

    def schur(k, curvature_square):
        clock = clock_stiffness * k**2 + trace_stiffness_factor * curvature_square * k**4
        mixed = tuple(entry * k**3 for entry in cubic)
        return clock - dot(mixed, mixed) / (matter_stiffness * k**2)

    assert schur(F(1), F(0)) > 0
    for k in map(F, (8, 16, 32, 64)):
        assert schur(k, F(0)) < 0
        assert schur(k, stable_curvature_square) > 0
        assert schur(k, marginal_curvature_square) == clock_stiffness * k**2

    print("Frozen mixed symbol has a nonzero order-three scalar block and a zero TT contraction.")
    print("The unmodified scalar symbol has negative high-frequency stiffness.")
    print("A negative scalar-curvature square in the Lagrangian restores positive high-frequency stiffness in the fixture.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
