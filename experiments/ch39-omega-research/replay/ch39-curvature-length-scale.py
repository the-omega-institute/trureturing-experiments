from fractions import Fraction as Q
from itertools import product


def transpose(matrix):
    return tuple(zip(*matrix))


def matmul(left, right):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col))
              for col in transpose(right))
        for row in left
    )


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def kron(left, right):
    return tuple(
        tuple(left[i][j] * right[k][l]
              for j, l in product(range(len(left)), range(len(right))))
        for i, k in product(range(len(left)), range(len(right)))
    )


def three_cell_readouts():
    eta = Q(1, 3)
    seed = (1, 0, 0, 0, 0, 0, 1, 0)
    norm_sq = sum(v*v for v in seed)
    omega = tuple(
        tuple(Q(x*y, norm_sq) * (1 if i == j else 1-eta)
              for j, y in enumerate(seed))
        for i, x in enumerate(seed)
    )
    purity = trace(matmul(omega, omega))
    identity = ((1, 0), (0, 1))
    x = ((0, 1), (1, 0))
    z = ((1, 0), (0, -1))
    b0 = ((Q(3, 5), Q(4, 5)), (Q(4, 5), Q(-3, 5)))
    b1 = ((Q(4, 5), Q(-3, 5)), (Q(-3, 5), Q(-4, 5)))
    assert matmul(b0, b0) == matmul(b1, b1) == identity
    terms = [kron(kron(a, b), identity) for a, b in
             [(z, b0), (z, b1), (x, b0), (x, b1)]]
    scores = tuple(trace(matmul(omega, term)) for term in terms)
    chsh = sum(scores[:3]) - scores[3]
    assert (purity, 1-purity, chsh, purity/8) == (
        Q(13, 18), Q(5, 18), Q(7, 3), Q(13, 144))
    print("three-cell purity, deficit, CHSH, two-purification success:",
          purity, 1-purity, chsh, purity/8)


def quaternion_mul(a, b):
    w, x, y, z = a
    s, u, v, t = b
    return (w*s-x*u-y*v-z*t, w*u+x*s+y*t-z*v,
            w*v-x*t+y*s+z*u, w*t+x*v-y*u+z*s)


def shortest_arc_transport(a, b, vector):
    midpoint = tuple(x + y for x, y in zip(a, b))
    conjugate = (a[0],) + tuple(-x for x in a[1:])
    left = quaternion_mul(midpoint, conjugate)
    right = quaternion_mul(conjugate, midpoint)
    denominator = sum(x*x for x in midpoint)
    return tuple(x / denominator
                 for x in quaternion_mul(quaternion_mul(left, vector), right))


def check_marked_loop():
    a = (Q(1), Q(0), Q(0), Q(0))
    b = (Q(3, 5), Q(4, 5), Q(0), Q(0))
    c = (Q(3, 5), Q(0), Q(4, 5), Q(0))
    v = (Q(0), Q(1), Q(0), Q(0))
    for start, end in [(a, b), (b, c), (c, a)]:
        v = shortest_arc_transport(start, end, v)
    assert v == (0, Q(15, 17), Q(8, 17), 0)
    print("marked loop sends i to", v)


def round_product(a):
    # At the stereographic origin, g_00=-a², g_ij=4a² δ_ij and ∂g=0.
    metric_diagonal = (-a*a, 4*a*a, 4*a*a, 4*a*a)

    def second_derivative(i, j, k, l):
        # ∂_k ∂_l g_ij from 4a²/(1+|x|²)².
        return -16*a*a if i == j and k == l and min(i, k) > 0 else Q(0)

    def riemann(i, j, k, l):
        return (second_derivative(i, l, j, k)
                + second_derivative(j, k, i, l)
                - second_derivative(i, k, j, l)
                - second_derivative(j, l, i, k)) / 2

    ricci = tuple(tuple(sum(riemann(i, j, i, l)/metric_diagonal[i]
                            for i in range(4))
                        for l in range(4)) for j in range(4))
    scalar = sum(ricci[i][i]/metric_diagonal[i] for i in range(4))
    einstein_hat = tuple((ricci[i][i] - scalar*metric_diagonal[i]/2)
                         / abs(metric_diagonal[i]) for i in range(4))
    kretschmann = sum(riemann(i, j, k, l)**2 /
                      (metric_diagonal[i]*metric_diagonal[j]
                       *metric_diagonal[k]*metric_diagonal[l])
                      for i, j, k, l in product(range(4), repeat=4))
    assert scalar == 6/a**2
    assert einstein_hat == (3/a**2, -1/a**2, -1/a**2, -1/a**2)
    assert riemann(1, 2, 1, 2)/(metric_diagonal[1]*metric_diagonal[2]) == 1/a**2
    assert kretschmann == 12/a**4
    assert all(ricci[i][j] == 0 for i, j in product(range(4), repeat=2) if i != j)
    sigma = -a*a/2  # A unit coordinate-time separation on a static geodesic.
    omega_over_pi = Q(1, 3)/a
    return scalar, kretschmann, einstein_hat, sigma, sigma/a**2, omega_over_pi*a


def check_vacuum_plane_wave():
    # At x=y=0 only the transverse Hessian of g_uu is nonzero.
    amplitude = Q(3, 7)
    for a in (Q(1), Q(2)):
        r_uxux = -(2*amplitude*a*a)/2
        r_uyuy = -r_uxux
        ricci_uu = (r_uxux + r_uyuy)/a**2
        r_txtx = r_uxux/(2*a**4)
        assert ricci_uu == 0
        assert r_txtx == -Q(3, 14)/a**2
        print("vacuum pp-wave at scale", a, "marked tidal component", r_txtx)


def main():
    three_cell_readouts()
    check_marked_loop()
    first, second = round_product(Q(1)), round_product(Q(2))
    assert second[0] == first[0]/4
    assert second[1] == first[1]/16
    assert second[2] == tuple(term/4 for term in first[2])
    assert second[3] == 4*first[3]
    assert second[4:] == first[4:] == (Q(-1, 2), Q(1, 3))
    print("round product (scalar, Kretschmann, Einstein components,"
          " sigma, normalized sigma, phase/pi):")
    print(first)
    print(second)
    # Cosines at the two exact phases for a single fixed reference gap.
    ramsey_plus = tuple((1 + cosine)/2 for cosine in (Q(1, 2), Q(-1, 2)))
    assert ramsey_plus == (Q(3, 4), Q(1, 4))
    print("fixed-gap Ramsey plus probabilities:", *ramsey_plus)
    check_vacuum_plane_wave()


if __name__ == "__main__":
    main()
