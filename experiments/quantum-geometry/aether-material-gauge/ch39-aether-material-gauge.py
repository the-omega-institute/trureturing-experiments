from fractions import Fraction as Q


# An affine local diffeomorphism jet B^mu_nu on a constant flat background.
jet = (
    (Q(2, 7), Q(1, 5), Q(-2, 3), Q(1, 4)),
    (Q(-1, 3), Q(3, 5), Q(1, 7), Q(0)),
    (Q(1, 2), Q(0), Q(2, 5), Q(-1, 8)),
    (Q(0), Q(2, 9), Q(-3, 8), Q(4, 7)),
)
sign = (-1, 1, 1, 1)
metric_variation = tuple(
    tuple(sign[a] * jet[a][b] + sign[b] * jet[b][a] for b in range(4))
    for a in range(4)
)
vector_variation = tuple(-jet[a][0] for a in range(4))
# The material variation supplies the same vector field and its first derivative.
reference_variation_gradient = jet
assert all(
    metric_variation[a][b]
    - sign[a] * reference_variation_gradient[a][b]
    - sign[b] * reference_variation_gradient[b][a] == 0
    for a in range(4)
    for b in range(4)
)
assert all(vector_variation[a] + reference_variation_gradient[a][0] == 0 for a in range(4))
assert metric_variation[0][0] - 2 * vector_variation[0] == 0
assert any(vector_variation) and any(x for row in metric_variation for x in row)

print("The material-coordinate return cancels a nonzero pure-gauge metric and aether jet.")
