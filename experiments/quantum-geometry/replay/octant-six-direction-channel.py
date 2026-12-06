"""Check a six-direction algebraic cubature for the positive octant with python-flint.

Each of two four-node rules realizes a rational cross moment. They share two
nodes, so mixing the rules changes the cross moment while retaining six nodes.
"""

from flint import arb, arb_series, ctx


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def variances(cross):
    # Covariance along g=(1,1,1)/sqrt(3) and in its orthogonal plane.
    return 2*cross - arb(5)/12, arb(1)/3 - cross


def shared_nodes(coordinate_sum, lower, upper):
    root3 = arb(3).sqrt()
    center = root3/2
    a1, b1 = variances(lower)
    a2, b2 = variances(upper)
    x = coordinate_sum/root3 - center
    z1, z2 = center + x, center - 4*a1*a2/x
    h1, h2 = (1 - z1*z1).sqrt(), (1 - z2*z2).sqrt()
    # In both inverse moment matrices, the two augmented nodes are orthogonal.
    cosine = -8*b1*b2/(h1*h2)
    sine = (1 - cosine*cosine).sqrt()
    c, s = 3/arb(10).sqrt(), -1/arb(10).sqrt()
    g = [1/root3]*3
    e = [1/arb(2).sqrt(), -1/arb(2).sqrt(), 0]
    f = [1/arb(6).sqrt(), 1/arb(6).sqrt(), -2/arb(6).sqrt()]

    def point(z, h, az_cos, az_sin):
        return [z*gi + h*(az_cos*ei + az_sin*fi) for gi, ei, fi in zip(g, e, f)]

    return point(z1, h1, c, s), point(z2, h2, c*cosine-s*sine, s*cosine+c*sine)


def four_point_rule(cross, shared):
    a, b = variances(cross)
    center = arb(3).sqrt()/2
    p, q = shared

    def weight(v):
        z = sum(v)/arb(3).sqrt()
        return 1/(1 + (z-center)**2/a + (1-z*z)/b)

    wp, wq = weight(p), weight(q)
    remaining = 1 - wp - wq
    mean = [(arb(1)/2 - wp*pi - wq*qi)/remaining for pi, qi in zip(p, q)]
    # Removing two inverse-moment-orthogonal nodes leaves a rank-two
    # augmented moment matrix, hence rank-one centered covariance. Its
    # first column spans the line supporting the two remaining nodes.
    direction = [(arb(1)/3 if i == 0 else cross) - wp*p[0]*p[i] - wq*q[0]*q[i]
                 - remaining*mean[0]*mean[i] for i in range(3)]
    norm = dot(direction, direction).sqrt()
    direction = [d/norm for d in direction]
    offset = dot(mean, direction)
    radius = (offset**2 + 1 - dot(mean, mean)).sqrt()
    left, right = -offset - radius, -offset + radius
    nodes = [[v + step*d for v, d in zip(mean, direction)] for step in (left, right)]
    weights = [remaining*right/(right-left), remaining*(-left)/(right-left)]
    return [p, q, *nodes], [wp, wq, *weights]


def six_point_rule(coordinate_sum):
    lower, upper = arb(53)/250, arb(17)/80
    shared = shared_nodes(coordinate_sum, lower, upper)
    p, wp = four_point_rule(lower, shared)
    q, wq = four_point_rule(upper, shared)
    mix = (2/(3*arb.pi()) - lower)/(upper - lower)
    assert 0 < mix < 1
    weights = [(1-mix)*wp[i] + mix*wq[i] for i in (0, 1)]
    weights.extend((1-mix)*w for w in wp[2:])
    weights.extend(mix*w for w in wq[2:])
    return p + q[2:], weights


def check():
    with ctx.workprec(192):
        center = arb(42)/25
        points, weights = six_point_rule(center)
        assert all(w > 0 for w in weights)
        assert all(c > arb(9)/100 for p in points for c in p)
        assert all(dot(p, p).contains(1) for p in points)
        for i in range(6):
            for j in range(i):
                diff = [a-b for a, b in zip(points[i], points[j])]
                assert dot(diff, diff) > 0

        # Check the precision of the numerical replay separately from the
        # exact rank-two construction above. Include the constant moment.
        augmented = [[1, *v] for v in points]
        for i in range(4):
            for j in range(i+1):
                value = sum(w*v[i]*v[j] for w, v in zip(weights, augmented))
                if i == j == 0:
                    target = arb(1)
                elif j == 0:
                    target = arb(1)/2
                elif i == j:
                    target = arb(1)/3
                else:
                    target = 2/(3*arb.pi())
                residual = value - target
                assert residual.contains(0) and abs(residual) < arb(2)**-135

        # Interval Taylor coefficients enclose the values and first
        # derivatives everywhere in the stated parameter interval.
        parameter = arb_series([arb("1.68 +/- 1e-10"), 1], prec=2)
        moving, moving_weights = six_point_rule(parameter)
        assert all(w[0] > 0 for w in moving_weights)
        for i, point in enumerate(moving, 1):
            assert all(x[0] > arb(9)/100 for x in point)
            latitude = sum(point)
            assert abs(latitude[1]) > arb(1)/100
            print(f"node {i}: sum={latitude[0].str(7)}, derivative={latitude[1].str(7)}")
        print("Six distinct interior directions reproduce all ten augmented moments.")


if __name__ == "__main__":
    check()
