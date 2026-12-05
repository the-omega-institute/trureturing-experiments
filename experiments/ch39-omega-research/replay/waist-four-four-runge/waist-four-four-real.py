"""Verify a common real transport interval of matched four-edge waist suffixes."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


CASES = (
    (Q(3, 14), -1, ("-0.7588849566050414", "-1.033976635361065")),
    (Q(3, 14), 1, ("-1.219877967189888", "0.7148465614620995")),
    (Q(1, 3), -1, ("-1.108785170170453", "-1.3015415125845131")),
    (Q(1, 3), 1, ("-1.1087851701704445", "1.3015415125845051")),
)


def certify(first, mounting, centers, inputs, tau_center=0, tau_radius="5e-12",
            cosine_gap=Q(1, 5)):
    exact, enclosure = inputs
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    Variable, linear = enclosure["Variable"], enclosure["linear"]
    ca, sa = circle(Q(1, 18))
    cb, sb = circle(Q(1, 21))
    cg, sg = circle(Q(11, 24))
    start, penultimate, end = (ca, 0, sa), (cb, sb, 0), (cb*cg, sb*cg, sg)
    overlap = dot(start, end)
    first_departure = (sa, 0, -ca)
    first_arrival = scale(1/sg, add(scale(cg, end), scale(-1, penultimate)))
    original_length_cosine = (ca*cb-sa*sb)*cg-(sa*cb+ca*sb)*sg
    last = Q(1, 3) if first == Q(3, 14) else Q(3, 14)
    cp, sp = circle(first)
    cq, sq = circle(last)
    joint = scale(
        1/(1-overlap**2),
        add(add(scale(cp-overlap*cq, start), scale(cq-overlap*cp, end)),
            scale(-mounting*(overlap-original_length_cosine), cross(start, end))),
    )
    other_departure = scale(1/sp, add(joint, scale(-cp, start)))
    other_arrival = scale(1/sq, add(scale(cq, end), scale(-1, joint)))
    reflected_endpoint = add(
        scale(overlap, end),
        scale(-mounting, add(scale(dot(first_arrival, start), cross(end, other_arrival)),
                             scale(dot(cross(end, first_arrival), start), other_arrival))),
    )
    direct_axis = cross(start, end)

    def fixed(vector):
        return tuple(Variable(arb(Q(value).numerator)/Q(value).denominator) for value in vector)

    A, D, E, axis = map(fixed, (start, end, reflected_endpoint, direct_axis))
    direct_numerator = (1+dot(A,D), *axis)

    def controls(incoming):
        direction = cross(start, incoming)
        target = add(add(scale(overlap, incoming), cross(direct_axis, incoming)),
                     scale(dot(direct_axis, incoming)/(1+overlap), direct_axis))
        return fixed(direction), fixed(target)

    arm_controls = controls(first_departure), controls(other_departure)
    if tau_center:
        tangent = add(add(scale(overlap, first_departure), cross(direct_axis, first_departure)),
                      scale(dot(direct_axis, first_departure)/(1+overlap), direct_axis))
        cosine, sine = circle(Q(tau_center))
        terminal = add(scale(cosine, tangent), scale(sine, cross(end, tangent)))
        difference = add(start, scale(-1, end))
        reflected = add(other_departure, scale(-2*dot(difference, other_departure)
                                               /dot(difference, difference), difference))
        assert abs(dot(terminal, cross(end, reflected))) < 1

    def path(first_angle, direction, target):
        Y = linear(first_angle.cos(), A, first_angle.sin(), direction)
        T1 = linear(-first_angle.sin(), A, first_angle.cos(), direction)
        m, n = dot(T1, D), dot(T1, target)
        assert not m.value.contains(0)
        sign = 1 if m.value > 0 else -1
        size = (m*m+n*n).sqrt()
        cosine, sine = sign*m/size, -sign*n/size
        W = linear(cosine, D, -sine, target)
        T4 = linear(sine, D, cosine, target)
        Z = cross(T1,T4)
        if dot(Y,Z).value < 0:
            Z = scale(-1,Z)
        assert dot(Y,Z).value > 0
        return A,Y,Z,W,D

    def spin_numerator(points):
        scalar, vector = Variable(arb(1)), fixed((0, 0, 0))
        for a,b in zip(points,points[1:]):
            part, axis = 1+dot(a,b), cross(a,b)
            scalar, vector = (part*scalar-dot(axis,vector),
                              add(linear(part,vector,scalar,axis),cross(axis,vector)))
        return scalar,*vector

    def evaluate(a, b, tau, verify_geometry=False):
        cayley = Variable(tau)
        sine = 2*cayley/(1+cayley*cayley)
        cosine = (1-cayley*cayley)/(1+cayley*cayley)
        direct_scalar, direct_vector = direct_numerator[0], direct_numerator[1:]
        turn_vector = scale(cayley, D)
        spin_reference = (
            direct_scalar-dot(turn_vector, direct_vector),
            *add(add(direct_vector, scale(direct_scalar, turn_vector)),
                 cross(turn_vector, direct_vector)),
        )
        products, angles, third_cosines = [], [], []
        for angle, (direction, target) in zip((a, b), arm_controls, strict=True):
            rotated_target = linear(cosine, target, sine, cross(D, target))
            points = path(angle, direction, rotated_target)
            edges = [dot(u,v) for u,v in zip(points,points[1:])]
            assert all(0 < edge.value < 1 for edge in edges)
            product = Variable(arb(1))
            for edge in edges:
                product *= edge
            products.append(product)
            angles.append(sum(edge.acos() for edge in edges))
            if verify_geometry:
                assert all(dot(E,point).value > 0 for point in points)
                # The reference and candidate carry the same terminal line.
                # A positive dot selects the same directed lift.
                assert dot(spin_numerator(points), spin_reference).value > 0
                third_cosines.append(edges[2].value)
        if verify_geometry:
            assert abs((angles[0]-angles[1]).value) < 1
            assert abs(third_cosines[1]-third_cosines[0]) > (
                arb(cosine_gap.numerator)/cosine_gap.denominator
            )
        return products[0]-products[1],angles[0]-angles[1]

    a,b = (arb(center).mid() for center in centers)
    radius = arb("1e-8")
    tau_center = Q(tau_center)
    center_transport = arb(tau_center.numerator)/tau_center.denominator
    center_vars = Variable(a,arb(1),arb(0)), Variable(b,arb(0),arb(1))
    f,g = evaluate(*center_vars, center_transport)
    determinant = f.da*g.db-f.db*g.da
    assert not determinant.contains(0)
    inverse = tuple(tuple(value.mid() for value in row) for row in (
        (g.db/determinant,-f.db/determinant),(-g.da/determinant,f.da/determinant)))
    assert not (inverse[0][0]*inverse[1][1]-inverse[0][1]*inverse[1][0]).contains(0)
    tau = center_transport + arb(0, tau_radius)
    f_center, g_center = evaluate(*center_vars, tau)
    f_box,g_box = evaluate(Variable(a+arb(0,radius),arb(1),arb(0)),
                           Variable(b+arb(0,radius),arb(0),arb(1)),tau,verify_geometry=True)
    columns = (f_box.da,g_box.da), (f_box.db,g_box.db)
    if tau_center == Q(-121, 315):
        assert abs(f_box.da)+abs(f_box.db) < 2
        assert abs(g_box.da)+abs(g_box.db) < 2
    for index,row in enumerate(inverse):
        displacement = abs(dot(row,(f_center.value,g_center.value)))
        contraction = sum(abs(int(index==j)-dot(row,column))
                          for j,column in enumerate(columns))
        assert displacement+contraction*radius < radius
        if tau_center == Q(-121, 315):
            assert contraction < arb(1)/10000
            assert sum(map(abs, row)) < arb(65)/4
    print(f"{first}, {mounting:+d}: verified the common transport centered on "
          f"tau={tau_center} with radius {tau_radius}.")


if __name__ == "__main__":
    ctx.prec = 160
    here = Path(__file__).parent
    inputs = (run_path(str(here/"waist-right-loop-correction.py")),
              run_path(str(here/"waist-four-three-real.py")))
    for case in CASES:
        certify(*case,inputs)
    certify(Q(1, 3), -1, (
        "-1.10325604403432170153142082341110723382286268568405281232",
        "-1.29771897738141526753338903037642244465000620065071884580",
    ), inputs, tau_center=Q(1, 1000))
    certify(Q(1, 3), -1, ("-0.8304223582652231", "0.5374699289354795"), inputs,
            tau_center=Q(-121, 315), tau_radius="0", cosine_gap=Q(1, 10))
