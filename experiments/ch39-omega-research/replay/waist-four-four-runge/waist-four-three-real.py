"""Certify a real three-edge versus four-edge synchronized waist return."""

from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


CASES = (
    (Fraction(3, 14), -1, True, ("1.2865844728646474", "0.16676458192445603")),
    (Fraction(3, 14), -1, False, ("-0.6212713775942326", "0.19019851595927162")),
    (Fraction(3, 14), 1, True, ("-1.3720924842302924", "0.04654559283116328")),
    (Fraction(3, 14), 1, False, ("0.18595200951003263", "0.19227585288521995")),
    (Fraction(1, 3), -1, True, ("1.386958186504017", "0.12455104056061052")),
    (Fraction(1, 3), -1, False, ("-0.449625111519749", "0.22512953202936145")),
    (Fraction(1, 3), 1, True, ("-1.405430072060845", "0.060085227010818")),
    (Fraction(1, 3), 1, False, ("0.14971568167123564", "0.20292891518362985")),
)


@dataclass(frozen=True)
class Variable:
    value: arb
    da: arb = field(default_factory=arb)
    db: arb = field(default_factory=arb)

    @staticmethod
    def lift(value):
        return value if isinstance(value, Variable) else Variable(arb(value))

    def __add__(self, other):
        other = self.lift(other)
        return Variable(self.value + other.value, self.da + other.da, self.db + other.db)

    __radd__ = __add__

    def __neg__(self):
        return Variable(-self.value, -self.da, -self.db)

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return self.lift(other) + (-self)

    def __mul__(self, other):
        other = self.lift(other)
        return Variable(self.value * other.value,
                        self.da * other.value + self.value * other.da,
                        self.db * other.value + self.value * other.db)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.lift(other)
        inverse = 1 / other.value
        quotient = self.value * inverse
        return Variable(quotient, (self.da - quotient * other.da) * inverse,
                        (self.db - quotient * other.db) * inverse)

    def apply(self, value, derivative):
        return Variable(value, derivative * self.da, derivative * self.db)

    def sin(self):
        return self.apply(self.value.sin(), self.value.cos())

    def cos(self):
        return self.apply(self.value.cos(), -self.value.sin())

    def sqrt(self):
        root = self.value.sqrt()
        return self.apply(root, 1 / (2 * root))

    def acos(self):
        return self.apply(self.value.acos(), -1 / (1 - self.value**2).sqrt())


def linear(a, x, b, y):
    return tuple(a*u + b*v for u, v in zip(x,y))


def normalized_projection(x, u, coefficient_x, coefficient_u):
    norm = (coefficient_x * coefficient_x + coefficient_u * coefficient_u).sqrt()
    return linear(coefficient_x / norm, x, coefficient_u / norm, u)


def certify(first, mounting, original_three_arm, centers):
    ctx.prec = 160
    exact = run_path(str(Path(__file__).with_name("waist-independent-return.py")))
    add, scale, dot, cross = (exact[name] for name in ("add", "scale", "dot", "cross"))
    Q, cs = Fraction, exact["cosine_sine"]
    ca, sa = cs(Q(1,18))
    cb, sb = cs(Q(1,21))
    cg, sg = cs(Q(11,24))
    a, c, d = (ca, 0, sa), (cb, sb, 0), (cb*cg, sb*cg, sg)
    u3 = (sa, 0, -ca)
    v3 = scale(1/sg, add(scale(cg,d),scale(-1,c)))
    h = dot(a,d)
    total_cosine = (ca*cb-sa*sb)*cg-(sa*cb+ca*sb)*sg
    last = Q(1,3) if first == Q(3,14) else Q(3,14)
    cp, sp = cs(first)
    cq, sq = cs(last)
    x = scale(1/(1-h*h), add(add(scale(cp-h*cq,a), scale(cq-h*cp,d)),
                              scale(-mounting*(h-total_cosine),cross(a,d))))
    comparison_start = scale(1/sp,add(x,scale(-cp,a)))
    comparison_end = scale(1/sq,add(scale(cq,d),scale(-1,x)))

    def fixed(vector):
        return tuple(Variable(arb(Q(value).numerator) / Q(value).denominator)
                     for value in vector)

    incoming = (u3,comparison_start) if original_three_arm else (comparison_start,u3)
    A, D, U3, U4 = map(fixed, (a,d,*incoming))
    w3, w4 = cross(A,U3), cross(A,U4)
    V3, V1 = map(fixed, (v3,comparison_end))

    def reflect(point, end, arrival3, arrival1):
        tangent = add(scale(dot(arrival3,point),cross(end,arrival1)),
                      scale(dot(cross(end,arrival3),point),arrival1))
        return add(scale(dot(end,point),end),scale(-mounting,tangent))

    def transport(path, vector):
        for start, finish in zip(path,path[1:]):
            cosine, axis = dot(start,finish), cross(start,finish)
            vector = add(add(scale(cosine,vector),cross(axis,vector)),
                         scale(dot(axis,vector)/(1+cosine),axis))
        return vector

    def evaluate(alpha, beta, check_domain=False):
        Y3 = linear(alpha.cos(),A,alpha.sin(),w3)
        Z3 = normalized_projection(Y3,U3,dot(D,Y3),dot(D,U3))
        path3 = (A,Y3,Z3,D)
        p = transport(path3,U4)

        Y4 = linear(beta.cos(),A,beta.sin(),w4)
        T1 = linear(-beta.sin(),A,beta.cos(),w4)
        m, n = dot(T1,D), dot(T1,p)
        assert not m.value.contains(0)
        sign = -1 if m.value < 0 else 1
        norm = (m*m+n*n).sqrt()
        cosine, sine = sign*m/norm, -sign*n/norm
        W4 = linear(cosine,D,-sine,p)
        T4 = linear(sine,D,cosine,p)
        Z4 = cross(T1,T4)
        if dot(Y4,Z4).value < 0:
            Z4 = scale(-1,Z4)
        assert dot(Y4,Z4).value > 0
        path4 = (A,Y4,Z4,W4,D)
        angles, products = [], []
        for path in (path3,path4):
            edges = [dot(start,finish) for start,finish in zip(path,path[1:])]
            assert all(0 < edge.value < 1 for edge in edges)
            angles.append(sum(edge.acos() for edge in edges))
            product = Variable(arb(1))
            for edge in edges:
                product *= edge
            products.append(product)
            if check_domain:
                assert all(dot(A,reflect(point,D,V3,V1)).value > 0 for point in path)
        if check_domain:
            assert abs((angles[0] - angles[1]).value) < 1
            # The relative rotation fixes D and preserves its final tangent line.
            # A positive numerator dot excludes a half-turn and selects the same lift.
            def numerator(path):
                scalar, imaginary = Variable(arb(1)), fixed((0,0,0))
                for start, finish in zip(path,path[1:]):
                    real, vector = 1+dot(start,finish), cross(start,finish)
                    scalar, imaginary = (real*scalar-dot(vector,imaginary),
                                         add(linear(real,imaginary,scalar,vector),
                                             cross(vector,imaginary)))
                return (scalar,*imaginary)
            assert dot(numerator(path3),numerator(path4)).value > 0
        return products[0]-products[1], angles[0]-angles[1]

    center_a, center_b = (arb(center).mid() for center in centers)
    radius = arb("0.00000001")
    seed_a = Variable(center_a,arb(1),arb(0))
    seed_b = Variable(center_b,arb(0),arb(1))
    f,g = evaluate(seed_a,seed_b)
    determinant = f.da*g.db-f.db*g.da
    assert determinant != 0 and not determinant.contains(0)
    inverse = tuple(tuple(value.mid() for value in row) for row in (
        (g.db/determinant,-f.db/determinant),(-g.da/determinant,f.da/determinant)))
    assert not (inverse[0][0]*inverse[1][1]-inverse[0][1]*inverse[1][0]).contains(0)
    f_box,g_box = evaluate(Variable(center_a+arb(0,radius),arb(1),arb(0)),
                           Variable(center_b+arb(0,radius),arb(0),arb(1)),
                           check_domain=True)
    jacobian_columns = (f_box.da,g_box.da), (f_box.db,g_box.db)
    for index, row in enumerate(inverse):
        displacement = abs(dot(row,(f.value,g.value)))
        contraction = sum(abs(int(index==col)-dot(row,derivative))
                          for col,derivative in enumerate(jacobian_columns))
        assert displacement + contraction*radius < radius
    # Sample at a common exposure before either first corner.
    assert min(abs(center_a)-radius,abs(center_b)-radius) > arb(1)/64
    e = reflect(a,d,v3,comparison_end)
    sample_cosine, sample_sine = cs(Q(1,128))
    overlaps = []
    for center, tangent in zip((center_a,center_b),incoming):
        signed_w = scale(-1 if center < 0 else 1,cross(a,tangent))
        overlap = dot(e,a)*sample_cosine + dot(e,signed_w)*sample_sine
        assert Q(1,2) < overlap < 1
        overlaps.append(overlap)
    assert 60*sample_sine < 1
    chord_lower = Q(98,11)*abs(overlaps[0]-overlaps[1])
    assert chord_lower > Q(34,10000)
    print(f"Certified real 3+4 return with {first}, {mounting:+d}, "
          f"three-edge suffix on original {'three' if original_three_arm else 'two'}-edge departure. "
          f"Early critical-line chord lower bound: {float(chord_lower):.6f} (rounded).")


if __name__ == "__main__":
    for first, sign, original_three, centers in CASES:
        certify(first, sign, original_three, centers)
