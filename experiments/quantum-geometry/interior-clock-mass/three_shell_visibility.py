"""ADM load and four-fringe sign for three fixed proper-mass spherical shells."""
from decimal import Decimal as D, localcontext
from itertools import combinations


RADII = tuple(map(D, (8, 12, 20)))
BRANCHES = ((1, ".4"), (2, ".4"), (1, ".9"), (2, ".9"))


def shell_chain(central, outer, radii):
    mass = D(central)
    loads = []
    for r, u in zip(radii, map(D, (".5", ".8", outer))):
        f = (1-2*mass/r).sqrt()
        z = f-u/r
        assert z > 0
        slope = (u*mass/f + u*u/2)/r**2
        pressure_ratio = (1/(f*z)-1)/4
        assert 0 < pressure_ratio < 1
        assert abs(slope - z*2*u*pressure_ratio/r) < D("1e-60")
        loads = [x*z/f for x in loads]+[-slope]
        mass = r*(1-z*z)/2
    return mass, loads


def difference(a, b):
    return [x-y for x, y in zip(a,b)]


def dot(a, b):
    return sum(x*y for x, y in zip(a,b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def inverse(matrix):
    a,b,c = matrix
    cofactors = (cross(b,c), cross(c,a), cross(a,b))
    determinant = dot(a,cofactors[0])
    return [[x/determinant for x in row] for row in zip(*cofactors)]


def multiply(a, b):
    return [[dot(row,col) for col in zip(*b)] for row in a]


def largest_eigenvalue(matrix):
    vector = (D(1), D(0), D(0))
    for _ in range(50):
        product = [dot(row,vector) for row in matrix]
        norm = dot(product,product).sqrt()
        vector = [x/norm for x in product]
    product = [dot(row,vector) for row in matrix]
    value = dot(product,vector)
    assert max(abs(x-value*y) for x,y in zip(product,vector)) < D("1e-24")*value
    return value


def main():
    forces = []
    errors = []
    h = D("1e-18")
    for central, outer in BRANCHES:
        _, load = shell_chain(central,outer,RADII)
        forces.append(load)
        for k in range(3):
            high,low = list(RADII),list(RADII)
            high[k] += h
            low[k] -= h
            slope = (shell_chain(central,outer,high)[0]-shell_chain(central,outer,low)[0])/(2*h)
            errors.append(abs(load[k]+slope))
    assert max(errors) < D("1e-35")
    for label,force in zip(("00","10","01","11"),forces):
        print(label, *(f"{x:.10f}" for x in force))
    print(f"Maximum load error against central differences: {max(errors):.3E}")

    a,b,c = [difference(f,forces[0]) for f in forces[1:]]
    det = dot(a,cross(b,c))
    assert D("1.90811307866e-9") < det < D("1.90811307867e-9")
    opposite = difference(forces[3],forces[1])
    products = [x*y for x,y in zip(b,opposite)]
    assert min(products) > 0
    cosine = dot(b,opposite)/(dot(b,b)*dot(opposite,opposite)).sqrt()
    print(f"Edge determinant {det:.12E}, opposite-edge cosine {cosine:.12f}")
    print("Diagonal weights multiply", *(f"{x:.9E}" for x in products))

    ratios = [v/u for u,v in zip(b,opposite)]
    low,high = min(ratios),max(ratios)
    floor = 2*(low*high).sqrt()/(low+high)
    # Extremizing probability weights on the two endpoint ratios.
    probability_low = high/(low+high)
    first = probability_low*low + (1-probability_low)*high
    second = probability_low*low**2 + (1-probability_low)*high**2
    assert abs(first/second.sqrt()-floor) < D("1e-65")
    assert D(".96855") < floor < D(".96856")
    print(f"Sharp normalized diagonal-response floor {floor:.10f}")

    def log_loss(i,j):
        edge = difference(forces[i],forces[j])
        return dot(edge,edge)/2

    contrast = log_loss(2,1)+log_loss(0,3)-log_loss(2,3)-log_loss(0,1)
    assert abs(contrast-sum(products)) < D("1e-65")

    # E has the three anchored edges as columns. B makes all six squared lengths one.
    e_inverse = inverse(list(zip(a,b,c)))
    target = [[D(1) if i==j else D(".5") for j in range(3)] for i in range(3)]
    metric = multiply(list(zip(*e_inverse)),multiply(target,e_inverse))
    for i,j in combinations(range(4),2):
        edge = difference(forces[i],forces[j])
        assert abs(dot(edge,[dot(row,edge) for row in metric])-1) < D("1e-57")
    condition = largest_eigenvalue(metric)*largest_eigenvalue(inverse(metric))
    assert D("795975.46") < condition < D("795975.47")
    print(f"Equal-edge metric condition {condition:.6f}, amplitude-map condition {condition.sqrt():.6f}")


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 70
        main()
