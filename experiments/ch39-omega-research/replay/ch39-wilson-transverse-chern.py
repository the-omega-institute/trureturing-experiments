"""第 39 枚实钟的横截 Wilson 闭隙点与自由右手谱隙。"""

from pathlib import Path
from runpy import run_path
from flint import acb, acb_mat, arb, arb_mat, ctx

ctx.prec = 192
source = run_path(str(Path(__file__).with_name("ch39-weyl-full-clock-endpoint.py")))
_, forward = source["transport"](39)
words = [
    [-(A[0, 1] + A[1, 0]).imag, -(A[0, 1] - A[1, 0]).real,
     -(A[0, 0] - A[1, 1]).imag, -(A[0, 0] + A[1, 1]).real]
    for A in forward
]
r5 = arb(5).sqrt()
steps = [[1, 1, 1, -1/r5], [1, -1, -1, -1/r5],
         [-1, 1, -1, -1/r5], [-1, -1, 1, -1/r5], [0, 0, 0, 4/r5]]
mass = arb_mat([[0]*4 for _ in range(4)] + [[0, 0, 0, arb(61)/40]])
fixed = arb("-1.4154459330")
pivot = (0, 2, 4)

def chain(j, s, c):
    kinetic, wilson = [c, c, c, s], [s, s, s, -c]
    return arb_mat(
        [[entry * weight * g / 2 for entry, weight in zip(words[j], kinetic)]
         for g in steps[j]]
        + [[entry * weight for entry, weight in zip(words[j], wilson)]]
    )

def minor(matrix, extra):
    rows = matrix.tolist()
    return arb_mat([rows[i] for i in (*pivot, extra)])

def det_derivative(matrix, derivative):
    rows, changes = matrix.tolist(), derivative.tolist()
    return sum(arb_mat(rows[:i] + [changes[i]] + rows[i+1:]).det()
               for i in range(4))

def evaluate(point, fourth=fixed):
    phases = [*point, fourth, -sum(point) - fourth]
    terms = [chain(j, k.sin(), k.cos()) for j, k in enumerate(phases)]
    derivatives = [chain(j, k.cos(), -k.sin()) for j, k in enumerate(phases)]
    M = mass + sum(terms, arb_mat(5, 4))
    gram = M.transpose() * M
    G = arb_mat([row[:3] for row in gram.tolist()[:3]])
    cross = [gram[i, 3] for i in range(3)]
    S = gram.trace()
    e2 = (G.trace()**2 - (G*G).trace())/2
    f = S**2 - 4*(sum(x*x for x in cross) + e2)
    value = arb_mat([[minor(M, 1).det()], [minor(M, 3).det()], [f]])
    columns = []
    for j in range(3):
        dM = derivatives[j] - derivatives[4]
        product = M.transpose() * dM
        dg = product + product.transpose()
        dG = arb_mat([row[:3] for row in dg.tolist()[:3]])
        df = 2*S*dg.trace() - 4*(
            2*sum(cross[i]*dg[i, 3] for i in range(3))
            + G.trace()*dG.trace() - (G*dG).trace()
        )
        columns.append([
            det_derivative(minor(M, i), minor(dM, i)) for i in (1, 3)
        ] + [df])
    rows = M.tolist()
    pivot_det = arb_mat([rows[i][:3] for i in pivot]).det()
    return value, arb_mat(columns).transpose(), pivot_det

def norm(matrix):
    return max(sum(abs(x).upper() for x in row).upper()
               for row in matrix.tolist())

def check_reconstruction():
    """逐链比较余弦、正弦与常数项，覆盖全部动量。"""
    eye, kron, adj = source["eye"], source["kron"], source["adj"]
    pauli = [
        acb_mat([[0, 1], [1, 0]]),
        acb_mat([[0, -1j], [1j, 0]]),
        acb_mat([[1, 0], [0, -1]]),
    ]
    chirality = acb_mat([
        [int(i == j) * (1 if i < 2 else -1) for j in range(4)]
        for i in range(4)
    ])
    imaginary = acb(0, 1)
    gammas = []
    for upper in [imaginary * p for p in pauli] + [eye(2)]:
        gamma = acb_mat(4, 4)
        for i in range(2):
            for j in range(2):
                gamma[i, j + 2] = upper[i, j]
                gamma[j + 2, i] = upper[i, j].conjugate()
        gammas.append(imaginary * chirality * gamma)
    gammas.append(chirality)

    def reconstruct(coefficients):
        matrix = acb_mat(8, 8)
        for gamma, row in zip(gammas, coefficients.tolist()):
            color = sum((value * p for value, p in zip(row, pauli + [eye(2)])),
                        acb_mat(2, 2))
            matrix += kron(gamma, color)
        return matrix

    original, hops = source["transport"](39)
    errors = [source["norm"](reconstruct(mass) - original)]
    for j, hop in enumerate(hops):
        cosine, sine = hop + adj(hop), imaginary * (hop - adj(hop))
        errors.append(source["norm"](reconstruct(chain(j, 0, 1)) - cosine))
        errors.append(source["norm"](reconstruct(chain(j, 1, 0)) - sine))
    assert max(errors) < arb("1e-50")


def verify():
    center = list(map(arb, ("-1.4586340218", "-1.1293491793", "-1.0529725677")))
    radius = arb("1e-8")
    value, jacobian, _ = evaluate(center)
    Z = jacobian.inv().mid()
    _, box_jacobian, pivot_det = evaluate([x + arb(0, radius) for x in center])
    I = arb_mat([[int(i == j) for j in range(3)] for i in range(3)])
    q, shift = norm(I - Z*box_jacobian), norm(Z*value)
    assert abs(pivot_det) > arb("0.00030397") and abs(Z.det()) > 0
    assert q < arb("7.55e-5") and shift < arb("3.47e-11")
    assert shift + q*radius < radius
    assert shift/(1-q) < arb("3.48e-11")
    assert arb(3).sqrt()*arb("3.48e-11") < radius/2
    box = [x+arb(0,radius) for x in center]
    phases = [*box,fixed,-sum(box)-fixed]
    v = [k.sin() for k in phases]
    mean = sum(v)/5
    w = arb(61)/40-sum(k.cos() for k in phases)
    gap2 = w*w+sum((s-mean)*(s-mean) for s in v)
    assert gap2.is_finite() and gap2.sqrt() > arb("0.10736")
    check_reconstruction()
    print("三维闭隙盒：收缩率上界、中心校正上界与主子式",q.str(12),shift.str(12),pivot_det.str(12))
    print("整个横截球内的自由 Wilson 谱隙下界",gap2.sqrt().lower().str(12))


if __name__ == "__main__":
    verify()
