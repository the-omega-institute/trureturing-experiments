"""原弧动能在整张环面上与三站静态作用的联合模式分裂。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat

inner = run_path(str(Path(__file__).with_name("ch39-inner-clock-mass-action.py")))
q = inner["q"]
J = (6,7,8)
REST = tuple(i for i in range(19) if i not in J)


def block(matrix, rows, cols):
    return acb_mat([[matrix[i,j] for j in cols] for i in rows])


def effective_modes(model, phase):
    stiffness = model["matrix"](0,phase)
    kinetic = acb_mat(19,19)
    for i in range(19):
        kinetic[i,i] = 1
    for i,j,d,g in model["edges"]:
        length = model["rho"]*model["theta"](d)
        kinetic[i,i] += length/3
        kinetic[j,j] += length/3
        kinetic[i,j] = length*g*phase.get(d,1)/6
        kinetic[j,i] = kinetic[i,j].conjugate()

    boundary = block(stiffness,REST,J)
    harmonic = block(stiffness,REST,REST).solve(boundary)
    extension = acb_mat(19,3)
    for j,i in enumerate(J):
        extension[i,j] = 1
    for i,site in enumerate(REST):
        for j in range(3):
            extension[site,j] = -harmonic[i,j]
    static = block(stiffness,J,J)-boundary.conjugate().transpose()*harmonic
    inertia = extension.conjugate().transpose()*kinetic*extension
    omega = acb(0,2*arb.pi()/3).exp()
    return [[sum(operator[0,j]*omega**(j*k) for j in range(3)).real for k in range(3)]
            for operator in (static,inertia)]


def verify():
    model, _, _ = inner["equal"]["shell"]()
    corners = ((1,1),(1,-1),(-1,1),(-1,-1))
    rows = []
    for z,w in corners:
        static, inertia = effective_modes(model,{724:acb(z),804:acb(w)})
        rows.append(static+inertia)
    hadamard = arb_mat([[1,z,w,z*w] for z,w in corners])
    full = hadamard.solve(arb_mat(rows)).transpose()
    coefficients = arb_mat([[full[i,j]-full[b,j] for j in range(4)]
                            for i,b in ((1,0),(2,0),(4,3),(5,3))])
    target = arb_mat([[1],[0],[0],[0]])
    certificate = coefficients.transpose().solve(target)
    bound = 1/sum(abs(x) for x in certificate.entries())
    assert bound > q(".14042315")
    print("静态和动能四个差量中至少一项的绝对值下界",bound.str(16))
    spans = [sum(abs(full[i,j]) for j in (1,2,3)) for i in range(6)]
    lower = [(full[i,0]-v).lower() for i,v in enumerate(spans)]
    upper = [(full[i,0]+v).upper() for i,v in enumerate(spans)]
    assert min(lower) > 0
    global_spread = (max(upper[:3])*max(upper[3:])/(min(lower[:3])*min(lower[3:]))).sqrt()
    print("整张环面上一阶归一动能的质量比上界",global_spread.str(12))
    assert global_spread < q("5.36")

    for height in range(36,44):
        phases = model["phases"](acb.zeta_zero(height).imag)
        static, inertia = effective_modes(model,phases)
        point = arb_mat([[1],[phases[724].real],[phases[804].real],
                         [(phases[724]*phases[804].conjugate()).real]])
        actual = [static[1]-static[0],static[2]-static[0],inertia[1]-inertia[0],inertia[2]-inertia[0]]
        assert all((a-b).contains(0) for a,b in zip(actual,(coefficients*point).entries()))
        kinetic_roots = [t/v for t,v in zip(static,inertia)]
        spread = (max(t.upper() for t in kinetic_roots)/min(t.lower() for t in kinetic_roots)).sqrt()
        assert spread < q("2.172")
        print(height,"归一动能的三个质量的最大比",spread.str(10))


if __name__ == "__main__":
    verify()
