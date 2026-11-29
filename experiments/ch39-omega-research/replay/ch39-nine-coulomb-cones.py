"""三十三枚实际零点间九个受保护交叉的独立高度盒与相对拓扑荷。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

height_model = run_path(str(Path(__file__).with_name("ch39-coulomb-height-derivative.py")))
edge = height_model["edge"]
centers = {
    2346321:"1310647.401863391702",
    2346323:"1310648.270505290612",
    2346324:"1310648.748413600939",
    2346333:"1310653.796698212595",
    2346334:"1310654.014326471078",
    2346336:"1310655.094963910475",
    2346338:"1310655.813295694347",
    2346340:"1310656.844450398737",
    2346343:"1310658.914126391192",
}


def verify_crossings(locations):
    ctx.prec = 160
    pub, basis = edge["pub"],edge["F"]
    adj, norm = edge["adj"],edge["norm"]
    first_floor = arb(".35")
    signs = []
    for n, text in locations:
        center = arb(text)
        width = arb("2e-11")
        a,b = center-width,center+width
        assert acb.zeta_zero(n).imag < a < b < acb.zeta_zero(n+1).imag
        box = a.union(b)
        matrices = pub["full_blocks"](box,basis)
        middle = pub["full_blocks"](center,basis)
        vectors = [edge["seed"](middle[k]) for k in (1,2)]
        assert all(edge["below"](M,first_floor) == 1 for M in matrices[1:])
        bounds = [edge["enclosure"](M,v,first_floor) for M,v in zip(matrices[1:],vectors)]
        assert edge["below"](matrices[0],max(E.upper() for E,_ in bounds)+arb(".0099")) == 0
        slopes = []
        rate = height_model["height_derivative"](box)
        for k,(v,(_,err)) in enumerate(zip(vectors,bounds),start=1):
            expectation = (adj(v)*rate[k]*v)[0,0].real
            slopes.append(expectation+arb(0,(2*err*norm(rate[k])).upper()))
        slope = slopes[0]-slopes[1]
        assert abs(slope) > 0
        sign = 1 if slope > 0 else -1
        for h, direction in ((a,-sign),(b,sign)):
            endpoint = pub["full_blocks"](h,basis)
            energies = [edge["enclosure"](M,edge["seed"](M),first_floor)[0] for M in endpoint[1:]]
            assert direction*(energies[0]-energies[1]) > 0
        full = edge["electric_response"](box,None,[pub["sectors"][1]+pub["sectors"][2]])
        off = acb_mat([[full[i,j+9] for j in range(9)] for i in range(9)])
        error = (bounds[0][1]+bounds[1][1])*norm(off)
        interaction = abs((adj(vectors[0])*off*vectors[1])[0,0])+arb(0,error.upper())
        jac = abs(slope)*arb(3).sqrt()*interaction**2/4
        assert interaction > 0 and jac > 0
        print(n, slope.str(6), interaction.str(6), jac.str(6))
        signs.append(sign)
    return signs


def verify():
    assert verify_crossings(centers.items()) == [-1,1,-1,1,-1,1,-1,1,-1]


if __name__ == "__main__":
    verify()
