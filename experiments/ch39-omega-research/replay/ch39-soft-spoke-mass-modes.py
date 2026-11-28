"""用质量多项式及全钟相位系数界检验三条软边的高度众数。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

law = run_path(str(Path(__file__).with_name("ch39-soft-spoke-height-law.py")))
shell = law["shell"]
geo, soft = shell["geo"], shell["soft"]


def determinant_polynomial(laplacian, charge):
    """Coefficients of det(MI + L) in ascending order in M."""
    values = list((-laplacian).charpoly())
    assert len(values) == 20 and all(c.imag.contains(0) for c in values)
    coefficients = [c.real for c in values]
    if charge == 0:
        # Each neutral incidence row annihilates the constant vector.
        assert coefficients[0].contains(0)
        coefficients[0] = arb(0)
    return arb_poly(coefficients)


def totals(full, old, charges, pairs, counts):
    def products(blocks):
        return {r: prod(blocks[q] for q in qs) for r, qs in charges.items()}
    f, o = products(full), products(old)
    differences = {r: f[r]-o[r] for r in charges}
    union = sum(c * (f[r]*f[s] - o[r]*o[s]) for (r,s),c in zip(pairs,counts,strict=True))
    intersection = sum(c*differences[r]*differences[s] for (r,s),c in zip(pairs,counts,strict=True))
    return union,intersection


def height_weight(height, marked, charges, pairs, counts, all_charges, deficit):
    phases = geo["phases"](height)
    delta = deficit(height)
    full, old = {}, {}
    for q in all_charges:
        matrix = shell["laplacian"](q,height,phases=phases)
        old[q] = determinant_polynomial(matrix,q)
        full[q] = determinant_polynomial(matrix + delta*marked,q)
    return totals(full,old,charges,pairs,counts)


def fourier_ceiling(charge, marked, roots, transform):
    base = acb_mat(19,19)
    clock_edges = []
    pole = soft["pole"]
    for i,j,d,z in geo["edges"]:
        base[i,i] += 1
        base[j,j] += 1
        phase = acb(1) if pole in (i,j) else z**charge
        if charge and d in (724,804) and pole not in (i,j):
            clock_edges.append((i,j,d,phase))
        else:
            base[i,j],base[j,i] = -phase,-phase.conjugate()

    def sample(x,y):
        for i,j,d,phase in clock_edges:
            v = phase * (x if d == 724 else y)
            base[i,j],base[j,i] = -v,-v.conjugate()
        full = determinant_polynomial(base,charge)
        # Rank three makes interpolation in conductance at 0,1,2,3 exact.
        derivative = (6*determinant_polynomial(base+marked,charge) - 3*full
                      - 2*determinant_polynomial(base-marked,charge)
                      - determinant_polynomial(base+2*marked,charge)) * (arb(1)/6)
        assert derivative[19].contains(0)
        return full, arb_poly(list(derivative)[:19])

    if charge == 0:
        return sample(1,1)
    grid = [[sample(x,y) for y in roots] for x in roots]
    bounds = []
    for index, size in enumerate((20,19)):
        coefficients = []
        for k in range(size):
            samples = acb_mat([[v[index][k] for v in row] for row in grid])
            transformed = transform*samples*transform
            coefficients.append((sum(abs(v) for v in transformed.entries())/169).upper())
        bounds.append(arb_poly(coefficients))
    return bounds


def response_ceiling(marked, charges, pairs, counts, all_charges):
    roots = [acb(0,2*arb.pi()*i/13).exp() for i in range(13)]
    transform = acb_mat([[roots[-i*j % 13] for i in range(13)] for j in range(13)])
    bounds = {q: fourier_ceiling(q,marked,roots,transform) for q in all_charges}
    full = {r: prod(bounds[q][0] for q in qs) for r,qs in charges.items()}
    slope = {r: sum(bounds[q][1]*prod(bounds[v][0] for j,v in enumerate(qs) if j != i)
                    for i,q in enumerate(qs)) for r,qs in charges.items()}
    union = sum(c*(full[r]*slope[s] + slope[r]*full[s]) for (r,s),c in zip(pairs,counts,strict=True))
    intersection = sum(c*slope[r]*slope[s] for (r,s),c in zip(pairs,counts,strict=True))
    return union,intersection


def verify():
    ctx.prec = 192
    _, marked, pairs, charges, counts = law["configuration"]()
    all_charges = sorted({q for qs in charges.values() for q in qs})
    eps = arb(23)/(25*2**20)
    alpha = soft["point"]["study"]["offset"]
    def deficit(h):
        return eps/(h*h + alpha)
    def weight(h):
        return height_weight(h,marked,charges,pairs,counts,all_charges,deficit)

    heights = [z.imag for z in acb.zeta_zeros(1,4352)]
    assert len(heights) == 4352 and heights[0] > 0
    assert all(a < b for a,b in zip(heights,heights[1:]))
    first = [weight(h) for h in heights[:3]]
    # Coefficient signs in ascending powers. One sign change gives at most
    # one positive real root counting multiplicity (Descartes).
    comparisons = ((0,2,3,78,"1.80267818632","1.80267818634"),
                   (0,1,3,114,"2.95408534055","2.95408534057"),
                   (0,1,2,131,"3.56720510585","3.56720510587"),
                   (1,2,3,48,"1.00622740991","1.00622740993"),
                   (1,1,3,70,"1.56968223127","1.56968223129"),
                   (1,1,2,81,"1.88434244552","1.88434244554"))
    labels = ("至少一份","两份均有")
    for event,i,j,k,lo,hi in comparisons:
        difference = first[i-1][event] - first[j-1][event]
        assert difference.degree() == 569-event
        assert all(c < 0 for c in list(difference)[:k])
        assert all(c > 0 for c in list(difference)[k:])
        assert difference(arb(lo)) < 0 < difference(arb(hi))
        print(f"{labels[event]}软边删除，第{i}、{j}枚唯一正质量交点在 ({lo}, {hi})",flush=True)

    for index,h in enumerate(heights[3:],4):
        for event,value in enumerate(weight(h)):
            difference = first[2][event] - value
            assert difference.degree() == 569-event and all(c > 0 for c in difference), (event,index)

    upper = response_ceiling(marked,charges,pairs,counts,all_charges)
    for event,envelope in enumerate(upper):
        assert envelope.degree() == 569-event
        power = event+1
        margin = first[2][event] - deficit(heights[-1])**power*envelope
        assert margin.degree() == 569-event and all(c > 0 for c in margin)
        ratio = max((envelope[k]/first[2][event][k]).upper() for k in range(len(envelope)))
        critical = (eps*ratio.root(power)-alpha).sqrt()
        print(labels[event],"逐系数尾界的充分高度、已复算末端高度",
              critical.str(12),heights[-1].str(12))


if __name__ == "__main__":
    verify()
