"""三组三角形、原双钟全相位上的荷响应与中性矢量阈值。"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpz_mat


def verify():
    ctx.prec = 224
    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    model, geo = chiral["model"], chiral["geo"]
    u = chiral["arc"]["first_arc"]()
    R = (geo["theta"](804)/geo["theta"](12))**2
    L = (arb("1e13")/model["mz"]).log()
    ref = R*(-2*L).exp()
    pole, boundary = chiral["soft"]["pole"], chiral["boundary_sites"]()
    inside = [i for i in range(19) if i not in boundary]
    blocks = ((0,2,9),(1,3,15),(4,5,16))
    sites = geo["sites"]
    cyclic = [sites.index((y,z,x)) for x,y,z in sites]
    groups = {i:k for k,tri in enumerate(blocks,1) for i in tri}
    assert all({cyclic[i] for i in tri} in [set(t) for t in blocks] for tri in blocks)
    assert set(groups).isdisjoint([pole,*boundary])

    denominator = 65536
    flat = fmpz_mat(19,19)
    edge_data = []
    rows, cols = Counter(), Counter()
    for i,j,dist,z in geo["edges"]:
        weight = denominator if groups.get(i) == groups.get(j) else 1
        flat[i,i] += weight
        flat[j,j] += weight
        flat[i,j] -= weight
        flat[j,i] -= weight
        edge_data.append((i,j,dist,z,arb(weight)/denominator))
        if dist in (724,804):
            assert weight == 1 and pole not in (i,j)
            assert (i in boundary) != (j in boundary)
            a,b = (j,i) if i in boundary else (i,j)
            rows[a] += 1
            cols[b] += 1
    assert len(edge_data) == 135 and sum(rows.values()) == 12
    assert max(rows.values()) == 2 and max(cols.values()) == 4
    assert all(pair in {(i,j) for i,j,_,_,_ in edge_data}
               for tri in blocks for pair in combinations(tri,2))

    def spectrum(matrix,scale,drop_zero=False):
        values = []
        for x,k in matrix.charpoly().complex_roots():
            if drop_zero and x == 0:
                continue
            assert x.imag.contains(0) and x.real > 0
            values.extend([x.real/scale]*k)
        return values

    square = flat*flat
    flat_fermions = spectrum(fmpz_mat([[square[i,j] for j in inside] for i in inside]),denominator**2)
    vectors = spectrum(flat,denominator,True)
    assert len(flat_fermions) == 16 and len(vectors) == 18

    def singular_values(q,clock1,clock2):
        mat = acb_mat(19,19)
        for i,j,dist,z,weight in edge_data:
            phase = acb(1) if pole in (i,j) else z**q*{724:clock1,804:clock2}.get(dist,1)
            mat[i,i] += weight
            mat[j,j] += weight
            mat[i,j] -= weight*phase
            mat[j,i] -= weight*phase.conjugate()
        return [x.sqrt() for x in chiral["high_squares"](mat,boundary)]

    def response(q,singular,radius):
        scale = 1/u if q in (1,3) else u
        def total(squares):
            masses = [scale*x for x in squares]
            raw = sum(model["sheet"](x,R,False) for x in masses)
            correction = sum(ref/(8*x) for x in masses)
            return raw-arb(0).union(correction.upper())
        assert min(x.lower() for x in singular) > radius
        lo = total([(x+radius)**2 for x in singular])
        hi = total([(x-radius)**2 for x in singular])
        return lo.union(hi)-total(flat_fermions)

    # All twelve clock edges touch a deleted row and a retained row. Each
    # contributes one varying entry to the rectangular mass block.
    ball = arb(8).sqrt()/denominator
    limits = {q:response(q,singular_values(q,0,0),ball) for q in model["charges"]}
    assert all(x > -arb("8.031") and x < 0 for x in limits.values())
    # Recenter the charge-one block on arcs of width 2*pi/8 in each clock.
    roots = [acb(0,2*arb.pi()*j/8).exp() for j in range(8)]
    radius = 2*(arb.pi()/16).sin()*ball
    one = min(response(1,singular_values(1,a,b),radius).lower() for a in roots for b in roots)
    assert one-limits[6].upper() > arb("6.838")

    V = sum(model["sheet"](u*x,R,True)-ref/(8*u*x) for x in vectors)
    assert V > arb("19.19216")
    def P(row):
        return -(115*row[0]-333*row[1]+218*row[2])/arb(218)
    p = [P(w)/arb.pi() for w in model["weyl"]]
    a = [(w[1]-w[0])/arb.pi() for w in model["weyl"]]
    r = sum(c for c in a if c>0)/sum(c for c in p if c>0)
    residual = [aa-r*pp for aa,pp in zip(a,p,strict=True)]
    g = (14-r*7*P((0,2,3)))/(4*arb.pi())
    Y, W = arb("127.930")*3*(1-arb(".23129"))/5, arb("127.930")*arb(".23129")
    Amax = P((Y,W,0))-1/arb(".1189")
    b = (model["beta"][0]-model["beta"][1])/(2*arb.pi())
    required = (g*V-Y+W-r*Amax+b*L)/sum(c for c in residual if c>0)
    assert required > arb("115.45")
    print("全部双钟相位的实得极差界",one-limits[6].upper(),arb("8.031"))
    print("中性矢量暴露量下界、双窗所需极差下界",V.str(12),required.str(12))

    for n,low,high in ((1,"7.11326","7.11327"),(11431,"7.16192","7.16193"),
                        (2346312,"7.14328","7.14329")):
        phase = geo["phases"](acb.zeta_zero(n).imag)
        actual = {q:response(q,singular_values(q,phase[724]**q,phase[804]**q),arb(0))
                  for q in model["charges"]}
        assert all(actual[6] < actual[q] < actual[1] for q in (2,3,4))
        spread = actual[1]-actual[6]
        assert arb(low) < spread < arb(high)
        print("实际零点及五荷响应极差",n,spread.str(12))


if __name__ == "__main__":
    verify()
