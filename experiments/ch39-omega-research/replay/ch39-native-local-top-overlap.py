"""Verify absolute overlap bounds for the 19-site local vertex at zero #2852211511."""
import hashlib
import itertools
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

BASE = Path(__file__).resolve().parent
ORDINAL = 2_852_211_511
POLE = (17, 17, 17)
R = 867
ARITHMETIC = BASE / "ch39-outer-actual-zero-exact-gauge.json"
TARGET = BASE / "ch39-prime-two-top-uniqueness.json"


def load(path, digest):
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == digest
    return json.loads(raw)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def det(a, b, c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3] - b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


def theta(chord):
    return (1-arb(chord)/(2*R)).acos()


def hardy_z(t):
    phase = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    return (acb(0, phase).exp()*acb(arb(1)/2, t).zeta()).real


def arithmetic():
    rows = load(ARITHMETIC, "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616")
    source = rows["actual_zeros"][str(ORDINAL)]["arithmetic"]
    lo, hi = [arb(m)*arb(2)**e for m,e in source["height_dyadics"]]
    a,b = arb("1001884150.15625"), arb("1001884150.1875")
    assert all(v.is_exact() for v in (a,lo,hi,b)) and a < lo < hi < b
    assert source["strip_counts"] == [ORDINAL-1, ORDINAL]
    assert source["inner_hardy_signs"] == [-1,1]
    counts = (a.zeta_nzeros(), b.zeta_nzeros())
    assert all(count.is_exact() for count in counts) and counts == (ORDINAL-1, ORDINAL)
    assert hardy_z(lo) < 0 < hardy_z(hi)
    height = lo.union(hi)
    p = []
    for chord in (724,804):
        angle = (theta(chord)-theta(244))*height
        p.append(angle/(2*arb.pi()))
    u,d = p[0]-p[0].floor(), p[0]-p[1]+8_877_903
    assert arb("0.66082244122865152") < u < arb("0.66082244122865153")
    assert arb("9.34152325953e-8") < d < arb("9.34152325955e-8")
    return height, u, d, source


def target_band():
    data = load(TARGET, "b3e597caaf1efcf614a11f17d8a8a9fa1f7d33f10c49478781375b80ebeb55f8")
    assert data["ordinal"] == ORDINAL
    lo, hi = arb("0.862106278470"), arb("0.862106278474")
    assert lo < arb(data["reference_top_lower"]) < arb(data["reference_top_upper"]) < hi
    return lo,hi


def graph(height):
    outer = sorted(set(itertools.permutations((1,5,29))))
    inner = sorted(set(itertools.permutations((13,13,23))))
    marked = outer+inner
    sites = marked + [x for x in itertools.product(range(30), repeat=3) if dot(x,x)==R and x not in marked]
    assert len(sites)==19
    clocks = {d:acb(0,(theta(d)-theta(244))*height).exp() for d in (724,804)}
    rotation = {x:(x[1],x[2],x[0]) for x in sites}
    tuned = {x for x in sites if x != POLE and x == min(x,rotation[x],rotation[rotation[x]])}
    tuned = {sorted(tuned)[0], rotation[sorted(tuned)[0]], rotation[rotation[sorted(tuned)[0]]]}
    edges = []
    for i,j in itertools.combinations(range(19),2):
        x,y = sites[i],sites[j]
        d = 2*(R-dot(x,y))
        if d > 804:
            continue
        base = acb(R*(R+dot(POLE,x)+dot(x,y)+dot(y,POLE)), -arb(R).sqrt()*det(POLE,x,y))
        phase = base/abs(base) * (-1 if d==200 else 1) * clocks.get(d,1)
        spoke = POLE in (x,y)
        soft = spoke and (x in tuned or y in tuned)
        if spoke:
            phase = acb(1)
        edges.append((i,j,phase,soft))
    assert len(edges)==135
    assert sum(soft for _,_,_,soft in edges)==3
    return sites,edges


def laplacian(edges,q,delta):
    m = acb_mat(19,19)
    for i,j,phase,soft in edges:
        weight = 1-delta if soft else arb(1)
        m[i,i] += weight
        m[j,j] += weight
        m[i,j] = -weight*phase**q
        m[j,i] = m[i,j].conjugate()
    return m


def normalize(vector):
    norm = sum(abs(value)**2 for value in vector).sqrt()
    assert norm > 0
    return [value/norm for value in vector]


def eigenpairs(matrix):
    levels, vectors = matrix.eig(right=True, algorithm="rump")
    assert all(level.imag.contains(0) for level in levels)
    ordered = sorted(range(matrix.nrows()), key=lambda j: float(levels[j].real.mid()))
    assert all(levels[i].real < levels[j].real for i, j in zip(ordered, ordered[1:]))
    return [
        (levels[j].real, normalize([vectors[i, j] for i in range(matrix.nrows())]))
        for j in ordered
    ]


def subspaces(matrix, center):
    one, two = [], []
    for level, vector in eigenpairs(matrix):
        mass = abs(level*(level-center))
        assert (level<9 or level>9) and (mass<9 or mass>9)
        if level < 9:
            one.append(vector)
        if mass < 9:
            two.append(vector)
    return one,two


def adjoint(m):
    return m.conjugate().transpose()


def basis(modes):
    matrix = acb_mat([[vector[i] for vector in modes] for i in range(19)])
    gram = adjoint(matrix) * matrix
    assert gram.contains(acb_mat([
        [int(i == j) for j in range(len(modes))] for i in range(len(modes))
    ]))
    return matrix


def ticks(x,scale=10**8):
    return [int((x.lower()*scale).floor().unique_fmpz()),int((x.upper()*scale).ceil().unique_fmpz())]


def verify_spectral_ceiling(matrix, ceiling):
    size = matrix.nrows()
    gap = acb_mat([
        [int(i == j)*ceiling - matrix[i, j] for j in range(size)] for i in range(size)
    ])
    for n in range(1, size + 1):
        minor = acb_mat([[gap[i, j] for j in range(n)] for i in range(n)]).det()
        assert minor.imag.contains(0) and minor.real > 0


def overlap(sites, left, right, original_bound, refined_bound, schmidt_cap, target, witnesses):
    u, v = basis(left), basis(right)
    p, q = u * adjoint(u), v * adjoint(v)
    # W_{i,(a,b)} = U_{ia} V_{ib}; WW* = (UU*) o (VV*).
    schur = acb_mat([[p[i,j]*q[i,j] for j in range(19)] for i in range(19)])
    cap = arb(original_bound)
    verify_spectral_ceiling(schur, cap**2)

    pairs = list(itertools.product(range(len(left)), range(len(right))))
    w = acb_mat([[u[i,a]*v[i,b] for a,b in pairs] for i in range(19)])
    eigen = eigenpairs(adjoint(w) * w)
    largest, leading = eigen[-1]
    next_largest = eigen[-2][0]
    # The leading vector is a matrix in the tensor-product basis.
    reshaped = acb_mat([
        leading[a:a+len(right)] for a in range(0, len(pairs), len(right))
    ])
    alpha = arb(schmidt_cap)
    verify_spectral_ceiling(adjoint(reshaped) * reshaped, alpha)
    product_bound = (next_largest + (largest - next_largest)*alpha).sqrt()
    assert product_bound < arb(refined_bound) < cap < target[0]

    j, k = (sites.index(site) for site in witnesses)
    site_overlap = (p[j,j].real*q[j,j].real).sqrt()
    assert 0 < site_overlap < cap
    # P e_j and Q e_j give the displayed positive overlap for h=e_j.
    # For a zero overlap, keep Q e_j and h fixed and use P e_k
    # with its component along P e_j removed.
    zero_state_norm_squared = p[k,k].real - abs(p[j,k])**2/p[j,j].real
    assert zero_state_norm_squared > 0
    # Use the same two quark states and optimize h by conjugating their product.
    projected_site = (
        sum(abs(p[i,j]*q[i,j])**2 for i in range(19)).sqrt() / site_overlap
    )
    assert site_overlap < projected_site < arb(refined_bound)
    return {
        "left_rank": len(left),
        "right_rank": len(right),
        "schur_strict_upper": original_bound,
        "product_strict_upper": refined_bound,
        "largest_gram_eigenvalue_ticks": ticks(largest),
        "second_gram_eigenvalue_ticks": ticks(next_largest),
        "leading_schmidt_squared_strict_upper": schmidt_cap,
        "site_witness": sites[j],
        "site_witness_overlap_ticks": ticks(site_overlap),
        "same_quarks_optimized_higgs_overlap_ticks": ticks(projected_site),
        "zero_overlap_second_site": sites[k],
        "zero_overlap_state_norm_squared_ticks": ticks(zero_state_norm_squared),
        "original_matching_multiplier_strict_lower_floor_tick": ticks(target[0]/cap)[0],
        "refined_matching_multiplier_strict_lower_floor_tick":
            ticks(target[0]/arb(refined_bound))[0],
        "matching_multiplier_sufficient_upper_ceil_tick": ticks(target[1]/projected_site)[1],
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable the certificate assertions.")
    ctx.prec = 512
    height,u,d,source = arithmetic()
    target = target_band()
    sites,edges = graph(height)
    delta = (arb(23)/25)*arb(2)**-20/(height**2+arb(1)/4+30+arb(2)/15)
    center = 15 - delta/3
    p = subspaces(laplacian(edges,1,delta),center)
    q = subspaces(laplacian(edges,-4,delta),center)
    assert [len(v) for v in p] == [3,5] and [len(v) for v in q] == [3,2]
    rows = {
        "one_step": overlap(sites, p[0], q[0], "0.524", "0.494832", "0.470380", target,
                            ((1, 29, 5), (5, 1, 29))),
        "two_step": overlap(sites, p[1], q[1], "0.771", "0.670728", "0.510061", target,
                            ((11, 11, 25), (17, 7, 23))),
    }
    print(json.dumps({
        "ordinal": ORDINAL,
        "height_dyadics": source["height_dyadics"],
        "outer_height_endpoints": ["1001884150.15625", "1001884150.1875"],
        "height": height.str(25),
        "first_clock_turn_ticks": ticks(u, 10**15),
        "signed_nanoturn_ticks": ticks(d, 10**24),
        "clock_tick_denominator": 10**15,
        "reference_top": ["0.862106278470", "0.862106278474"],
        "spoke_deficit": delta.str(12),
        "overlap_tick_denominator": 10**8,
        "overlaps": rows,
        "rechecked_zero": True,
    }, indent=2))


if __name__ == "__main__":
    main()
