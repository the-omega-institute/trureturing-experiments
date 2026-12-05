# Isotropic tangent measurements and erasures

Contributor to the classification and exact rank calculation: loning.

The four terminal readings identify a program promised to be a single cube rotation. Allow its measured tangent map $A$ to be an arbitrary real $3\times3$ matrix, for example an average of transports with a possible response error. A native reference $R$ gives the scalar trace $\operatorname{tr}(RA)$. This extension tests error propagation in an explicit norm on the actual Octarcon loop instrument.

The 24 orientation-preserving signed permutations split into 12 with even underlying coordinate permutation and 12 with odd underlying permutation. The even set is the tetrahedral rotation subgroup; the other set is its coset. Uniform weighting of either set $\mathcal T$ satisfies for **all** real $A,B$
$$
\sum_{R\in\mathcal T}\operatorname{tr}(RA)\operatorname{tr}(RB)=4\langle A,B\rangle_F,\qquad
A=\tfrac14\sum_{R\in\mathcal T}\operatorname{tr}(RA)\,R^\top .
$$
The twelve readings divided by two give an isometry from Frobenius norm to Euclidean norm. The raw analysis map and its least-squares inverse have condition number one. Error $e$ in the twelve raw readings gives $\|\widehat A-A\|_F\le\|e\|_2/2$. These norm and calibration conventions matter to the numerical constant. If one of the twelve readings is lost, the frame operator is $4I-vv^\top$, with $\|v\|_2^2=3$, so its eigenvalues are $1,4$ and the remaining analysis map has condition number two. With two erasures the map loses one rank exactly when the erased rotations have the same underlying permutation. These are explicit limits on the stability of the reconstruction.

**All isotropic positive designs.** Suppose nonnegative sampling weights $p_R$ sum to one and the weighted trace frame has condition number one with full column rank. Its frame operator is $(1/3)I_9$, since each vectorized $R^\top$ has squared length three. For each underlying permutation $\pi$, the four allowed sign triples have a prescribed product. Any two nonattacking distinct positions in this permutation matrix determine the third position. Thus the three off-diagonal orthogonality equations for this support alone set all three weighted products of different row signs to zero. On the four sign choices, these products are the three nonconstant characters of a group of four points (up to fixed signs). It follows that the four weights on each support agree.

Write $s_\pi$ for the total weight on a support. Each matrix position is covered by exactly one even support and one odd support. Any even and odd pair intersect in exactly one position, since their relative permutation is a transposition. Thus every even-odd pair satisfies $s_e+s_o=1/3$. All even supports have the same weight, and all odd supports have the complementary weight. Conversely these constraints give isotropy. The full family of designs is exactly the segment between the uniform laws of the two 12-element sets. Twelve is the smallest support, attained at either endpoint of that segment. At an endpoint the three supports occupy disjoint coordinate triples. The four sign vectors on each are tetrahedral vertices. Erasing two from one such triple leaves rank two in its three-dimensional block; erasing one from each of two blocks preserves full rank.

For the transport experiment the linear inverse therefore admits a perfectly isotropic calibration on the operator space. Separately, discarding the common reference or averaging across hidden branches can collapse distinct paths. Both effects have specified mathematical criteria. The geometric and arithmetic clock parameters need extra assumptions to identify them with physical times.

**Exact rational check.** Flattening $R$ instead of $R^\top$ permutes the nine coordinates and preserves the frame spectrum. The following finite check also recovers rank 23 of the linear system on the 24 weights.

~~~python
from fractions import Fraction as Q
from itertools import permutations, product
from math import prod

def sign(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

designs = {1: [], -1: []}
for p in permutations(range(3)):
    for signs in product((-1,1),repeat=3):
        if prod(signs)==sign(p):
            designs[sign(p)].append(tuple(signs[i] if j==p[i] else 0 for i in range(3) for j in range(3)))

def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(Q,row))
        for k in sorted(basis):
            scale = v[k]
            v = [x-scale*y for x,y in zip(v,basis[k])]
        if any(v):
            k = next(i for i,x in enumerate(v) if x)
            basis[k] = [x/v[k] for x in v]
    return len(basis)

for panel in designs.values():
    assert len(panel)==12
    assert all(sum(v[i]*v[j] for v in panel)==4*(i==j) for i in range(9) for j in range(9))
    assert all(rank(panel[:k]+panel[k+1:])==9 for k in range(12))
    for a in range(12):
        for b in range(a):
            same = all(bool(x)==bool(y) for x,y in zip(panel[a],panel[b]))
            assert rank([v for i,v in enumerate(panel) if i not in (a,b)]) == 9-same

g = designs[1]+designs[-1]
eq = [[v[i]*v[j] for v in g] for i in range(9) for j in range(i+1)]
assert rank(eq)==23
print("isotropy constraints have rank 23 on 24 weights; both 12-point frames verified")
~~~
