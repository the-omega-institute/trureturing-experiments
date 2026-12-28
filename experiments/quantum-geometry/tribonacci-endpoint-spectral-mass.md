# Cubic endpoint mass of the unit-spaced Tribonacci symbolic spectrum

## Statement and relation to the existing library

Use the actual fixed word of the substitution A→AB, B→AC, C→A.
The convention, Fourier recursion, stable-plane continuity and nonzero vector
coefficients are those of [the near-uniform
gap note](tribonacci-periodic-limit-gaps.md) at its exact source revision
fbe3b6bb9edde4b40f90001464642b159397b957 (file blob
e4d475de503462e655f592e40bc95f482d814918), §§1 and 5.1. The separate
[global gap slope spectral moments](tribonacci-gap-spectral-moments.md)
(PR #4020, merged 40992a5bcf2eb06119bc19c669a99ec6ee84810c)
compute a full mass and exact lag moments. Those identities alone do
not give a local endpoint rate.

Write f for the vector of letter frequencies, and for a noninteger
label ν in the embedded additive group Z[β]∩(0,1) let

    c_a(ν) = lim_N (1/N) Σ_{j<N} 1_{W_j=a} exp(2πiνj).

The unit-spaced symbolic Fourier vector is c(ν)=(c_A,c_B,c_C).

**Theorem (written).** There are strictly positive constants c,C and
x_0 such that, for 0<x<x_0,

    c x³ ≤ Σ_{ν∈Z[β], 0<ν<x} ||c(ν)||² ≤ C x³,

where the norm is the Euclidean norm on C³. By complex conjugation
the same estimate holds at the reflected endpoint 1−x<ν<1.

In addition, for every fixed nonconstant real letter weight w,

    Σ_{0<ν<x} |c_w(ν)|² = Θ(x³).

The lower constant may depend on w. For the physical hopping exponent
k=(2,1,0), c_k(ν)=Σ_a k_a c_a(ν). Since the sum of the letter coefficients is
zero at every noninteger label, the constant component of k cancels,
and c_k=c_A−c_C. Thus |c_k|²≤2||c||². The existing pointwise
first-order gap slope s_ν=4|c_k(ν)| consequently satisfies

    Σ_{0<ν<x} s_ν² ≤ 32 C x³,

and likewise at 1. The separate scalar lower bound below gives the
matching order Θ(x³) for this squared slope mass. It does not imply
per-label nonvanishing or a finite-coupling gap assertion uniform across
labels.

## 1. Actual symbolic cocycle and its moving planes

Let β>1 be the real root of β³=β²+β+1, and write e(t)=exp(2πit).

    S = [[1,1,0],[1,0,1],[1,0,0]],   M(y) = [[1,e(y_A),0],[1,0,e(y_A)],[1,0,0]].

Use column vectors for coordinates y and row vectors for coefficients Φ.
Then f=(β⁻¹,β⁻²,β⁻³) is the left Perron vector with f1=1.
Take SG=βG, fG=1. The real stable plane E^s=ker f is two-dimensional, and S restricted
to it is similar to a rotation times β⁻¹/². In particular
S^j1=β^j G+O(β⁻ʲ/²).

For y in E^s the actual source defines

    Φ_a(y)=lim_N (1/N) Σ_{j<N,W_j=a} e(y·ℓ(j)),

with ℓ(j) the column vector of prefix letter counts. It proves
Φ(y)=β⁻¹Φ(Sy)M(y), Φ(0)=f, continuity and Φ(y)≠0 on E^s.
The latter follows since det M=e(2y_A)≠0 and Sⁿy tends to zero.
At ν=fm with m integral, y(ν)=ν1−m is in E^s and Φ(y(ν))=c(ν).

Define d(y)=(e(y_a)−1)_a. Direct multiplication of the three entries
gives M(y)d(y)=d(Sy). Also Φ(y)d(y)=0: before the limit, the sum
is the telescoping difference of consecutive terms e(y·ℓ(j+1))−
e(y·ℓ(j)), divided by N. Both identities apply to every stable y,
not just its special representation at a gap label.

## 2. Uniform coefficient transport through logarithmically many scales

Fix small ε>0 with ε<1. The label group is invariant under multiplication
by β and β⁻¹ because S is integer unimodular and fS=β f.
Every label in [εβ^(-n-1),εβ^(-n)) is uniquely ν_n=β⁻ⁿν_0
with root ν_0 in [ε/β,ε). Put m_n=S⁻ⁿm_0. Then

    S^n y(ν_n)=z_n=ν_0 G−m_0+ν_0 β⁻ⁿ S^n(1−G)
               =y(ν_0)+ν_0 b_n,
    b_n=β⁻ⁿ S^n1−1 ∈ E^s,    b_n→G−1.

The vectors b_n are uniformly bounded. At level j≤n the phases of
S^j y(ν_n) equal those of x_j=ν_n S^j1, since their difference
is integral. Write r_j=ν_n β^j, so r_j≤ε. Normalize

    p_j=d(x_j)/(2π i r_j),     H_j={v:v p_j=0},
    H_G={u:uG=0}.

The Taylor estimate for the exponential, together with
β⁻ʲ S^j1=G+O(β^(-3j/2)), gives uniform boundedness of p_j and
the more useful uniform identity

    f p_j = 1 + O(r_j).

Indeed the linear term is fS^j1/β^j=1 exactly. Thus for sufficiently
small ε the following frames and their inverses have uniformly
bounded operator norms:

    T_j(u)=u−(u p_j)/(f p_j) f : H_G→H_j,
    P(v)=v−(vG)f : H_j→H_G.

Since fG=1, P T_j is identity on H_G; T_j P is identity on H_j.
Because M(x_j)d(x_j)=d(x_(j+1)), right multiplication by
M(x_j) takes H_(j+1) to H_j; it is invertible. Pull it back to H_G
as A_j(u)=P(T_(j+1)(u) M(x_j)), with P also viewed as a projection
on the full row space.

**Exact cancellation of the moving-frame perturbation at S.**
For u in H_G, uS is still in H_G, since SG=βG. Also fS=βf.
Therefore P(T_(j+1)(u) S)=uS exactly, for every j. As
M(x_j)=S+O(r_j) and T_(j+1) is uniformly bounded, this proves

    A_j−S|_(H_G) = O(r_j),

with no need to discard early levels. In a fixed conformal norm
on H_G the right action of S is β⁻¹/² times an isometry. (The
stable eigenvalues are the two complex conjugate roots of the
cubic, both modulus β⁻¹/²; choose their eigenbasis over C.)
Hence the singular expansion and contraction factors of A_j
are bounded relatively by 1±C_0 r_j. Choose ε so C_0 ε<1/2.
Since Σ_(j<n) r_j≤ ε/(β−1), the upper products
∏(1+C_0 r_j) and inverse lower products ∏(1−C_0 r_j)⁻¹ are
bounded by constants independent of n and ν_0. The actual Fourier
cocycle also supplies β⁻¹ at each level. Equivalence of the conformal
and Euclidean norms, using the uniformly bounded endpoint frames,
now gives two-sided constants

    ||Φ(y(ν_n))|| ≍ β^(-3n/2) ||Φ(z_n)||,

uniformly for all n and all roots in the half-open root interval.

## 3. Countable root-label summability by finite-mean Bessel

It is not enough to bound every individual root, since there are
infinitely many labels in each annulus. We prove a uniform square sum.

First, for b∈E^s the prefix functional b·ℓ(j) is uniformly bounded by
K_0||b||. A proper prefix of a substituted letter consists of at most
one full substituted block at the previous level and one shorter
proper prefix. Iterating within σ^N(A) for large enough N decomposes
the prefix into at most one whole letter block at each substitution
level. The contribution of a block σ^r(a) is (S^r b)_a,
whose modulus is at most C_1 β^(-r/2)||b||. Summing this geometric
series proves the claim. In particular |b_n·ℓ(j)|≤K for all n,j.

From z_n=y(ν_0)+ν_0 b_n, the letter coefficient at z_n is the limit
of the finite means of

    1_{W_j=a} e(ν_0 j) exp(2πi ν_0 (b_n·ℓ(j))).

Fix a finite set F of distinct roots in [ε/β,ε). For an arbitrary
bounded length-N sequence u_j, the ℓ² norm of the finite means
(1/N)Σ_j u_j e(ν_0 j), ν_0∈F, is bounded by √λ_N times
((1/N)Σ|u_j|²)^1/2, where λ_N is the largest eigenvalue of the
finite exponential Gram matrix. Its diagonal is one; off-diagonal
entries tend to zero by geometric sums since the frequencies are
distinct modulo one. Thus λ_N→1 as N→∞ for each fixed finite F.

Apply this to each Taylor term of the second exponential, using
the **same** sequence 1_{W_j=a}(b_n·ℓ(j))^r for every root,
and bound the coefficient (2π iν_0)^r/r! uniformly by
(2πε)^r/r!. The ℓ² triangle inequality bounds the vector of finite
means by

    √λ_N Σ_(r≥0)(2πεK)^r/r! = √λ_N exp(2πεK).

Taylor interchange at finite N is justified by absolute bounded
convergence; no existence of separate infinite Taylor-coefficient
Fourier means is assumed. Take N→∞ on the originally defined Φ
means for each fixed finite root set, then take the supremum over
finite F. Summing over the three letters gives

    Σ_(ν_0∈[ε/β,ε)∩Z[β]) ||Φ(z_n)||² ≤ 3 exp(4πεK),

uniformly in n. In this way the label-dependent perturbation
is handled without any invalid interchange of infinite sums.

## 4. Sharp vector exponent

By Section 2 and the uniform sum in Section 3, each annulus has
vector mass at most a constant times β^(-3n). Choose a single
root label ν_* in the root interval; it exists because Z[β]
contains the dense subgroup generated by 1 and β⁻¹. For that
fixed root z_n→ν_*G−m_* in E^s. The source's continuous nonzero
Φ on E^s implies ||Φ(z_n)|| is uniformly bounded below for all
sufficiently large n. Section 2 gives a matching positive lower
bound times β^(-3n) for this single annulus coefficient. Hence
the full annulus mass is of that exact order. Summing geometric
annuli shows the stated bounds for general x: the last fully
contained scale differs from x by at most a fixed factor β².

## 5. Scalar lower bound from the stable rotation

The vector lower bound alone does not imply any prescribed scalar lower
bound. To obtain one we keep the phase of the normalized transfer product.
Fix the root ν_* used above and now take ν_n=β⁻ⁿν_*.

Choose a real basis of H_G, with the fixed conformal inner product used
in Section 2, and identify row maps in that basis with right-acting
two-dimensional matrices. Let R denote β^1/2 times the right action of
S on H_G, an orthogonal real rotation in a conformal orthonormal basis.
Let A_(j,n) now denote the *normalized* frame map, β^1/2 times
the unnormalized A_j of Section 2. Its order in the product is the
row order from the cocycle:

    β^(3n/2) PΦ(y(ν_n)) = PΦ(z_n) A_(n−1,n) … A_(0,n).

The estimates already proved give ||A_(j,n)−R||≤C ν_* β^(j−n).
For fixed h≥1, put j=n−h. Then τ_j=ν_*β^(-h) is fixed and
v_j=β⁻ʲS^j1 tends to G; p_j=d(τ_j v_j)/(2πiτ_j).
The fixed-h normalized matrix thus has a limit T_h by continuity
of the frame and M (also v_(j+1)→G). The same bound gives
||T_h−R||≤C ν_*β^(-h).

Define B_n=A_(n−1,n)…A_(0,n)R⁻ⁿ. This factors exactly into the
ordered factors

    B_n = ∏_(h=1)^n [ R^(h−1) A_(n−h,n) R^(-h) ],

where h increases from left to right. The distance of the h-th
factor from identity is bounded by Cν_*β^(-h), since R is orthogonal.
The same bound applies to R^(h−1)T_h R^(-h). All constants are uniform
in n. For each fixed H the first H factors converge; the remaining
tail is uniformly as close to identity as desired as H→∞, by the
summable bound and the elementary bound on products of I+E.
The finite products of limiting factors therefore converge, and
the uniform control of their inverse norms also shows their limit
B is invertible. This proves B_n→B.

At level zero p_0 is exactly a nonzero complex scalar times the
all-ones vector. Consequently T_0(u)=u−(u1)f is fixed, real, and
maps H_G bijectively onto the row space annihilating 1. For the
endpoint z_n→z_∞=ν_*G−m_*, the normalization p_n converges to
d(ν_*G)/(2πiν_*), with nonzero f p_∞ by the small-frequency
estimate. The row Φ(z_∞) annihilates p_∞ and is nonzero by the
actual source. Hence q=PΦ(z_∞) is nonzero because P is injective
on that plane.

For a fixed real weight w define the real column v representing
the linear functional T_0(u) w on H_G in our real basis. It is
nonzero precisely when w is not constant, since T_0(H_G) is the
whole row annihilator of 1. For nonconstant w, using B_n→B
and q_n=PΦ(z_n)→q, and uniform boundedness of R^n, we obtain

    β^(3n/2) c_w(ν_n) = u R^n v + o(1),    u=q B≠0.

Here u may be complex, but v is nonzero real. The two eigenvalues
of R are nonreal: the Tribonacci cubic has one real and two
nonreal roots. In a real two-dimensional rotation with no real
eigenvalue, v and Rv are linearly independent over R; their
matrix is invertible also over C. As R is an isometry, the norm
of uR^n is independent of n. It follows that

    |uR^n v|² + |uR^(n+1) v|² ≥ c_w' > 0

uniformly in n. The o(1) errors preserve a positive lower bound
for the pair of normalized scalar coefficients for sufficiently
large n. Given small x choose the first n with ν_n<x.
Then x/β≤ν_n<x and x/β²≤ν_(n+1)<x. At least one of these two
labels yields squared scalar mass comparable from below to x³.
The vector upper bound and Cauchy-Schwarz give the matching upper
bound for any fixed w. This proves Θ(x³) for every fixed real
nonconstant weight, and in particular for k=(2,1,0).
It is an adjacent-label mass result, not a bound below at every
label; individual zeros remain possible.

## 6. Scope

These are Fourier coefficients of the **unit-spaced symbolic shift**
and its actual labels. Results on the natural-length Tribonacci
tiling (e.g. Baake–Grimm's Fourier-cocycle treatment) concern a
different observation and are not used as a proof here.

## Reproduction and verification boundary

The complete proof is written above. Two independent mathematical
readers checked the actual source identity, exact projection and
moving-plane estimates, prefix discrepancy, label-dependent finite
mean Bessel, and the vector lower bound. The separate adjacent-label scalar lower
argument was independently developed and audited as well. One independent exact
cubic-ring replay verified 37,349 signed label-scaling identities,
36 stable-plane identities and 5,769 literal prefix decompositions.
The companion replay checks the integer inverse, Laurent-polynomial
telescoping identity, exact algebraic Perron/projector identities
and literal prefix decomposition (4,913 signed integer vectors, four
polynomial identities, 29 Perron/projection identities, and 19,513
literal prefix counts at substitution depth 16; all pass):

```sh
python3 experiments/quantum-geometry/replay/tribonacci-endpoint-spectral-mass-check.py
```

The exact controls are not the proof of uniform constants.
No Lean formalization, priority claim, natural-length tiling result,
uniform finite-ρ coupling, individual coefficient nonvanishing,
or uniform pointwise scalar lower bound is asserted.
