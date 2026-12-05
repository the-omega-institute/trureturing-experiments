# Orthogonal triples from an arbitrary real starting ray

Give the six depth-two gate phases independent normalized Haar law. On each axis the signs of the first and second cosines take each of the four sign pairs with probability one quarter. Thus the two bilateral steps have 4,096 equally likely addresses. Reuse the entire sampled word for both applications of the orthogonal map $F(x)=Lx\bar R$ on the quaternions. For any real projective ray choose a unit representative $x$. Let $P(x)$ be the probability that $x,Fx,F^2x$ are pairwise orthogonal. Put $V=\{-1,1\}^3$, identifying its vectors with imaginary quaternions, and $O_xu=\bar xux$.

Then
$$
P(x)=\frac{1}{256}\#\{(\ell,m)\in V^2:(O_x\ell)\cdot m=-1\}
\leq\frac{3}{32}.
$$

Equality holds precisely when $O_x$ is a proper signed coordinate permutation. There are 24 real maximizing rays. With $e_0=1,e_1=i,e_2=j,e_3=k$, they have representatives $e_r$, $1\pm i\pm j\pm k$ with independent signs, and $e_r\pm e_s$ for $r<s$. The first twelve have rational unit representatives. The last twelve have representatives of squared norm two and irrational unit normalizations. On Haar-almost every initial ray $P(x)=0$.

## Reduction to cube vertices

Conjugate the left rotor by $x$ and write $\bar x L x=a+u$ and $R=b+v$, with $u,v$ imaginary. The first inner product is $ab+u\cdot v$. The adjacent second inner product $\langle Fx,F^2x\rangle$ equals the first by orthogonality of $F$. Since both rotors are unit, the endpoint inner product is
$$
\langle x,F^2x\rangle=(2a^2-1)(2b^2-1)+4ab(u\cdot v).
$$
When the first inner product vanishes, the endpoint inner product equals $1-2(a^2+b^2)$. The word on either side is a product of two rotors $(1+s_1 i+s_2 j+s_3 k)/2$ with signs in $V$. Its real part is $(1-s\cdot t)/4\in\{-1/2,0,1/2,1\}$. Thus orthogonality forces $a^2=b^2=1/4$. Signs of the two accumulated rotors may be chosen independently to make $a=b=1/2$ without changing any zero inner product. The two accumulated rotors now have the form $(1+\ell)/2,(1+m)/2$ before conjugating the left one, with $\ell,m\in V$. Indeed the product lies in the Hurwitz units, and a unit with real part $1/2$ has three imaginary entries $\pm1/2$. The remaining condition is $(O_x\ell)\cdot m=-1$.

Among the 64 single-side sign pairs, $s\cdot t=3$ occurs eight times and $s\cdot t=-1$ occurs 24 times. Together these give 32 addresses with absolute real part $1/2$. Proper signed coordinate permutations permute the eight gate signs, commute with taking the positive-real representative, and act transitively on $V$. Hence each normalized imaginary sign triple occurs four times. The left and right words are independent. Each qualifying cube pair corresponds to 16 addresses out of 4,096.

## Bound and equality

Fix $y=O_x\ell$, so $\|y\|^2=3$, and consider vertices $m$ with $y\cdot m=-1$. An antipodal pair cannot both qualify. If two qualifying vertices differ in exactly two signs, their common coordinate $k$ has $m_k y_k=-1$ and the two other signed coordinates cancel. The norm then forces all three $|y_i|=1$. If there are three distinct qualifying vertices, some pair differs in two signs. Otherwise all pairs would differ in one sign, which is impossible because a single sign flip changes the parity of the number of minus signs. When $y$ is a cube vertex, precisely three $m$ qualify. Thus each of the eight rows contributes at most three, with equality exactly at cube vertices.

Equality in the total count requires $O_xV=V$. Such a rotation preserves the cube, hence permutes its face normals. Conversely every proper signed coordinate permutation preserves $V$. The rotation group of the cube has $3!\,2^2=24$ elements, and conjugation identifies real projective unit quaternions with $SO(3)$. The listed rays induce cube rotations and exhaust them. The same exceptional rays occur in the book's classification of persistent mark erasure, which addresses conditional step kernels. [Unit lifts and their rational domains](https://github.com/the-omega-institute/trureturing-books/blob/471cb0ad00c40f7eca46abb5c3eb21b64166b0cf/books/omega-unification/en/ch03-s04-s05-integer-squares-and-spinor-reconstruction.md#ou-native-mark-erasure)

For a Haar-uniform initial ray, $O_x\ell$ is uniform on the sphere of radius $\sqrt3$. For fixed $m$ the qualifying points form a circle and have zero spherical area. The union over the 64 ordered pairs has measure zero.

## Finite replay

Run `python3 arbitrary-starting-ray-counts.py` from this directory. The program checks the one-side multiplicities and both counting methods on 30 representative rays, testing all 4,096 gate addresses on each. It also classifies the 6,928 primitive nonzero integer rays with largest coordinate magnitude at most five, taking one sign per ray. Incidence counts $0,2,4,12,24$ occur $5{,}016,576,288,1{,}024,24$ times in that box. In particular $[1+i]$ attains the maximum and $[1+2i+3j+4k]$ gives zero. The cube argument supplies the bound for all real rays. [Depth-two gate enumeration](even-depth-frame-harmonics.py) · [Two-frame application](https://github.com/the-omega-institute/trureturing-books/pull/6168)

## When does a second orthogonality test add information?

Take one fixed bilateral isometry $F(x)=Lx\bar R$ of the unit quaternion sphere, and write $a=\operatorname{Re}L$, $b=\operatorname{Re}R$. For a unit starting ray with a unit lift $x$, set $h_1=\langle x,Fx\rangle$ and $h_2=\langle x,F^2x\rangle$. The two adjacent overlaps agree, $\langle Fx,F^2x\rangle=h_1$. The endpoint test has the exact dependence
$$
h_2=4ab\,h_1+1-2(a^2+b^2).
$$
The scalar and vector decomposition above gives this formula over the reals. At $h_1=0$, both tested endpoints are orthogonal precisely when $a^2+b^2=1/2$. A first-orthogonal ray exists for every gate on this locus. Indeed, as the unit lift varies, conjugation sweeps the left imaginary part through the sphere of its fixed length. The condition for achieving $h_1=0$ is $|ab|\le\sqrt{1-a^2}\sqrt{1-b^2}$, equivalent to $a^2+b^2\le1$. This also covers zero imaginary parts by direct evaluation.

For a fixed gate on the simultaneous-orthogonality locus the endpoint error is exactly $|h_2|=4|ab|\,|h_1|$. The gain ranges from zero to one. Equality in $4|ab|\le2(a^2+b^2)=1$ requires $|a|=|b|=1/2$. In particular, the native active depth-two words have gain one. Outside this locus a second test can give a genuinely different result. For $x=1$, left rotor $i$ and right rotor 1, the first overlap vanishes while the endpoint overlap is $-1$. With unit rotors proportional to $(1,1,1,1)$ and $(1,-1,1,-1)$ the first and endpoint overlaps both vanish.

The [strict OmegaMath proof](OmegaOrbitOverlaps.lean) uses arbitrary integer quaternions without dividing or taking square roots. For $l,r,x$ let $N=l\cdot l$, $M=r\cdot r$, $H=x\cdot x$, $u=\operatorname{Re}l$, $v=\operatorname{Re}r$, and $Gx=lx\bar r$. It proves
$$
(Gx)\cdot(G^2x)=MN\,(x\cdot Gx),\qquad
x\cdot G^2x=4uv\,(x\cdot Gx)+(NM-2u^2M-2v^2N)H.
$$
For nonzero $x$ of vanishing first overlap, the endpoint vanishes if and only if the displayed coefficient of $H$ vanishes. The same file certifies the two integer examples. The [Lean 4.35.0 replay](ReplayOrbitOverlaps.lean) checks four roots and 236 transitive declarations in a fresh kernel with zero axioms. Rebuild against the strict and hosted libraries at [the pinned trureturing revision](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8), with `PROOF_DIR` set to this proof directory.

```sh
result_dir=$(mktemp -d)
strict_lib="$TRURETURING_DIR/.lake/build/omega-strict/lib/lean"
hosted_lib="$TRURETURING_DIR/.lake/build/lib/lean"
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaOrbitOverlaps.olean" "$PROOF_DIR/OmegaOrbitOverlaps.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayOrbitOverlaps.lean" "$result_dir:$strict_lib"
```

## Closest achievable orthogonal triple at any word depth

For a fixed unit bilateral gate choose the starting ray after the gate is specified. Let $\delta$ be the minimum, over real unit starting rays, of the largest absolute value of the three pairwise overlaps among $x,Fx,F^2x$. In terms of $a=\operatorname{Re}L,b=\operatorname{Re}R$, put $m=ab$, $q=\sqrt{(1-a^2)(1-b^2)}$, $d=4ab$ and $c=1-2(a^2+b^2)$. The attainable adjacent overlaps form the interval $I=[m-q,m+q]$. The exact answer is
$$
\delta=\max\left\{0, |m|-q, |dm+c|-|d|q,\frac{|c|}{1+|d|}\right\}.
$$
To see this, permit overlap tolerance $e\ge0$. It must be possible to choose $s\in I$ with $|s|\le e$ and $|ds+c|\le e$. For $d\ne0$ these are three closed intervals for $s$. They have a joint point exactly when their three pairs intersect. The first pair requires $e\ge |m|-q$, the second $e\ge |dm+c|-|d|q$, and the third $e\ge |c|/(1+|d|)$. For $d=0$ the endpoint overlap is the constant $c$, giving the same formula. The minimum is attained, including when $q=0$.

At any native word depth, both accumulated rotors belong to the 24 Hurwitz units. Let $J$ be the number of the two rotors whose four coordinates have absolute value $1/2$. Then $\delta=1-J/2$. When either rotor is a scalar unit, $q=0$, so the two overlaps are fixed. When one rotor is a pure coordinate unit, $d=0$, and a first overlap of zero is attainable. When both rotors have half-integer coordinates, $a^2=b^2=1/4$ gives $c=0$ with a feasible zero first overlap. These three cases exhaust the group.

At a fixed depth $k$, let $p_k$ denote the marginal probability of belonging to the eight coordinate units $Q_8$ under a uniformly sampled native word. From $Q_8$ the next native rotor always moves the product into the 16 half-integer units. From any half-integer unit, four of the eight native next rotors return it to $Q_8$. Direct Hamilton multiplication gives these two rows. Therefore
$$
p_0=1,\qquad p_{k+1}=(1-p_k)/2,\qquad p_k=(1+2(-1/2)^k)/3.
$$
The two sides are independent under Haar phases. The probabilities of the respective optimum tolerances $0,1/2,1$ are $(1-p_k)^2,2p_k(1-p_k),p_k^2$. At depth two the 4,096 addresses divide as 1,024, 2,048 and 1,024. Taking depth large gives limiting proportions $4/9,4/9,1/9$. For each fixed depth the six-prime gate-word law from the critical-line theorem and prime-phase estimates gives the same limiting proportions along the positive zero ordinates as the height tends to infinity. Here the chosen ray may vary with the word. [Exact transition and depth-two certificate](nearest-orthogonal-triple.py) · [Fixed-depth zero-ordinate gate-word law](https://github.com/the-omega-institute/trureturing-books/blob/ec5f685f69629a304ed9d53a95816fe56cfade7c/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md#ou-six-prime-individual-gate-words)

The [strict Hurwitz transition proof](OmegaHurwitzTransitions.lean) encodes every accumulated rotor by integer coordinates with denominator two. For each of the 24 states and eight next letters, its decoded successor multiplied by two equals the numerator of their ordered Hamilton product in units of one quarter. The two finite-count roots prove that a coordinate state has zero coordinate successors and eight half-integer successors, and that a half-integer state has four of each. Starting with one coordinate word and no half-integer words, the population recurrence has total $8^k$ and signed count $2A_k-H_k=2(-4)^k$ at every natural depth, where $A_k,H_k$ count the two types. These identities give the stated $p_k=A_k/8^k$. The [transition replay](ReplayHurwitzTransitions.lean) checks all four roots and 253 transitive declarations in a fresh kernel with zero axioms. The real interval minimization and its transfer to zero ordinates follow from the geometric and analytic arguments above.

## The third overlap and four orthogonal iterates

For unit real quaternions $L,R,x$, take $F(x)=Lx\bar R$, $a=\operatorname{Re}L$, $b=\operatorname{Re}R$ and $h_j=\langle x,F^jx\rangle$. Cubing a unit rotor gives $L^3=(4a^2-1)L-2a$, with the corresponding identity for $R$. Expanding $\langle L^3x,xR^3\rangle$ and using $\langle Lx,x\rangle=a$, $\langle x,xR\rangle=b$ yields
$$
h_3=(4a^2-1)(4b^2-1)h_1+8ab(1-a^2-b^2).
$$
When $h_1=h_2=0$, this reduces to $h_3=4ab$ on the circle $a^2+b^2=1/2$. Every point on that circle admits a unit initial vector with $h_1=0$ by the existence criterion above. Parametrizing $a=\cos(t)/\sqrt2$ and $b=\sin(t)/\sqrt2$ gives $h_3=\sin(2t)$. Three pairwise orthogonal successive rays therefore allow every possible absolute third overlap in $[0,1]$ as the gate varies. A chosen lift of the gate realizes every signed overlap in $[-1,1]$.

For the native words with two half-integer Hurwitz unit rotors, $|a|=|b|=1/2$. Each cubed rotor is a scalar unit. Thus $F^3x=\pm x$ for **every** initial vector, with a common sign fixed by the gate. In contrast, four pairwise orthogonal consecutive vectors occur precisely when $h_1=h_2=h_3=0$, because orthogonality of $F$ makes all inner products with a fixed time lag equal. In scalar coordinates this requires $ab=0$ on the circle, and each such gate admits a suitable starting vector. For $L=i$, $R=(1+j)/\sqrt2$ and $x=1$ the normalized iterates give an orthonormal basis and then $-1$. Before normalizing $R$, the integer representatives in order are
$$
1,\quad i-k,\quad 2j,\quad 2(i+k),\quad -4.
$$
More generally, any $F\in SO(4)$ with four pairwise orthogonal unit iterates satisfies $F^4x=-x$. In the ordered orthonormal orbit basis, $F$ maps the first three vectors to their successors. Its last image is $\varepsilon x$, with $\varepsilon=\pm1$. The determinant of the resulting four-cycle is $-\varepsilon$, so orientation preservation forces $\varepsilon=-1$.

The strict proof verifies the undivided third-overlap identity for arbitrary integer quaternion triples, the scalar third iterate for all pairs of half-integer Hurwitz numerator states and arbitrary integer inputs, and the five displayed representatives. The replay checks three roots and 252 transitive declarations in a fresh kernel with zero axioms. The continuum of real overlaps and the general determinant argument use the real derivation above. [Integer quaternion proofs](OmegaThirdOrbitOverlap.lean) · [Strict replay](ReplayThirdOrbitOverlap.lean)

With the library paths and result directory set as above, rebuild the third-overlap module and its transition dependency in the same directory.

```sh
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaHurwitzTransitions.olean" "$PROOF_DIR/OmegaHurwitzTransitions.lean"
LEAN_PATH="$result_dir:$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaThirdOrbitOverlap.olean" "$PROOF_DIR/OmegaThirdOrbitOverlap.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayThirdOrbitOverlap.lean" "$result_dir:$strict_lib"
```
