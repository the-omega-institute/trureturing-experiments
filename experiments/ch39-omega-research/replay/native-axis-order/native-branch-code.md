# Recovering the two future native branches from one depth-three frequency

At a fixed initial ray, observe just the aggregate frequency of the native pair $|h_1|=|h_2|=1/2$. A single such frequency at word depth three determines both third-reading branches at every positive word depth. Neither depth one nor depth two alone determines that full profile. The sharp uniform tolerance for nearest-frequency decoding at depth three is an absolute error strictly below $3/1024$.

## Two geometric counts

Let $R$ be imaginary quaternion conjugation by the initial ray. Write $K$ for its fixed-ray mixed-gate incidence count, with the six possible values $0,1,2,6,8,24$. [Fixed-ray incidence spectrum](fixed-ray-windows.md)

For each of the four unoriented cube diagonal lines choose a representative from $\{(1,\pm1,\pm1)\}$. Let $J$ count the 16 ordered line pairs $(s,t)$ for which $|s\cdot Rt|\in\{1,3\}$. At depth $k\ge1$ put $p=(1+2(-1/2)^k)/3$. The unconditional masses of the two branches of the observed pair are

$$
 P_0=\frac{Kp(1-p)}{16},\qquad P_1=\frac{p(1-p)}2+\frac{J(1-p)^2}{32}.
$$

The first term of $P_1$ consists of scalar/half gates. For two half rotors, use positive scalar lifts. Their signed first overlap at this ray is $(1+s\cdot Rt)/4$ with the two imaginary sign vectors chosen independently from all eight corners. The observed first pair occurs exactly when the dot product is $1$ or $-3$. Each counted line pair contributes two of the four sign choices, giving $2J/64$. These gates have $|h_3|=1$. [Native gate branches](native-projective-ambiguity.md)

If no diagonal line maps to a diagonal line, each image corner hits at most two corner lines with absolute dot product $1$. To see this, fix a target vector $u$ of norm $\sqrt3$ and orient each hit to give dot product $1$. Two distinct corners can differ in one coordinate or two. In the first case a component of $u$ vanishes and the other two signed components sum to one. Their squares sum to three, so their product is $-1$; their absolute values are different and neither equals one. This gives exactly the two hits differing in the zero component. In the second case the common coordinate has absolute value one. The other two signed components cancel and their squares sum to two, so both have absolute value one, making $u$ a cube corner. Thus $J\le8$ without a mapped diagonal.

For $K=6$ there is a mapped diagonal. Its image has absolute dot product $1$ or $3$ with all four target lines. The other three source lines have absolute dot product $1$ with the mapped line, hence $7\le J\le16$. A signed permutation gives $(K,J)=(24,16)$. When $K=8$ exactly one coordinate axis is aligned. By cube symmetries the remaining action is a planar rotation of angle $\theta$ about that axis, with $\theta$ away from multiples of $\pi/2$. The corner dot products then have the form $\pm1\pm2\cos\theta$ or $\pm1\pm2\sin\theta$. Magnitude $1$ or $3$ would force a sine or cosine equal to $0$ or $\pm1$. Thus $K=8$ gives $J=0$.

## Decoding and sharp tolerance

At depth three $p=1/4$. The total frequency is

$$
 P_0+P_1=\frac{3}{512}(16+2K+3J).
$$

The ranges above leave only one possible equality of $2K+3J$ between distinct pairs, namely $(2,4)$ and $(8,0)$. The former pair is impossible. In fact $K=2$ forces $J\le3$. The following elimination proves this implication.

Use the 48 signed coordinate–corner incidence equations for $K$. Since $K=2$, its two incidences use distinct axes and distinct corner lines within either side, and no diagonal is mapped to a diagonal. Therefore each $J$ hit is one of the 32 equations $s\cdot Rt=\pm1$ for the 16 line pairs. Select the two coordinate incidences and one of the diagonal hits. There are 27,648 such triples. Left and right cube rotations and transpose reduce them to 34 classes. In each projective quaternion chart write $F_j$ for the polynomial numerator of one of the 32 diagonal incidence equations. At least four of them vanish exactly when the coefficients of degrees zero through three in $\prod_j (X+F_j)$ vanish. Add these four coefficients to the ideal of the selected triple and saturate at the product of the other 46 coordinate-incidence polynomials, each nonzero because $K=2$. The result is the unit ideal for all 34 classes on the first three quaternion charts. The fourth chart consists of just the coordinate ray $(0,0,0,1)$, with $K=24$. The exact programs perform the coefficient arithmetic, saturation and remainder checks over $\mathbb Q$.

At depth one the total frequency is $J/32$. At depth two it is $(2K+16+J)/128$. The rays $(0,1,1,3)$ and $(1,2,3,9)$ have $(K,J)=(0,0),(1,0)$ and collide at depth one. The rays $(0,1,2,4)$ and $(1,2,3,9)$ have $(K,J)=(0,2),(1,0)$ and collide at depth two. Thus depth three is minimal for recovery of both geometric counts and their full depth profiles. Within depth one alone, the zero branch has probability zero at every ray.

Finally, the integer codes $2$ and $3$ both occur, at $(1,2,3,9)$ and $(0,1,1,4)$, with respective counts $(1,0)$ and $(0,1)$. All distinct codes differ by at least one integer. Therefore the minimum separation of total probabilities is exactly $3/512$. An error strictly below half this distance admits unique nearest-frequency decoding. The midpoint of these two attainable probabilities exhibits ambiguity at the closed endpoint. The fixed-depth six-prime theorem identifies the exact probabilities with limiting frequencies among positive zeta-zero occurrences counted with analytic multiplicity. Use of a finite-height frequency in this decoder requires its error relative to the limit to satisfy the stated threshold. [Fixed-depth six-prime theorem](https://github.com/the-omega-institute/trureturing-books/blob/02498d4825e2dd8216eaa861eb1fc0b28068c39a/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md#ou-six-prime-individual-gate-words)

## Verification

With SymPy 1.14.0 and Singular 4.4.1 the executable program checks the symmetry classes and all 102 saturation tests. The strict OmegaMath root `Omega.NativeBranchCode.decoder_witnesses` checks all four integer witnesses for collisions and sharp separation. Its fresh Lean 4.35.0 kernel replay has 81 transitive declarations and zero axioms. The global exclusion uses the rational elimination. [Integer witness root](OmegaNativeBranchCode.lean) · [Hosted replay](ReplayNativeBranchCode.lean) · [Elimination and decoding program](native-branch-code.py) · [Strict library](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8) · [Replay paths](arbitrary-starting-ray-counts.md)
