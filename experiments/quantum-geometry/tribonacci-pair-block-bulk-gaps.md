# The two pair-block bulk gaps of the Tribonacci chain are open for every $0<\rho<1$

Appendix O.2.6.1 of *Geometric Intuition of Quantum Computing* studies the bulk spectrum of the hopping chain whose bonds follow the Tribonacci word, with hoppings $(t_A,t_B,t_C)=(\rho^2,\rho,1)$. Let $\beta\approx1.83929$ be the real root of $\beta^3=\beta^2+\beta+1$. In this note $G_1$ and $G_2$ are the two bulk gaps of this chain in which the integrated density of states (IDS) is $\beta^{-3}+\beta^{-5}$ and $\beta^{-2}+\beta^{-3}-\beta^{-5}$, respectively.

This note continues [Two further gaps of the Tribonacci chain, and the fillings they select](tribonacci-pair-block-gaps.md), called the *earlier note* below. The first item in Section 11 of the earlier note says that for $0.474082109375<\rho\le1/2$ the bulk gap of type $G_1$ is seen only in floating point. Sections 0 to 11 prove that the gap is open there, which settles this item. Section 12 follows energy curves up to $\rho=1$ and proves that $G_1$ and $G_2$ are open for every $0<\rho<1$. The statements of the earlier note about finite open chains keep their ranges.

The evidence is labelled as follows.

- **derivation**: the argument is written out here.
- **exact computation**, with the name of the program: a finite computation with rigorous error bounds. This covers integer and rational arithmetic, intervals whose end points are rounded outward, ball arithmetic, and double-precision intervals with upward rounding.
- **floating point**: a number without error control, given for orientation only.
- **not checked**: a statement that has not been checked.

The programs are in `experiments/quantum-geometry/replay/`, and their names share the prefix `tribonacci-pair-block-bulk-gaps-`. The text omits this prefix: `window-certificate.py` stands for `tribonacci-pair-block-bulk-gaps-window-certificate.py`. The *older certificate* is [`tribonacci-pair-block-gaps-certificate.py`](replay/tribonacci-pair-block-gaps-certificate.py) in the same directory.

The *page* is Appendix O.2.6.1 of the book, "Bulk bands and end states at dimer filling", in the file `books/quantum-geometry/en/ch39-s05-s08-s06-s01-dimer-bulk-bands.md` at commit `bf1821c15dd1` of the book repository. Line numbers refer to that version. The Chinese page has the same line numbers.

## 0. Results

Write $e(\rho)=0.1556-1.557\rho$ and $J_\rho=[e(\rho)-\tfrac1{100},\,e(\rho)+\tfrac1{100}]$.

**Theorem 1.** For every $0.47\le\rho\le1/2$ and every word $x$ in the shift closure $X$, the operator $H_x(\rho)$ has no spectrum in $J_\rho$. The IDS in $J_\rho$ equals $\beta^{-3}+\beta^{-5}\approx0.20822$.
(Derivation: Sections 1, 2, 4 and 8. Exact computation: `window-certificate.py`; `window-crosscheck.c` uses a second algorithm.)

**Corollary.** $J_\rho$ lies in the same gap as the first pair-block bulk gap, which was already proved for $\rho\le\rho_1=6068251/12800000$. So $G_1$ is open on all of $0<\rho\le1/2$. On $0.47\le\rho\le1/2$ its width is greater than $1/50$.
(Derivation: Section 9. Exact computation: `window-overlap.py`.) The part $0<\rho<0.47$ is quoted from line 252 of the page and from the older certificate. For $0<\rho\le1/4$ it is a hand derivation in Section 4 of the earlier note, and a second reader has re-derived it (Section 13A).

**Theorem 2 (the gap edges at $\rho=1/2$).** At $\rho=1/2$ this gap contains $[-0.6341575,\,-0.611646]$. Its lower edge lies in $(-0.634158,\,-0.6341575)$ and its upper edge in $(-0.611646,\,-0.611645)$. So its width is between $0.0225115$ and $0.022513$.
(Derivation: Section 7. Exact computation: `window-certificate.py`.)

**Extension (Section 12).** The same method, followed along energy curves up to $\rho=1$, shows that $G_1$ and $G_2$ are open on $0.47\le\rho<1$. Together with the ranges already proved in the book, both gaps are open for every $0<\rho<1$.
(Derivation: Section 12. Exact computation: `curve-certificate.py` and `curve-crosscheck.py`.)

The three kinds of blocks can share one cone. For $n=6$ this holds on all of $[0.47,1/2]$ (exact computation, `window-certificate.py`). Blocks of level $n>6$ are products of blocks of level $6$, so it holds for them too (derivation). The arc cannot be chosen at will: the shortest arc that covers the three attracting directions contains the repelling direction and does not work. See Section 10.

## 1. Conventions and two lemmas on words

$W=\sigma^\infty(A)$ with $\sigma(A)=AB$, $\sigma(B)=AC$, $\sigma(C)=A$. $X$ is the set of two-sided infinite words all of whose finite factors occur in $W$. With $(t_A,t_B,t_C)=(\rho^2,\rho,1)$,

$$(H_xu)_j=t_{x_{j-1}}u_{j-1}+t_{x_j}u_{j+1}.$$

$H_x$ is bounded and self-adjoint, and its coefficients are real.

**Transfer matrices.** Take the state $\Phi_j=(u_j,\ t_{x_{j-1}}u_{j-1})^{\mathsf T}$, as in line 82 of the page, and write $f=(H_x-E)u$. From $t_{x_j}u_{j+1}=f_j+Eu_j-t_{x_{j-1}}u_{j-1}$ one gets

$$\Phi_{j+1}=M_{x_j}\Phi_j+\frac{f_j}{t_{x_j}}e_1,\qquad M_a=\begin{pmatrix}E/t_a&-1/t_a\\t_a&0\end{pmatrix},\qquad\det M_a=1. \tag{1}$$

$M_a$ depends only on the bond $a$. For a word $w=w_1\cdots w_L$ put $M_w=M_{w_L}\cdots M_{w_1}$, so $M_{uv}=M_vM_u$. Write $A_n=\sigma^n(A)$ and likewise $B_n$, $C_n$. From $A_{n+1}=A_nB_n$, $B_{n+1}=A_nC_n$ and $C_{n+1}=A_n$,

$$M(A_{n+1})=M(B_n)M(A_n),\quad M(B_{n+1})=M(C_n)M(A_n),\quad M(C_{n+1})=M(A_n).$$

The bond that is crossed first stands on the right, in the same order as in line 90 of the page.

On the projective line use the coordinate $\zeta=w/u\in\mathbb R\cup\{\infty\}$ of $\Phi=(u,w)^{\mathsf T}$. Crossing a bond with hopping $t$ is the map $\zeta\mapsto t^2/(E-\zeta)$.

**Lemma 1 (cutting into blocks)** (derivation). For every $n\ge0$, every $x\in X$ can be cut in exactly one way into blocks $\sigma^n(A),\sigma^n(B),\sigma^n(C)$ of level $n$. The sequence $y$ of block types, which is unique up to a shift, lies in $X$ again.

*Proof.* Take $n=1$ first. Each $\sigma(a)$ begins with $A$ and contains no other $A$. Since $W=\sigma(W)$, cutting $W$ before every $A$ gives the pieces $\sigma(W_0),\sigma(W_1),\dots$ in order. The only pieces are $AB$, $AC$ and $A$, and the sequence of piece types is $W$. This cutting shows that $W$ has no two adjacent letters both different from $A$. Let $x\in X$. The two-letter factors of $x$ occur in $W$, so $x$ has no two adjacent letters both different from $A$ either, and $A$ occurs infinitely often in both directions. Cut $x$ before every $A$. Each piece together with the first letter $A$ of the next piece is a factor of $x$ and hence occurs in $W$, so the piece is $AB$, $AC$ or $A$. This gives $x=\sigma(y)$ up to a shift. Each $\sigma(a)$ contains only its first letter $A$, so cuts can be made only before the letters $A$, and the cutting is unique. It remains to show that $y\in X$. For a finite factor $y_i\cdots y_j$ of $y$, the word $\sigma(y_i\cdots y_j)A$ is a factor of $x$ and therefore occurs in $W$. It begins and ends with $A$, and the cuts inside it are cuts of $W$, so $y_i\cdots y_j$ is a factor of the sequence of piece types of $W$, which is $W$. Repeating the step $n$ times gives the claim. $\square$

Line 256 of the page uses this cutting ("cutting the fixed point before each $A$ and desubstituting returns the fixed point"). There it is stated for the fixed point only; the step for two-sided words in $X$ is added here. Line 210 of the page obtains the existence of a tiling from compactness. It gives neither uniqueness nor the adjacencies.

**Lemma 2 (adjacencies)** (derivation). The only two-letter factors of the words in $X$ are $AA,AB,AC,BA,CA$, and all five occur.

*Proof.* $B$ and $C$ occur only as the last letters of $\sigma(A)=AB$ and $\sigma(B)=AC$, so the letter before them is $A$. The next piece begins with $A$, so the letter after them is $A$ as well. Only $AA$ is left. All five occur in $W=ABACABAAB\cdots$. $\square$

The program checks this in another way. Starting from $AB$ it computes the closure of the set of two-letter factors under $\sigma$ and obtains the same five (exact computation).

## 2. A strict cone family keeps the energy out of the spectrum

A closed arc on the projective line means a proper closed arc: it has nonempty interior, and so has its complement. Every such arc is a cone $\{\alpha v+\gamma w:\alpha,\gamma\ge0\}$, and one can take $\det(v,w)=1$.

**Theorem A** (derivation). Fix $0<\rho<1$, a real number $E$ and $n\ge0$. Suppose that closed arcs $K_A,K_B,K_C$ satisfy

$$M(\sigma^n(X))\,K_Y\subset\operatorname{int}K_X \tag{2}$$

for all five adjacencies "$Y$ followed by $X$". Then there is a $\delta>0$, depending only on $\rho,E,n$ and the three arcs, such that $\|(H_x-E)\varphi\|\ge\delta\|\varphi\|$ for every $x\in X$ and every $\varphi\in\ell^2(\mathbb Z)$. Hence $E$ is not in the spectrum of any $H_x$, and $\|(H_x-E)^{-1}\|\le1/\delta$. (In (2) and below, $X$ and $Y$ are letters when they index blocks or arcs; in $x\in X$ the symbol $X$ is still the shift closure.)

*Proof.*

**Step 1: each adjacency gives a positive definite increment.** For $X\in\{A,B,C\}$ let $P_X=(v_X,w_X)$ with $\det P_X=1$, and let $q_X(\Phi)=z_1z_2$ for $\Phi=P_X(z_1,z_2)^{\mathsf T}$. Fix an adjacency $YX$ and write $M=M(\sigma^n(X))$ and $Q=P_X^{-1}MP_Y=\begin{pmatrix}a&b\\c&d\end{pmatrix}$, so $\det Q=1$.

First the signs of $Q$. The vector $v_Y$ lies in $K_Y$ and its image lies in $\operatorname{int}K_X$, so $ac>0$. In the same way $w_Y$ gives $bd>0$. If $a$ and $b$ had opposite signs, some $s\in(0,1)$ would satisfy $sa+(1-s)b=0$, and the image of the direction $sv_Y+(1-s)w_Y$ in $K_Y$ would lie on a boundary line of $K_X$, which contradicts (2). So $a,b,c,d$ have the same sign and none of them is zero.

Let $\Phi=P_Yz$. With $ad=1+bc$,

$$q_X(M\Phi)-q_Y(\Phi)=(az_1+bz_2)(cz_1+dz_2)-z_1z_2=ac\,z_1^2+2bc\,z_1z_2+bd\,z_2^2 .$$

The quadratic form on the right has leading coefficient $ac>0$ and determinant $ac\cdot bd-(bc)^2=bc(ad-bc)=bc>0$, so it is positive definite. There are only five adjacencies, so there is a common $\kappa>0$ with

$$q_X(M\Phi)-q_Y(\Phi)\ge\kappa|\Phi|^2\quad\text{for all }\Phi\in\mathbb R^2\text{, not only in the cone}. \tag{3}$$

**Step 2: the recursion at the block boundaries.** Let $\varphi$ be real-valued with finite support and let $f=(H_x-E)\varphi$. Cut $x$ into blocks of level $n$ by Lemma 1. Let the $i$-th block have type $y_i$ and occupy the bonds $b_i\le j<b_{i+1}$, and put $\Psi_i=\Phi_{b_i}$. Applying (1) bond by bond gives

$$\Psi_{i+1}=M(\sigma^n(y_i))\Psi_i+g_i,\qquad |g_i|^2\le C_1\sum_{b_i\le j<b_{i+1}}|f_j|^2 .$$

The constant $C_1$ involves only the partial products inside the three kinds of blocks, and there are finitely many of them.

**Step 3: summation.** By Lemmas 1 and 2, $y_{i-1}y_i$ is one of the five adjacencies. By (3) and $|q(\Phi+g)-q(\Phi)|\le C_2(|\Phi||g|+|g|^2)$,

$$q_{y_i}(\Psi_{i+1})-q_{y_{i-1}}(\Psi_i)\ \ge\ \kappa|\Psi_i|^2-C_3(|\Psi_i||g_i|+|g_i|^2)\ \ge\ \tfrac\kappa2|\Psi_i|^2-C_4|g_i|^2 .$$

Sum over all $i\in\mathbb Z$. Since $\varphi$ has finite support, $\Psi_i=0$ for large $|i|$, and the left side telescopes to $0$. So $\sum_i|\Psi_i|^2\le(2C_4/\kappa)\sum_i|g_i|^2\le C_5\|f\|^2$.

**Step 4: the sites inside the blocks.** Every site belongs to exactly one complete block. For $b_i\le j<b_{i+1}$ the state $\Phi_j$ is a partial product of the block applied to $\Psi_i$, plus a linear combination of the values of $f$ in the block. There are finitely many partial products, so $\|\varphi\|^2\le\sum_j|\Phi_j|^2\le C_6\sum_i\bigl(|\Psi_i|^2+\sum_{b_i\le j<b_{i+1}}|f_j|^2\bigr)\le\delta^{-2}\|f\|^2$.

**Step 5: conclusion.** The coefficients of $H_x$ are real, so for complex-valued $\varphi$ apply the estimate to the real and the imaginary part separately. The $\varphi$ with finite support are dense and $H_x$ is bounded, so the estimate holds for all $\varphi\in\ell^2$. Hence $H_x-E$ is injective with closed range. It is self-adjoint, so the orthogonal complement of its range is its kernel, which is zero. So it is invertible, and the norm of the inverse is at most $1/\delta$. Neither $x$ nor the positions of the block boundaries appear in the constants. $\square$

Remarks:

- **Incomplete blocks** do not occur. A two-sided infinite word is tiled exactly by complete blocks. The phase only decides where the block boundaries lie, and $\delta$ does not depend on it.
- The proof does not use invariant directions, exponential dichotomies, Johnson's theorem, or a result from the literature such as "there is no polynomially bounded solution".
- The blocks of level $n$ can be replaced by any other finite family of blocks. The argument does not change as long as the tiling and the list of adjacencies are known.
- If the three arcs are equal, $K_A=K_B=K_C=K$, then (2) reduces to three conditions: $M(\sigma^n(X))K\subset\operatorname{int}K$ for $X=A,B,C$. The list of adjacencies is then not needed.

**Corollary A** (derivation). If (2) holds for every $E$ in a closed interval $J$, where the arcs and $n$ may depend on $E$, then $J$ contains no spectrum, and the distance from the midpoint of $J$ to the common spectrum is greater than $|J|/2$. (All $H_x$ with $x\in X$ have the same spectrum, line 228 of the page. This is called the common spectrum.)

## 3. Comparison with the page from line 210 on

Lines 210 to 226 of the page derive the exponential decay of the Green function from one common cone. For a cone family indexed by adjacencies, the following points change.

1. **Line 210, the tiling.** The page needs only that every hull word can be tiled by the three tiles. The cone family also needs that only five adjacencies of blocks occur, so Lemmas 1 and 2 have to be used instead.
2. **Line 212, first sentence, "the signed determinant-one tile matrices have positive entries".** This has to become: the four entries of $P_X^{-1}M(\sigma^n(X))P_Y$ have the same sign. The basis at the start is determined by the previous block $Y$, and the basis at the end by the present block $X$. The sign need not be known in advance. All positive and all negative are both fine, because $\pm Q$ give the same projective map and the same quadratic form.
3. **Line 212, contraction of slopes.** The bound $(ad+bc)^{-1}<1$ on the derivative holds for each adjacency. Along the sequence of blocks the bases match end to end, and the contraction constant is the worst of the five.
4. **Line 212, inverses conjugated by $\operatorname{diag}(1,-1)$.** The inverse map sends the complement of $K_X$ into the interior of the complement of $K_Y$. The order of the indices is reversed.
5. **Line 212, the two invariant lines.** At a block boundary the first line lies in $K_Y$ and the second in the complement of $K_Y$, where $Y$ is the type of the block on the left of the boundary. The angular separation is the smallest over the three types.
6. **Lines 214 to 226, the Wronskian, the kernel, and the row and column sums.** Nothing changes.
7. **Line 230, constancy of the IDS.** There the energy $E_0$ is fixed and only the term $4|\rho-\rho'|$ appears. Here the energy moves with $\rho$, and the term becomes $4|\rho-\rho'|+|E-E'|$. See Section 9.

The proof in Section 2 replaces items 2 to 6 by one quadratic form. It takes no limiting directions and writes down no Green function. If exponential decay is wanted as well, conjugate with an exponential weight as in lines 65 and 254 of the page; this works because $\delta>0$ is uniform in the phase.

For this gap one common cone is in fact enough (second table of Section 5, $n=6$). But the text of the page from line 210 on cannot be reused by changing the cone data only. Three things have to be replaced.

- **The cone and the level.** Use the common cone of the second table in Section 5, with $n=6$.
- **The signs.** Line 212 of the page says that the signed tile matrices have positive entries. The sign is fixed in line 96 as $(-1)^{L-\#A}$, where $L$ is the length of the tile and $\#A$ is the number of letters $A$ in it. This sign was chosen for the dimer gap and is wrong for $G_1$.

  With the common cone, the common sign of the four entries is $(-1)^{k_X}$, where $k_X$ is the half-turn number of Section 8 (derivation). The reason is that $\tilde M(\sigma^n(X))$ sends the lift $\tilde K$ of the cone into $\tilde K+k_X\pi$, and after an odd number of half turns the image is a vector of the cone multiplied by $-1$. For $n=6$, $(k_A,k_B,k_C)=(35,29,19)$ (exact computation, `window-certificate.py`), so all entries of the three tile matrices are negative. The signs of the page, however, are $+,-,-$: the lengths are $44,37,24$, and $\#A$ is the length one level lower, $24,20,13$ (derivation).

  A higher level does not help (derivation). When the level goes up by one, $k_X$ and $L-\#A$ both change by $(a,b,c)\mapsto(a+b,\,a+c,\,a)$. Their sum modulo $2$ is $(1,0,0)$ for $n=6$, then $(1,1,1)$, $(0,0,1)$, $(0,1,0)$, and then $(1,0,0)$ again. It is never zero. So for every $n\ge6$ at least one tile has a sign that disagrees with the convention of the page.

  The remedy is to write the sign as $(-1)^{k_X}$, or to say only that the four entries have the same sign. Since $\pm Q$ give the same projective map, the contraction argument that follows does not change.
- **The source of the IDS.** See item 7 above.

## 4. The test for image arcs

The certificate pushes the **whole arc** forward bond by bond, not its two end points.

**Notation.** An arc is written as an ordered pair $(lo,hi)$. It runs from $lo$ in the increasing direction to $hi$. If $lo>hi$, it passes through $\infty$.

**One bond.** The map $\zeta\mapsto t^2/(E-\zeta)$ is the composition of the three maps $\zeta\mapsto\zeta-E$, $x\mapsto-1/x$ and $y\mapsto t^2y$. All three are orientation-preserving homeomorphisms of the circle $\mathbb R\cup\{\infty\}$, so the image of an arc is the arc from the image of $lo$ to the image of $hi$. The translation fixes $\infty$; multiplication by $t^2>0$ fixes $0$ and $\infty$.

**Boxes.** Let $t^2$ and $E$ each range over an interval. In every step the lower end takes its smallest value and the upper end its largest, and both are then rounded outward to integer multiples of $10^{-30}$. The resulting arc contains the image arcs for all $(\rho,E)$ in the box, for the following reasons.

- An arc that does not pass through $\infty$ still does not after a translation, nor after multiplication by a positive number. The union of these arcs is the interval between the two outermost ends.
- If an arc passes through $\infty$, both of its ends move outward. The union is again the arc between the outermost ends, unless the two ends meet or cross. In that case the union is the whole circle, and the program reports `Full` and counts a failure.
- Whether an arc passes through $\infty$ after the reciprocal is decided by whether it contains $0$ before. The program reads this off the signs of the two ends. An end that is exactly $0$ is first moved outward by one unit.

**Lemma 3 (sufficiency)** (derivation). In a box, start from $K_Y$, push through all bonds of the block $\sigma^n(X)$, and call the resulting arc $J$. If `Full` was never reported and $J\subset\operatorname{int}K_X$, then $M(\sigma^n(X))K_Y\subset\operatorname{int}K_X$ for **every** $(\rho,E)$ in the box.

*Proof.* Fix $(\rho,E)$. By induction the image of $K_Y$ under the first $j$ bonds, as a set, is contained in the arc of step $j$. The last step gives the claim. $\square$

So images that wind around the projective line are not overlooked. Two situations have to be excluded:

- Both end points are sent into $K_X$, but the image arc goes round the other side. Here directed arcs are pushed forward and the last step tests the whole arc, so this counts as a failure. A test of the two end points alone would miss it.
- The image for a single $(\rho,E)$ is always a proper arc, but the images for all points of the box together may cover the whole circle. Then the two ends of the enclosing arc meet or cross, and the program reports `Full`.

The second program pushes no arcs. It uses the multiplied matrices, and its test is that the four numbers in Step 1 of Section 2 have the same sign.

**Lemma 4** (derivation). Let $\det(v_X,w_X)>0$ and $\det(v_Y,w_Y)>0$. Then (2) is equivalent to the condition that the four numbers $\det(Mv_Y,w_X)$, $\det(v_X,Mv_Y)$, $\det(Mw_Y,w_X)$, $\det(v_X,Mw_Y)$ have the same sign and none of them is zero.

*Proof.* After division by $\det(v_X,w_X)$ they are the coordinates $a,c,b,d$ of $Mv_Y$ and $Mw_Y$ in the basis $(v_X,w_X)$. Necessity is shown in Step 1 of Section 2. For sufficiency, suppose the four numbers have the same sign. Then the two coordinates of the image of $\alpha v_Y+\gamma w_Y$, with $\alpha,\gamma\ge0$ not both zero, have the same sign and are not zero. $\square$

## 5. The interval certificate

`window-certificate.py` uses only the Python standard library, and all its arithmetic is in integers and rational numbers. It takes about 3 seconds. All 58 checks pass, and the last line is `RESULT: as stated`.

**Range.** The interval $[0.47,0.5]$ of $\rho$ is divided into six rows, and each row into 100 equal boxes. The energy interval of the box $[\rho_a,\rho_b]$ is $[e(\rho_b)-\frac1{100},\,e(\rho_a)+\frac1{100}]$. Since $e$ is decreasing, this covers $J_\rho$ for every $\rho$ in the box. The six rows fit together without gaps, and $0.47<\rho_1<0.5$.

**A cone family, $n=8$ (block lengths 149, 125, 81).** $K_A=[0.2\to\infty\to-1]$, $K_B=[a,1]$, $K_C=[-1,b]$.

**One common cone, $n=6$ (block lengths 44, 37, 24).** $K=[a\to\infty\to b]$ with the same pair $a,b$.

The two cone tables are printed together. The first of the two columns of inclusions belongs to the cone family and is called the first table in the text; the second belongs to the common cone and is called the second table.

| Range of $\rho$ | $a$ | $b$ | Cone family $n=8$: inclusions passed | Common cone $n=6$: inclusions passed |
| :--- | ---: | ---: | ---: | ---: |
| $[0.470,0.475]$ | $-0.247$ | $-0.371$ | $500/500$ | $500/500$ |
| $[0.475,0.480]$ | $-0.250$ | $-0.374$ | $500/500$ | $500/500$ |
| $[0.480,0.485]$ | $-0.252$ | $-0.377$ | $500/500$ | $500/500$ |
| $[0.485,0.490]$ | $-0.254$ | $-0.381$ | $500/500$ | $500/500$ |
| $[0.490,0.495]$ | $-0.257$ | $-0.384$ | $500/500$ | $500/500$ |
| $[0.495,0.500]$ | $-0.259$ | $-0.388$ | $500/500$ | $500/500$ |

(Exact computation, `window-certificate.py`.) Every box is tested for the five adjacencies. For the common cone only three of the five inclusions are different. The smallest angle between an end of an image arc and an end of its cone is $0.107^\circ$ for the family and $0.101^\circ$ for the common cone (floating point), while the rounding errors are of order $10^{-30}$.

Each of the two tables proves the first sentence of Theorem 1 by itself. By Lemma 3, (2) holds for every $\rho\in[0.47,1/2]$ and every $E\in J_\rho$, and Theorem A applies.

The program also makes 60 spot checks. It draws a box, a point $(\rho,E)$ of the box and a point of the cone at random and computes the image in exact fractions. Every image lies in the arc given by the program (exact computation).

## 6. A second algorithm

`window-crosscheck.c` uses the cones of the same table. Its method and its arithmetic are both different:

- The block matrices are multiplied by the substitution rule. No arcs are pushed bond by bond.
- The test is that the four numbers of Lemma 4 have the same sign.
- The parameters are $\rho$ and $s=E-e(\rho)$, and boxes are bisected as needed. Every quantity is enclosed in the mean-value form $f(\text{centre})+f_\rho(\text{box})\Delta\rho+f_s(\text{box})\Delta s$.
- The arithmetic is in double-precision intervals. Rounding is upward throughout, and the negative of each lower end is stored. The program starts by testing the rounding direction.

**Results** (exact computation, `window-crosscheck.c`).

- Common cone ($n=6$): all six rows pass. The numbers of boxes are 1700952, 1742869, 1747027, 1788663, 1688973 and 1632141, about 49 s of processor time in total.
- Cone family ($n=8$): all six rows pass. The numbers of boxes are 45188128, 51525948, 56866118, 52659569, 52952413 and 43944429, about 35 min of processor time in total.
- Controls: the shortest arc $[28\to\infty\to-0.19]$ is refused, and so is an energy interval that crosses the upper gap edge.

The two programs share only the table of cone ends and the window $J_\rho$. The number of boxes is large because the mean-value form in double precision still overestimates considerably on each box, not because the margin is small.

## 7. The gap edges at $\rho=1/2$

**Inside the gap.** At $\rho=1/2$ the interval $[-0.6341575,-0.611646]$ is divided into 11 pieces, each with one common cone:

| Range of $E$ | $a$ | $b$ | $n$ |
| :--- | ---: | ---: | ---: |
| $[-0.6341575,-0.6340]$ | $0.5$ | $-0.392$ | 10 |
| $[-0.6340,-0.6335]$ | $0.182$ | $-0.392$ | 8 |
| $[-0.6335,-0.632]$ | $-0.17$ | $-0.39$ | 8 |
| $[-0.632,-0.628]$ | $-0.25$ | $-0.39$ | 8 |
| $[-0.628,-0.62]$ | $-0.27$ | $-0.38$ | 8 |
| $[-0.62,-0.615]$ | $-0.26$ | $-0.37$ | 8 |
| $[-0.615,-0.6125]$ | $-0.26$ | $-0.37$ | 8 |
| $[-0.6125,-0.6119]$ | $-0.255$ | $-0.365$ | 8 |
| $[-0.6119,-0.6117]$ | $-0.253$ | $-0.367$ | 8 |
| $[-0.6117,-0.61165]$ | $-0.252$ | $-0.371$ | 9 |
| $[-0.61165,-0.611646]$ | $-0.252$ | $-0.371$ | 9 |

All of them pass (exact computation, `window-certificate.py`), so there is no spectrum in this interval.

**Outside the gap.** **Lemma 5** (derivation). Suppose that the bond word of an open chain is a factor of words in $X$ and that the chain has at least three eigenvalues in the open interval $(E_1,E_2)$. Then the common spectrum meets $(E_1,E_2)$.

*Proof.* Three eigenvectors have a nonzero combination $\psi$ that vanishes at the first and at the last site of the chain. Extended by zero it satisfies $(H_x-E_m)\psi=(H_F-E_m)\psi$, where $E_m$ is the midpoint, and the norm is less than $\frac{E_2-E_1}2\|\psi\|$. So the distance from $E_m$ to the spectrum is less than $\frac{E_2-E_1}2$. $\square$ (Line 238 of the page has the same argument.)

The open chain with bond word $\sigma^{14}(A)$ (5769 sites) has 7 eigenvalues in $(-0.634158,-0.6341575)$, and the open chain with bond word $\sigma^{13}(A)$ (3137 sites) has 7 in $(-0.611646,-0.611645)$ (exact computation, the same program, with pivot intervals rounded outward). By Lemma 5 there is spectrum in both small intervals. This proves Theorem 2.

## 8. The gap label

**Lifting angles.** Write $(u,w)=r(\cos\phi,\sin\phi)$, so $\zeta=\tan\phi$. A bond acts as the shear $w\mapsto w-Eu$, then a rotation by $90^\circ$, then a diagonal scaling. Take the lift $\tilde M$ in which the shear fixes the vertical direction, the rotation by $90^\circ$ adds $\pi/2$ to $\phi$, and the scaling fixes both coordinate axes. $\tilde M$ is strictly increasing and commutes with $\phi\mapsto\phi+\pi$. For $\phi\in(-\frac\pi2+k\pi,\frac\pi2+k\pi)$ call $k$ the half-turn number. Starting from $\phi\in(-\frac\pi2,\frac\pi2)$, one bond leads to $\phi\in(0,\pi)$: into $(0,\frac\pi2)$ if $\zeta<E$ and into $(\frac\pi2,\pi)$ if $\zeta>E$. So **the half-turn number goes up by one exactly when $\zeta>E$**.

**Finite open chains.** For an open chain with $N$ sites start from $\zeta_1=0$ and let $\zeta_{j+1}=t_j^2/(E-\zeta_j)$. The numbers $d_j=\zeta_j-E$ satisfy $d_1=-E$ and $d_{j+1}=-E-t_j^2/d_j$, so they are the pivots of $H_F-E$. This requires that no $\zeta_j$ equals $E$, which means that no leading principal minor of $H_F-E$ is zero. The half-turn number is not defined at $\zeta=\infty$, and that is the same condition. By the law of inertia the number of eigenvalues above $E$ is the number of $j$ with $\zeta_j>E$, and it differs from the total half-turn number by at most one.

Energies $E$ that violate this requirement do not affect Theorem B (derivation). There are only countably many finite factors of the word, and each leading principal minor is a nonzero polynomial in $E$, so at most countably many $E$ are excluded. Condition (2) still holds at nearby energies, the integers $k_{YX}$ below do not change (the reason is at the end of this section), and the IDS is constant in a gap. So $E$ can first be moved to a value that is not excluded.

**The half-turn number of a block.** Suppose that (2) holds. Let $\tilde K_X$ be the lift of $K_X$ whose lower end has its angle in $[-\frac\pi2,\frac\pi2)$, namely $-\frac\pi2$ if the lower end is $\infty$; its length is less than $\pi$. The image is connected, so there is a unique integer $k_{YX}$ with $\tilde M(\sigma^n(X))\tilde K_Y\subset\operatorname{int}\tilde K_X+k_{YX}\pi$.

**Theorem B** (derivation). If (2) holds, then

$$1-\mathrm{IDS}(E)=\beta^{-n}\sum_{YX}k_{YX}f_{YX},\qquad f_{AB}=f_{BA}=\beta^{-2},\quad f_{AC}=f_{CA}=\beta^{-3},\quad f_{AA}=\beta^{-4}.$$

*Proof.* Take $m$ consecutive complete blocks of level $n$ in some $x\in X$. $\tilde M$ is monotone and commutes with $+\pi$, so the half-turn numbers of two initial values differ by at most one. Starting inside $\tilde K$, the total half-turn number is the sum of the $k_{y_{i-1}y_i}$ over the blocks plus a bounded amount. The sequence of block types lies in $X$ (Lemma 1), and its two-letter factors have uniform frequencies $f_{YX}$. The mean block length is $\sum_Xf_X|\sigma^n(X)|=\beta^n$, because $(f_A,f_B,f_C)=(\beta^{-1},\beta^{-2},\beta^{-3})$ is an eigenvector of the substitution matrix for $\beta$ whose entries add up to $1$. For the frequencies, $B$ and $C$ have $A$ on both sides, so the first four are $f_B$ or $f_C$, and $f_{AA}=\beta^{-1}-\beta^{-2}-\beta^{-3}=\beta^{-4}$. The eigenvalue counts of finite open chains divided by $N$ converge to the IDS, see line 228 of the page. $\square$

**Values.** For the common cone with $n=6$, $k_{YX}$ depends only on $X$. At the centres of all six rows $k_A=35$, $k_B=29$, $k_C=19$ (exact computation). The block lengths are 44, 37 and 24, so the contributions of the blocks to the number of levels below $E$ (block length minus half-turn number) are $9,8,5$. Hence

$$\mathrm{IDS}=\beta^{-6}\bigl(9\beta^{-1}+8\beta^{-2}+5\beta^{-3}\bigr)=\beta^{-6}(\beta^3+\beta)=\beta^{-3}+\beta^{-5}.$$

The middle step can be done by hand: $1=\beta^{-1}+\beta^{-2}+\beta^{-3}$, $\beta=2\beta^{-1}+2\beta^{-2}+\beta^{-3}$, $\beta^2=4\beta^{-1}+3\beta^{-2}+2\beta^{-3}$, $\beta^3=7\beta^{-1}+6\beta^{-2}+4\beta^{-3}$.

The five integers of the cone family with $n=8$ give the same value, and so do the 11 pieces at $\rho=1/2$ (exact computation, compared in $\mathbb Z[\beta]$). As a further check, for the cone family with $n=8$ the block length minus the half-turn number is $31,26,16,31,32$ for the adjacencies $AA,AB,AC,BA,CA$. This is exactly the number $\#C+\#BAB$ in the block, where a $BAB$ is counted in the block that contains its last letter (exact computation, the same program).

**Constancy on the whole region.** The region covered by the boxes of one row, $\{(\rho,E):\rho\text{ in this row},|E-e(\rho)|\le\frac1{100}\}$, is connected. Condition (2) holds everywhere on it, and the arcs used in one row are fixed. For each integer $k$, the points $(\rho,E)$ with $\tilde M(\sigma^n(X))\tilde K_Y\subset\operatorname{int}\tilde K_X+k\pi$ form an open set, because $\tilde K_Y$ is compact and $\tilde M$ depends continuously on $(\rho,E)$. Since $\tilde K_X$ is shorter than $\pi$, the open sets for different $k$ are disjoint. Together they cover this connected region, so only one $k$ occurs, and $k_{YX}$ does not change (derivation). Two neighbouring rows give the same IDS at their common $\rho$. So the IDS equals $\beta^{-3}+\beta^{-5}$ on the whole window. This argument does not depend on the older certificate.

The IDS is strictly between $0$ and $1$, so there is spectrum above and below $J_\rho$, and $J_\rho$ lies in a genuine bounded gap.

## 9. This is the same gap as the one below $\rho_1$

**The overlap.** For each of its boxes the older certificate (experiments repository, commit `732dc43d84ba`, `replay/tribonacci-pair-block-gaps-certificate.py`, table `LONG_G1_L40`) gives $E_1<E_2$ such that open chains with at least 40 bonds have no eigenvalue in $[E_1,E_2]$ and exactly $n_1=\#C+\#BAB$ below it. So there is no bulk spectrum in $(E_1,E_2)$ (Corollary 1 in Section 6 of the earlier note).

There are 159 older boxes that meet $[0.47,\rho_1]$, and they cover this range end to end. `window-overlap.py` first checks the SHA-256 digest of the older program and then uses it to rerun every box at both energies; all pass. It also checks that $[E_1,E_2]\subset J_\rho$ for every $\rho\ge0.47$ in a box, with $E-e(\rho)$ between $-0.007186$ and $-0.006524$ (exact computation).

So for every $0.47\le\rho\le\rho_1$ the older interval and $J_\rho$ lie in the same connected component of the complement of the common spectrum: **they are in the same gap**.

**Constancy along $\rho$.** Suppose that at $(\rho,E)$ the distance from $E$ to the common spectrum is greater than $\eta$, and that $4|\rho-\rho'|+|E-E'|\le\eta$. By line 230 of the page, finite chains satisfy $\|H_F(\rho)-H_F(\rho')\|\le4|\rho-\rho'|$. (For $\rho,\rho'\le1/2$ one has $|\rho^2-\rho'^2|\le|\rho-\rho'|$, so $2|\rho-\rho'|$ is enough; this is not needed here (derivation).) By Weyl's inequality the number of eigenvalues below $E'$ at $\rho'$ lies between the numbers below $E-\eta$ and below $E+\eta$ at $\rho$. Divide by the number of sites and take the limit. Both ends are values of the IDS in the gap, and they are equal. So the IDS is locally constant on the open set where $E$ is not in the common spectrum at $\rho$. The set $\{(\rho,E):0.47\le\rho\le\frac12,|E-e(\rho)|\le\frac1{100}\}$ is connected and meets the older intervals, so the IDS equals the older value $\beta^{-3}+\beta^{-5}$ everywhere on it. This is a second proof, besides the one in Section 8.

**A third way to see it.** The IDS is constant on a gap and increases strictly across every point of the spectrum (line 258 of the page). So two gaps at the same $\rho$ with the same IDS are the same gap.

## 10. Controls that should fail

All of them are in `window-certificate.py`, at $\rho=1/2$ (exact computation).

**One: a common cone with the wrong arc.** The three kinds of blocks can share one cone (second table of Section 5). What fails is one natural choice of it. At $E=-0.6229$:

- The three attracting directions ($n=8$) are near $\zeta=29.0$, $-0.197$ and $-0.412$, and the common repelling direction is near $-0.34$ (floating point).
- The **shortest** arc that covers the three attracting directions, $[28\to\infty\to-0.19]$, fails for all $n=4,\dots,12$.
- The **other** arc, $[-0.33\to\infty\to-0.35]$, avoids the repelling direction. It passes for all $n=5,\dots,12$ and fails for $n=4$.

For $n\ge5$ the shortest arc has to fail, and this can be proved (derivation). If $MK\subset\operatorname{int}K$, then $M$ is hyperbolic and its repelling fixed point lies outside $K$. The second arc passes for $n=5$, and the blocks of higher level are products of blocks of level $5$. So for $n\ge5$ the repelling fixed point of every block matrix lies in $(-0.35,-0.33)$, and the shortest arc contains this interval. The failure therefore comes from the choice of the arc and not from the problem itself. For $n=4$ the failure is known only from the computation (exact computation).

Why one cone is enough (derivation, outline only): the three blocks of level $n$ have the common prefix $\sigma^{n-1}(A)$, which gets longer and longer, so the stable directions at the block boundaries tend to one direction as $n$ grows. Take the complement of a small neighbourhood of this direction as the cone. For large $n$ all three blocks send it into its interior.

**Two: one adjacency left out.** If any one adjacency is removed, the completeness check of the program refuses. This check is not a formality. For each removed adjacency the program exhibits an energy interval in which the other four inclusions hold for all $E$ and which nevertheless contains bulk spectrum (an open chain has at least three eigenvalues in it; use Lemma 5).

| Removed | Energy interval | $n$ | $K_A$ | $K_B$ | $K_C$ |
| :--- | :--- | ---: | :--- | :--- | :--- |
| $AB$ | $[-0.640,-0.638]$ | 0 | $[-0.15,0.11]$ | $[-0.15,0.11]$ | $[-2.08,-1.30]$ |
| $BA$ | $[-0.640,-0.638]$ | 0 | $[-0.15,0.11]$ | $[-0.52,-0.31]$ | $[-2.08,-1.30]$ |
| $AC$ | $[-1.078,-1.076]$ | 0 | $[-0.1,0]$ | $[-0.3,-0.2]$ | $[-0.1,0]$ |
| $CA$ | $[-1.078,-1.076]$ | 0 | $[-0.1,0]$ | $[-0.3,-0.2]$ | $[-1.1,-0.9]$ |
| $AA$ | $[-0.5132,-0.5131]$ | 5 | $[6.26,17.50]$ | $[-1.83,-1.47]$ | $[-0.82,-0.67]$ |

So when one of the five inclusions is missing, the conclusion of Theorem A can fail. When the removed inclusion is put back, all five sets of data fail.

**Three: energies at the gap edges.** There is bulk spectrum in the energy intervals $[-0.634158,-0.6341575]$ and $[-0.611646,-0.611645]$, so by Theorem A no $n$ and no cone can pass. For $n=4,\dots,11$ the program tries all cones of the three tables (the two of Section 5 and the one of Section 7) and also searches for a common cone whose complement surrounds the repelling direction. All of them fail. The single energies $-0.63416$ and $-0.611645$ (the gap edges in floating point) fail as well. The energy $-0.61165$ is inside the gap, less than $5\times10^{-6}$ from the upper edge, and there the certificate passes (table in Section 7).

**Four: another gap outside this one.** At $E=-0.6345$ a common cone passes, but the label is $-2-8\beta+5\beta^2\approx0.2006$ and not $\beta^{-3}+\beta^{-5}$. So a cone without its label could mistake another small gap for $G_1$.

## 11. Corollary: level counts and interval entropy of finite chains

(Derivation.) Let $\rho_1\le\rho\le1/2$, let $F$ be an actual finite open chain with at least 40 bonds, let $n_1=\#C+\#BAB$, and let $n_F$ be the number of levels below $e(\rho)$.

1. $F$ has at most two eigenvalues in $J_\rho$. (Three would force bulk spectrum in $J_\rho$, by the argument of Lemma 5.)
2. $|n_F-n_1|\le32$.
   *Proof.* At $\rho=\rho_1$ the older box gives exactly $n_1$ levels below some $E_1\in J_{\rho_1}$, so the number below $e(\rho_1)$ differs from $n_1$ by at most 2. Go from $u$ to $u'=u+\Delta$ with $5.557\,\Delta\le\frac1{100}$. By Weyl's inequality the number of levels below $e(u')$ at $u'$ lies between the numbers below $e(u')-4\Delta$ and below $e(u')+4\Delta$ at $u$. Since $|e(u)-e(u')|=1.557\,\Delta<4\Delta$, the number below $e(u)$ at $u$ lies between the same two numbers. The two energies are at distance at most $5.557\,\Delta\le\frac1{100}$ from $e(u)$, so both are in $J_u$, and by item 1 the two numbers differ by at most 2. So each step changes the number of levels below $e$ by at most 2. From $\rho_1$ to $1/2$ it takes only 15 steps, because $5.557\,(1/2-\rho_1)<0.1441$. In total this gives $2+15\times2=32$ (derivation). $\square$
3. Take the chemical potential $\mu=e(\rho)$. Its distance to the common spectrum is greater than $1/100$. The bound in lines 246 to 249 of the page gives $S(I)\le1200+34\log2<1224$ for the ground state with $n_1$ particles and every contiguous interval $I$, uniformly in the chain length, the starting point and the interval. Chains with fewer than 40 bonds have the trivial bound $40\log2$.

This does not say that the finite chains have a common gap, because end states can fall into $J_\rho$. For example, let $\rho=1/2$ and take the letters number 5000 to 10999 of $W$, counted from 0, as the bond word. The chain has 6001 sites. It has exactly one eigenvalue in $J_{1/2}$, and this eigenvalue lies in $(-0.62986,-0.62984)$ (exact computation, `second-reader-examples.py`). There is no bulk spectrum in $J_{1/2}$, so this is an end state: the eigenvector decays exponentially with the distance to the ends of the chain (derivation: after extension by zero the residual is supported on the two sites just outside the chain, and the argument is that of line 65 of the page). The older certificate stops at $\rho_1$, and the reason given in Section 11 of the earlier note is also about finite chains: at $\rho=1/2$ the factors of length $40$ to $60$ and the windows of $400$ bonds have no common energy window at the index $n_1$ (width $-0.0048$, floating point). What is proved here concerns the bulk spectrum.

## 12. Extension: $G_1$ and $G_2$ are open for every $0<\rho<1$

This section follows energy curves up to $\rho=1$ and treats $G_1$ and $G_2$ together.

In this section $x$ always means $1-\rho$. Two-sided words are now denoted by $y$, and the operator by $H_y(\rho)$. A gap is specified by its label $(a,b,c)$, and $\nu=a\beta^{-1}+b\beta^{-2}+c\beta^{-3}$ is the IDS in the gap. Let $\theta_0=\pi(1-\nu)$ and take the energy curve

$$E(x)=2\cos\theta_0+x\,p(x).$$

At $x=0$ all hoppings are $1$, and $2\cos\theta_0$ is exactly the energy at which the IDS is $\nu$.

| Gap | $(a,b,c)$ | $\nu$ | $2\cos\theta_0$ | $p(x)$ | $w$ |
| :--- | :--- | :--- | ---: | :--- | ---: |
| $G_1$ | $(-1,2,1)$ | $\beta^{-3}+\beta^{-5}$ | $-1.5871412$ | $2.195-0.628x+0.804x^2-1.220x^3$ | $1/100$ |
| $G_2$ | $(1,-1,1)$ | $\beta^{-2}+\beta^{-3}-\beta^{-5}$ | $-0.5651915$ | $0.7816-1.623x+0.283x^2+2.248x^3$ | $1/50$ |

$G_2$ is the second pair-block gap of line 252 of the page.

The constant term of $p$ comes from the following fact (derivation). The number $\eta$ in step 3 of Section 12.3 is zero if and only if $p(0)=-2\cos\theta_0\,(2\beta^{-1}+\beta^{-2})$, which is $2.194978$ for $G_1$ and $0.781646$ for $G_2$. The table uses $2.195$ and $0.7816$, and then $\eta$ is $-1.83\times10^{-5}$ and $2.40\times10^{-5}$ (exact computation, `curve-certificate.py`).

**Theorem 3.** Let $0.47\le\rho<1$ and $x=1-\rho$. For $G_1$ and $G_2$ and for every word $y\in X$, the operator $H_y(\rho)$ has no spectrum in $[E(x)-wx,\,E(x)+wx]$, and the IDS there equals $\nu$. So on $0.47\le\rho<1$ the width of $G_1$ is at least $(1-\rho)/50$ and the width of $G_2$ is at least $(1-\rho)/25$.
(Derivation: this section. Exact computation: `curve-certificate.py`; for the first part also `curve-crosscheck.py`.)

**Corollary.** Together with the ranges already proved in the book ($G_1$ up to $\rho_1$, $G_2$ up to $1/2$), $G_1$, $G_2$ and their chiral mirror images are open bulk gaps for **every** $0<\rho<1$. At $\rho=1$ the chain is uniform, its spectrum is $[-2,2]$ and it has no gap, so the range cannot be enlarged.

The ranges in the book come from the earlier note and the older certificate. The default run of the older certificate was repeated: all 72 checks pass, and the last line is `RESULT: as stated` (exact computation). The hand derivations of the earlier note for small $\rho$ ($G_1$ up to $1/4$, $G_2$ up to $3/10$) were re-derived by a second reader and hold (Section 13A).

The open problem `prob-ch39-p2e-fractal-horizon` in Appendix O.2.2 of the book, "Maximal entropy, return durations, and the horizon problem", asks which bulk gaps apart from the dimer gap are open for all $0<\rho<1$. The corollary gives two of them, four with the mirror images. It is not the complete answer.

### 12.1 The frame

Let $F=\begin{pmatrix}1&0\\\cos\theta_0&\sin\theta_0\end{pmatrix}$, so $\det F=\sin\theta_0>0$. At $x=0$ the matrix of every bond satisfies $F^{-1}MF=R_{\theta_0}$, the rotation by the angle $\theta_0$. From here on every matrix is written as $F^{-1}MF$. This is only a change of basis: arcs become arcs and inclusions are preserved, so Theorem A still applies. A prime denotes the derivative in $x$ along the curve, and $|\cdot|$ is the operator norm.

**One common cone** is used throughout: for each $x$ find a level $n$ and an arc $K$ with $M(\sigma^n(X))K\subset\operatorname{int}K$ for $X=A,B,C$.

### 12.2 First part: $x_*\le x\le0.53$

Take $x_*=4/410744\approx9.74\times10^{-6}$ for $G_1$ and $x_*=1.5/121415\approx1.24\times10^{-5}$ for $G_2$.

On a box $|x-x_0|\le r$ use $M(x)=M(x_0)+(x-x_0)M'(x_0)+\mathrm{Rem}$ with $|\mathrm{Rem}|\le\frac{r^2}2\sup|M''|$. $M(x_0)$ and $M'(x_0)$ are multiplied out by the substitution rule. The three suprema follow recursions from the product rule and are tightened with $|M'|\le|M'(x_0)|+r\sup|M''|$ and $|M|\le|M(x_0)|+r\sup|M'|$. The test is Lemma 4. A box that does not pass is halved. This is done for each of the three curves $E(x)$ and $E(x)\pm wx$, and each is covered completely:

| Gap | Curve | Boxes on $[0.1,0.53]$ (levels $n$) | Boxes on $[x_*,0.1]$ (levels $n$) |
| :--- | :--- | ---: | ---: |
| $G_1$ | $E(x)$ | 1055 (4 to 9) | 41 (9 to 20) |
| $G_1$ | $E(x)+x/100$ | 1454 (5 to 9) | 41 (9 to 20) |
| $G_1$ | $E(x)-x/100$ | 1807 (4 to 9) | 43 (9 to 20) |
| $G_2$ | $E(x)$ | 130 (4 to 7) | 25 (7 to 18) |
| $G_2$ | $E(x)+x/50$ | 158 (4 to 7) | 25 (7 to 18) |
| $G_2$ | $E(x)-x/50$ | 123 (4 to 7) | 25 (8 to 18) |

(Exact computation, `curve-certificate.py`, ball arithmetic with 320 bits.)

### 12.3 Second part: $0<x\le x_*$

For a block $U$ of level $n$ let $|U|$ be its length, let $m_U$ be the integer that starts from $(m_A,m_B,m_C)=(a,b,c)$ and follows the same recursion as the block lengths, and let $\Delta_U=\nu|U|-m_U$ and $G_U=M_U(0)^{-1}M_U'(0)$.

**Lemma 6** (derivation). Let $N_0,c_1,c_2$ be given. If the constants of steps 1 to 5 below satisfy the three inequalities (i), (ii), (iii), then for every $0<x\le c_1/|A_{N_0}|$ there are a level $n\ge N_0$ and a common cone $K$ such that all three blocks of level $n$ send $K$ into $\operatorname{int}K$.

*Proof.*

1. **The rotation.** $M_U(0)=R_{\theta_0|U|}=\pm R_{-\pi\Delta_U}$. Each step up in level multiplies the vector $(\Delta_A,\Delta_B,\Delta_C)$ by $S=\begin{pmatrix}1&1&0\\1&0&1\\1&0&0\end{pmatrix}$. The left eigenvector of $S$ for $\beta$ is $(\beta^{-1},\beta^{-2},\beta^{-3})$, and its inner product with $\Delta_0=(\nu-a,\nu-b,\nu-c)$ is $\nu-\nu=0$. The other two eigenvalues have modulus $\beta^{-1/2}$. So $|\Delta_U|\le C_\Delta\beta^{-n/2}$, where $C_\Delta$ is given explicitly by the eigenvectors. Let $\bar\Delta$ be the common upper bound for $n\ge N_0$.

2. **The first-order term.** If $U$ is crossed first and $V$ second, then $G_{UV}=G_U+M_U(0)^{-1}G_VM_U(0)$. Since $\det M_U=1$, $\operatorname{tr}G_U=0$, and one can write $G_U=\omega_UJ+\operatorname{sym}(z_U)$. Here $J$ is the rotation by $90^\circ$ and $\operatorname{sym}(z)v=z\bar v$, with the plane regarded as $\mathbb C$, so $|\operatorname{sym}(z)|=|z|$. Conjugation by the rotation $R_\phi$ does not change $\omega$ and turns $z$ into $e^{-2i\phi}z$. Hence
$$\omega_{UV}=\omega_U+\omega_V,\qquad z_{UV}=z_U+e^{2\pi i\Delta_U}z_V .$$
   For the letters there is a closed form (derivation). Let $(k_A,k_B,k_C)=(2,1,0)$. The derivative of $t_a=(1-x)^{k_a}$ at $x=0$ is $-k_a$, and one finds
$$\omega_a=-\frac{p(0)+2k_a\cos\theta_0}{2\sin\theta_0},\qquad z_a=-k_a+i\,\omega_a .$$
   On the curves $E(x)\pm wx$, $p(0)$ is replaced by $p(0)\pm w$.

3. **The part $\omega$.** Let $\eta=\beta^{-1}\omega_A+\beta^{-2}\omega_B+\beta^{-3}\omega_C$, with the values at level zero. As in step 1, $|\omega_U-\eta|U||\le C_\omega\beta^{-n/2}$.

4. **The part $z$.** Fix a complex number $\zeta\approx z_{A_{N_0}}/|A_{N_0}|$ and let $|z_U/|U|-\zeta|\le\tau_0$ for the three blocks of level $N_0$. By the recursion of step 2 and $|C_n|\le|B_n|\le|A_n|\le2|C_n|$,
$$\Bigl|\frac{z_{UV}}{|UV|}-\zeta\Bigr|\le\max\Bigl(\Bigl|\frac{z_U}{|U|}-\zeta\Bigr|,\Bigl|\frac{z_V}{|V|}-\zeta\Bigr|\Bigr)+\pi|\zeta||\Delta_{A_n}| .$$
   Only $\Delta_{A_n}$ appears on the right. Let $C_{\Delta,A}$ be the constant for the component $A$ in step 1, so $|\Delta_{A_n}|\le C_{\Delta,A}\beta^{-n/2}$. Summing the geometric series over $n\ge N_0$ gives the common upper bound (derivation)
$$\tau=\tau_0+\frac{\pi|\zeta|\,C_{\Delta,A}\,\beta^{-N_0/2}}{1-\beta^{-1/2}} .$$
   So $|G_U-|U|\operatorname{sym}(\zeta)|\le\varepsilon|U|$ with $\varepsilon=\tau+\sup|\omega_U|/|U|$, and $|G_U|\le\Gamma|U|$ with $\Gamma=|\zeta|+\varepsilon$.

5. **The second-order term.** Let $\Gamma'=\Gamma+c_1c_2$. Suppose that
   (iii) the three blocks of level $N_0$ satisfy $|M_U''|\le c_2|U|^2$ on $[0,c_1/|A_{N_0}|]$;
   (i) $\Gamma'^2+\tfrac12c_1c_2\Gamma'\le c_2$.
   Then $|M_U''|\le c_2|U|^2$ on $[0,c_1/|A_n|]$ for every $n\ge N_0$. The proof is by induction. Suppose this holds at level $n$ and let $x\le c_1/|A_{n+1}|$. The block $C_{n+1}=A_n$ is not a product; it inherits its bound from level $n$, because $[0,c_1/|A_{n+1}|]\subset[0,c_1/|A_n|]$ (derivation). The other two blocks are products $UV$. Now $x|U|\le c_1$, so $|M_U'|\le\Gamma'|U|$ and $|M_U|\le1+x\Gamma'|U|$. Insert this into $M_{UV}''=M_V''M_U+2M_V'M_U'+M_VM_U''$:
$$|M_{UV}''|\le c_2(|U|^2+|V|^2)+2\Gamma'^2|U||V|+c_2\Gamma'x|U||V|(|U|+|V|)\le c_2(|U|+|V|)^2,$$
   where the last step uses $x(|U|+|V|)\le c_1$ and (i).

6. **The cone.** For $0<x\le c_1/|A_{N_0}|$ choose $n\ge N_0$ with $c_1/|A_{n+1}|<x\le c_1/|A_n|$. Let $\xi=x|U|$; then $c_1/4<\xi\le c_1$. By steps 1, 4 and 5,
$$M_U(x)=\pm\bigl(1+\xi\operatorname{sym}(\zeta)+\mathrm{Err}\bigr),\qquad|\mathrm{Err}|\le\xi\varepsilon+\pi\bar\Delta(1+\xi\Gamma)+\tfrac12c_2\xi^2 .$$
   The matrix $\operatorname{sym}(\zeta)$ is symmetric with eigenvalues $\pm|\zeta|$ and orthogonal eigenvectors. Let $K$ be the cone with the eigendirection of $+|\zeta|$ as its axis and $45^\circ$ on each side. In the eigenbasis the vectors of $K$ are multiples of $(1,t)$ with $|t|\le1$, and the two coordinates of the image satisfy
$$|\text{first}|-|\text{second}|\ge(1+\xi|\zeta|)-|t|(1-\xi|\zeta|)-2|\mathrm{Err}|\ge2(\xi|\zeta|-|\mathrm{Err}|).$$
   So the image is in $\operatorname{int}K$ as soon as $c_1|\zeta|<1$ and $|\mathrm{Err}|<\xi|\zeta|$. The first condition follows from (i) (derivation): (i) gives $\Gamma'^2\le c_2$, and $\Gamma'\ge|\zeta|+c_1c_2\ge2\sqrt{c_1c_2|\zeta|}$, so $c_1|\zeta|\le\frac14$. For the second condition divide by $\xi$ and use $c_1/4<\xi\le c_1$. It then follows from
   (ii) $\dfrac{4\pi\bar\Delta(1+c_1\Gamma)}{c_1}+\varepsilon+\dfrac{c_1c_2}2<|\zeta|$. $\square$

(The error in $|\text{first}|-|\text{second}|$ in step 6: the vector $\mathrm{Err}(1,t)^{\mathsf T}$ has length at most $\sqrt2|\mathrm{Err}|$, and the absolute values of its two coordinates add up to at most $\sqrt2$ times its length, which gives $2|\mathrm{Err}|$.)

The values in the three inequalities are as follows (exact computation, `curve-certificate.py`, ball arithmetic). The output of the program calls $c_2$, $\Gamma$ and $\Gamma'$ `sigma`, `K` and `K'`.

| Gap | Curve | $N_0,\ c_1,\ c_2$ | $\lvert\zeta\rvert$ | Left side of (i), must be $\le c_2$ | Left side of (ii), must be $<\lvert\zeta\rvert$ | (iii): upper bound of $\lvert M''\rvert/\lvert U\rvert^2$, must be $\le c_2$ |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: |
| $G_1$ | $E(x)$ | $21,\ 4,\ 0.0032$ | $0.029570$ | $0.002161$ | $0.018431$ | $0.001047$ |
| $G_1$ | $E(x)+x/100$ | same | $0.029570$ | $0.002994$ | $0.026970$ | $0.001643$ |
| $G_1$ | $E(x)-x/100$ | same | $0.029570$ | $0.002990$ | $0.026932$ | $0.001639$ |
| $G_2$ | $E(x)$ | $19,\ 1.5,\ 0.028$ | $0.094879$ | $0.023159$ | $0.076689$ | $0.010551$ |
| $G_2$ | $E(x)+x/50$ | same | $0.094879$ | $0.026432$ | $0.087750$ | $0.012554$ |
| $G_2$ | $E(x)-x/50$ | same | $0.094879$ | $0.026448$ | $0.087801$ | $0.012554$ |

The program also tests the conclusions of the lemma directly. (iii) holds on the 30 levels starting at $N_0$, and at 100 points of $(0,x_*]$, the smallest of order $10^{-17}$, the level and the cone named by the lemma pass.

### 12.4 The end of the proof

- **The label** (derivation). Each of the three curves is continuous, and no point of any of them is in the common spectrum. By the Weyl argument of Section 9 the IDS is constant along each curve. Let $x\to0$ to find this constant. $|t_a(\rho)-1|\le1-\rho^2\le2x$, so $\|H_F(\rho)-H_F(1)\|\le4x$. The IDS of the uniform chain ($\rho=1$) is $\mathcal N(E)=1-\frac1\pi\arccos\frac E2$, which is continuous on $[-2,2]$. By Weyl's inequality the IDS at a point of a curve with energy $E$ is between $\mathcal N(E-4x)$ and $\mathcal N(E+4x)$. As $x\to0$ the energies of all three curves tend to $2\cos\theta_0$, so the IDS is $1-\theta_0/\pi=\nu$.
  A further check: at $\rho=1/2$ the three energies are rounded down to integer multiples of $10^{-30}$, and the IDS at these rational energies, computed from half-turn numbers, is exactly $\nu$ (exact computation, `curve-certificate.py`).
- **Between the two outer curves.** For every $\rho$ the IDS at $E(x)-wx$ and at $E(x)+wx$ is the same, namely $\nu$. The IDS increases strictly across every point of the common spectrum (line 258 of the page), so there is no spectrum between the two. A self-contained proof (derivation): write $E_1<E_2$ for the two energies and suppose that $E_0\in(E_1,E_2)$ is in the spectrum of $H_y$. Take $\varphi$ with finite support and $\delta>0$ such that $\|(H_y-E_0)\varphi\|<\delta\|\varphi\|$ and $(E_0-\delta,E_0+\delta)\subset(E_1,E_2)$. Take a factor of $y$ that contains all bonds of the support and one more bond on each side of it. This factor recurs in $W$ with bounded gaps, so for large $N$ an open chain with $N$ sites contains at least $cN$ copies of it, where $c>0$ does not depend on $N$ and the sites of the copies, including the two outer ones, are pairwise disjoint. Place $\varphi$ on the $i$-th copy and call it $\varphi_i$. Then $(H_F-E_0)\varphi_i$ is a translate of $(H_y-E_0)\varphi$ and is supported on the sites of the $i$-th copy. So the $\varphi_i$ are pairwise orthogonal, the $(H_F-E_0)\varphi_i$ are pairwise orthogonal too, and on the span of the $\varphi_i$ one has $\|(H_F-E_0)\psi\|<\delta\|\psi\|$ for $\psi\ne0$. Hence $H_F$ has at least $cN$ eigenvalues in $(E_1,E_2)$, and the IDS increases by at least $c$. This contradicts the equality of the IDS on the two curves.
- **These are the known gaps.** The reason is the label: two gaps at the same $\rho$ with the same IDS are the same gap. The energy intervals do not meet. At every $\rho$ of the common range the interval of the older certificate lies strictly below the window of Theorem 3: 159 boxes on $[0.47,\rho_1]$ for $G_1$ and 31 boxes on $[0.47,1/2]$ for $G_2$ (exact computation, `second-reader-ranges.py`). At $\rho=1/2$, for example, the older interval of $G_2$ is about $[-0.42721,-0.42518]$ and the new window is about $[-0.41427,-0.39427]$. For $G_1$ there is also a connection that does not use the label: for $0.47\le\rho\le\rho_1$ both intervals are contained in $J_\rho$, where there is no spectrum (exact computation, the same program).

### 12.5 A second method and controls

`curve-crosscheck.py` pushes arcs in integer arithmetic as in Section 4. It uses no matrix products and no Taylor expansion. It works on the two-dimensional window directly: for every $x$ and **every** $E$ with $|E-E(x)|\le wx$, one common arc passes. It covers $1/110000\le x\le0.53$, which contains the whole range of the first part (exact computation):

| Range of $x$ | $G_1$: boxes (levels) | $G_2$: boxes (levels) |
| :--- | ---: | ---: |
| $[1/1000,\ 0.53]$ | 1348 (6 to 15) | 1260 (5 to 13) |
| $[1/110000,\ 1/1000]$ | 943 (15 to 20) | 943 (13 to 19) |

The constants of Lemma 6 are computed by `curve-certificate.py` in ball arithmetic. There are two further checks.

- The sample tests above (exact computation).
- A second reader wrote `second-reader-lemma6.py` from the statement of the lemma and recomputed all constants. $|\zeta|$ and the left sides of (i) and (ii) agree with the table above in every printed digit, and the upper bounds for (iii) are smaller (exact computation).

Controls: add or subtract $0.05$ (for $G_1$) or $0.25$ (for $G_2$) to $p$. The half-widths predicted by the first-order term are about $0.0360x$ and $0.1820x$, and by this prediction the shifted energies should have left the gap. The program does not test that prediction. What it tests is that inequality (ii) does not hold, and that $[0.001,0.0011]$ still has no complete cover after five bisections (exact computation, `curve-certificate.py`).

**The limit of the gap width** (floating point; the derivation is only an outline). The first-order term predicts that the ratio of the half-width to $x$ tends to $2\sin\theta_0\,|\zeta_\infty|$ as $x\to0$, where $\zeta_\infty=\lim_nz_{A_n}/|A_n|$. This is about $0.0360$ for $G_1$ and $0.1820$ for $G_2$. On an open chain with $4\times10^6$ bonds, with the third level on each side of $E(x)$ taken as the gap edge (a finite chain has at most two levels in the gap), the ratio at $\rho=0.99$ and $0.995$ is $0.0363$ and $0.0361$ for $G_1$, and $0.1807$ and $0.1814$ for $G_2$. The counting program is not archived.

## 13. What is not settled

1. The question in the first item of Section 11 of the earlier note leaves no mathematical gap. The argument has been read by a second reader, and the main computations were repeated with separately written programs (Section 13A). Nothing has been formalized.
2. The three inequalities of Lemma 6 were checked in ball arithmetic by two separately written programs. Both use the same ball-arithmetic library (python-flint). The range $0<x<10^{-9}$ is covered by Lemma 6 only; there is no second proof for it.
3. For small $\rho$ the corollary "for every $0<\rho<1$" uses the hand derivation of the earlier note, which a second reader re-derived; it holds. From $1/4$ ($G_1$) and $3/10$ ($G_2$) up to $0.47$ it uses the boxes of the older certificate. The older certificate has 986 boxes. All were rerun, but they were not recomputed box by box with another algorithm. There is another route to the corollary that does not use these boxes, see Section 13A.
4. It is not known whether gaps with other labels are open for all $0<\rho<1$. The method of Lemma 6 seems to work for every label with $\zeta\ne0$ and would give "open for $\rho$ sufficiently close to $1$". When this note was written, the general statement had not been written down, and it had not been proved for which labels $\zeta\ne0$. A later [note](tribonacci-periodic-limit-gaps.md) writes the statement down and proves it, and it proves $\zeta\ne0$ for all labels outside a set of natural density zero; whether $\zeta\ne0$ for every label is still not known.
5. The gap edges are not given as functions of $\rho$. The lower bounds on the width in Theorem 3 are not the best possible.
6. Finite chains have at most two eigenvalues in $J_\rho$, but it is not said when they are really there, or where. Section 11 gives one example, at $\rho=1/2$.
7. `window-crosscheck.c` relies on the compiler respecting `-frounding-math` and on the upward rounding of the processor; the program begins with a self-test. The main certificate does not use floating point.

## 13A. Independent review

Two readers other than the author reviewed this work: one took Sections 0 to 11, the other Section 12 and the small-$\rho$ part of the earlier note that is quoted here. Below, *the second reader* is the one responsible for the part in question. Neither found an error that overturns a conclusion. The missing proof steps and the wording problems they pointed out have been corrected in the text.

**What the second reader checked independently.** All programs in the table were written by the second reader and reuse none of the author's code. `second-reader-ranges.py` only reads the box tables of the older certificate.

| Subject | What the second reader did | Evidence |
| :--- | :--- | :--- |
| Theorem A | proved it without looking at the proof, from the contraction of the cone directions, the Wronskian and the Green kernel; then checked Section 2 step by step | derivation |
| Theorem 1 | `second-reader-localization.py`: no transfer matrices, no cones, no Theorem A. Lemma: if every $\psi$ supported on $5768$ consecutive sites satisfies $\lVert(H_x-E)\psi\rVert\ge g\lVert\psi\rVert$, then $\lVert(H_x-E)\varphi\rVert\ge\bigl(g-\frac{\pi(1+\rho^2)}{5769}\bigr)\lVert\varphi\rVert$ for all $\varphi$. The hypothesis is checked by integer elimination; 110 cells in $\rho$ cover $[0.47,1/2]$ and the whole window | the lemma: derivation; the rest: exact computation |
| Theorem 2 | `second-reader-edges.py`: the 11 pieces with the arcs of Section 7, tested by polynomial signs instead, all pass; the two long chains with integer Sturm sequences, again 7 eigenvalues in each small interval; and two explicit approximate eigenvectors, which show directly that there is spectrum in the small intervals | exact computation |
| Theorem B, the label, Section 11 | re-derived. `second-reader-label.py`: at $13\times9$ points of the window and at both ends of the cone the half-turn numbers are $35,29,19$; at 15 points of the window, on 5 chains of 400 to 3000 bonds each, the number of levels below $E$ differs from $\#C+\#BAB$ by at most 1; at $\rho=\rho_1,\,0.48,\,0.49,\,0.5$ all 89001 factors of length 40 to 300 satisfy $0\le n_F-n_1\le2$ | derivation; exact computation |
| The examples in Sections 10 and 11 | `second-reader-examples.py`: the five examples with a missing adjacency, the shortest arc that fails and the other arc that passes, the end state | exact computation |
| Lemma 6 | re-derived all six steps. `second-reader-lemma6.py`: the three inequalities hold for the six curves (Section 12.5) | derivation; exact computation |
| Theorem 3 | re-derived the three points of Section 12.4. `second-reader-cover.py`: finds a common cone on each piece with Taylor polynomials of high degree and covers $[x_*,0.53]$ for the three curves; covers $[10^{-9},x_*]$ for the same three curves directly, without Lemma 6; covers $[10^{-6},0.53]$ for $E(x)+\kappa wx$ with $\kappa=\pm\frac14,\pm\frac12,\pm\frac34$; and refuses the four control curves of Section 12.5 | derivation; exact computation |
| The connection with the older certificate | `second-reader-ranges.py`: in each of the six tables of the older certificate the boxes are adjacent, and together they cover $[1/4,\rho_1]$ ($G_1$) and $[3/10,1/2]$ ($G_2$); the older intervals lie below the new window; for $G_1$ both lie in $J_\rho$ | exact computation |
| The small-$\rho$ part of the earlier note | re-derived Theorem 2 of the earlier note. `second-reader-small-rho.py`: the threshold conditions are checked on the whole range of $\rho$ by counting real roots, and the level counts of 600 random chains have no exception | derivation; exact computation |
| The middle range without the older certificate | `second-reader-middle-range.py`: one new curve for each gap, with a common cone at every $\rho$ in $[1/5,1/2]$. Its energy at $\rho=1/5$ lies in the hand-derived interval of the earlier note, and at $\rho=1/2$ in the window of Theorem 3 | exact computation |

The second reader also proved the two cone tables of Section 5 by polynomial signs; that program is not archived (exact computation).

The last two rows of the table together with Theorem 3 give a second route to the corollary. It still uses Theorem A, but neither the boxes of the older certificate nor Theorem 1. The hand derivation covers $(0,1/4]$ for $G_1$ and $(0,3/10]$ for $G_2$, the certificate for the middle range covers $[1/5,1/2]$, and Theorem 3 covers $[0.47,1)$. The curve of the middle range does not touch the spectrum, so the IDS is constant along it, and its two ends lie in the spectrum-free intervals of the neighbouring parts. So the three parts belong to the same gap (derivation).

**What only one person has checked.**

- The two-dimensional window of Section 12.5, that is, one common arc for every $|E-E(x)|\le wx$. Only `curve-crosscheck.py` covers it. The second reader reran that program and sampled 50 boxes; the sampling program is not archived. Theorem 3 does not depend on it.
- The 986 boxes of the older certificate. One reader reran all of them, and the other tested 12 of them with a separate program, which is not archived. They were not recomputed box by box. The second route to the corollary does not use them.

The limit of the gap width at the end of Section 12.5 has only an outline and floating-point values in this note. It is not proved here.

**Supplement (not part of the theorems).** For $G_1$ a second reader wrote one more certificate, `second-reader-full-range.py`, which covers the whole range $0<\rho\le1/2$ with one formula. Let
$$E_c(\rho)=-\rho-\tfrac14\rho^2-\tfrac{29}{50}\rho^3+\tfrac{19}{100}\rho^4 .$$
The result is that for every $0<\rho\le1/2$ and every $|E-E_c(\rho)|\le\rho^2/25$ the energy $E$ is not in the common spectrum. The program takes the common cone $[a\to\infty\to b]$ for $n=6$, with $h=(E-E_c)/\rho^2$ and
$$a=-\rho+\rho^2\bigl(\tfrac{16}5-7\rho+5\rho^2\bigr),\qquad b=-\rho+\rho^2\bigl(\tfrac{17}{20}-\tfrac{11}{10}\rho+\tfrac{19}{25}\rho^2+\tfrac65h\bigr),$$
writes the four determinants of Lemma 4 as polynomials in $(\rho,h)$ and determines their signs from the coefficients (exact computation); Theorem A then applies. This strip is connected and contains $-0.623125\in J_{1/2}$ at $\rho=1/2$, so by Theorem 1 the IDS in the strip is $\beta^{-3}+\beta^{-5}$ (derivation). Two more people determined these signs again, each with a separately written program that starts from the formulas above. The first program is archived as `whole-range-check.py`. It derives the twelve determinants letter by letter as exact polynomials in $(\rho,h)$, divides out the powers of $\rho$, and certifies their signs on the whole rectangle $0\le\rho\le\frac12$, $|h|\le\frac1{25}$ in two ways: by the signs of the coefficients in the tensor Bernstein basis, and by expansions at the centres of bisected boxes in which the constant term exceeds the sum of the absolute values of all other terms. The second program bisects the rectangle into 44 pieces and bounds the polynomials on each piece; it is not archived. The results of all three programs are the same (exact computation). The theorems and corollaries of this note do not depend on this supplement.

## 14. Replay

The programs are in `experiments/quantum-geometry/replay/`. The table omits the common prefix `tribonacci-pair-block-bulk-gaps-`. The times are processor times of one rerun before archiving. The rerun used Python 3.13, python-flint 0.9, numpy 2.5, scipy 1.18, mpmath 1.3 and gcc 13.3 on a machine with four cores that was running other jobs, and the wall-clock times were longer, by a factor of up to about four.

| File | Purpose | Needs | Time | Last line |
| :--- | :--- | :--- | ---: | :--- |
| `window-certificate.py` | main certificate: the two cone tables, the gap edges, the label, the controls | standard library | 3 s | `RESULT: as stated` |
| `window-overlap.py` | overlap with 159 boxes of the older certificate | standard library; the older certificate | 14 s | `RESULT: as stated` |
| `window-crosscheck.c` | second algorithm: common cone, cone family, controls | C compiler | 49 s; 35 min; under 1 s | `RESULT: as stated` |
| `curve-certificate.py` | Section 12: $G_1$ and $G_2$ for $0.47\le\rho<1$ | python-flint | 46 s | `RESULT: as stated` |
| `curve-crosscheck.py` | second method for the first part of Section 12 | mpmath | 10 s; 2 min; 42 s | `RESULT: as stated` |
| `second-reader-localization.py` | Theorem 1 without cones | standard library | 13 s | `RESULT: window certified` |
| `second-reader-edges.py` | Theorem 2 | python-flint, numpy, scipy | 4 s | `RESULT: as claimed` |
| `second-reader-label.py` | the label and Section 11 | standard library | 1 s | `RESULT: as claimed` |
| `second-reader-examples.py` | the examples in Sections 10 and 11 | python-flint | 14 s | `RESULT: as claimed` |
| `second-reader-lemma6.py` | the three inequalities of Lemma 6 | python-flint | 3 s | `RESULT: all of (i), (ii), (iii) hold for the six curves` |
| `second-reader-cover.py` | Theorem 3: the three curves, small $x$, between the curves, controls | python-flint | 2 min; 2 min; 4 min; 15 s | `RESULT: covered`, `RESULT: refused as expected` |
| `second-reader-ranges.py` | connection with the older certificate | python-flint; the older certificate | under 1 s | `RESULT: as expected` |
| `second-reader-small-rho.py` | the small-$\rho$ part of the earlier note | standard library | 96 s | `RESULT: as expected` |
| `second-reader-middle-range.py` | the middle range without the older certificate | python-flint | 9 s | `RESULT: as expected` |
| `second-reader-full-range.py` | the supplement | python-flint | 46 s | `RESULT: whole range certified` |
| `whole-range-check.py` | the supplement, a second program | python-flint | 1 min | `RESULT: as stated` |

Where a cell lists several times, they are in the order of the commands below. Run the programs from the repository root.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-window-certificate.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-window-overlap.py
gcc -O2 -frounding-math -o /tmp/window-crosscheck experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-window-crosscheck.c -lm
/tmp/window-crosscheck one
/tmp/window-crosscheck family
/tmp/window-crosscheck control
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-curve-certificate.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-curve-crosscheck.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-curve-crosscheck.py G1 1/110000 1/1000
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-curve-crosscheck.py G2 1/110000 1/1000
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-localization.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-edges.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-label.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-examples.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-lemma6.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-cover.py curves
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-cover.py tail
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-cover.py between
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-cover.py control
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-ranges.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-small-rho.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-middle-range.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-second-reader-full-range.py
python3 -B experiments/quantum-geometry/replay/tribonacci-pair-block-bulk-gaps-whole-range-check.py
~~~

Every program prints its checks one by one, and on success the last line is the one in the table. Judge success by the last line. The five programs of the author, `whole-range-check.py`, and `second-reader-cover.py`, `second-reader-ranges.py`, `second-reader-small-rho.py` and `second-reader-middle-range.py` exit with a nonzero status when a check fails. The other six programs then change only the last line and still exit with status 0.

`window-overlap.py`, `curve-certificate.py`, `curve-crosscheck.py`, `second-reader-ranges.py` and `second-reader-middle-range.py` load other programs from the same directory, so the file names must not be changed. The programs read only their own directory. They write no files, do not use the network and start no subprocesses; `-B` keeps Python from writing `__pycache__`.
