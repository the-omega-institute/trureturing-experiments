# A coupled spectral obstruction at the raw $`14.332`$ trial

Use the fixed least-spread complex contraction pencil from the
rank-five raw Gram reduction. Let $`w_0`$ be a unit marked
direction, $`A=P(w_0)`$, and $`\rho_4`$ the fourth largest squared
singular value of $`A`$. The mark is $`s=5427/20000`$. In the
regime $`y\ge3/10`$, the inherited latitude budget gives a
uniform middle gap over $`X=\mathbb{CP}(w_0^\perp)`$. There the
third square exceeds $`1/2`$ and the fourth is below $`1/5`$.
Write $`E_R,E_L`$ for the two top-three bundles and $`F_R,F_L`$
for their orthogonal complements.

## Middle gap on the orthogonal hyperplane

Write $`m=3-a`$, $`0\le a\le A_{\max}=167/1250`$, and
$`T(P(w))=w^{\ast}Hw`$. Set $`C=(H-mI)/y`$, so
$`\operatorname{tr}C=0`$ and $`\lVert C\rVert_F^2=5/4`$. Put
$`\gamma=25/24`$, $`\kappa=1262/621`$, and
$`B_0=27889/93750=(50/3)A_{\max}^2`$.
The latitude identity applies at every unit center $`w`$.
Writing $`\Delta\ge0`$ for the sum of the other two centered
squared spreads minus twice the least spread, the identity is

$$
F(w)+24q_{F,w}(1/6)=25 \mathbb E F =C_{\max}:=(50/3)a^2-\gamma y^2-5\Delta/6.
$$

Here $`q_{F,w}`$ is the conditional mean over the squared-latitude
slice about $`w`$. Nonnegativity gives $`F(w)\le C_{\max}`$.
The reciprocal guard $`6(9/40)^2\gt B_0`$ gives
$`F\ge6 e_4/[3+2(9/40)]`$, including singular slices.
Keeping only the constant term of the fourth minors at the
latitude node adds $`(20/621)e_4`$. The spectral-cube inequality
$`e_4\ge z(T-2-z)`$ after removing any squared singular value
$`z`$ with $`T-2-z\gt 0`$ therefore gives

$$
\gamma y^2+\kappa z(T-2-z)\le B_0.
$$

At $`z=s`$, the trace bound
$`T(P(w_0))\ge m-y`$ makes $`T-2-s\gt 0`$.
If $`T(P(w_0))\ge m-3y/4`$, the lower bound on the left
minus $`B_0`$ is
$`\gamma y^2+\kappa s(1-A_{\max}-s-3y/4)-B_0`$.
At $`y=3/10`$ this is $`4517893/13800000000`$ with positive
derivative. Convexity keeps it positive at larger $`y`$.

Thus $`x_0=w_0^{\ast}Cw_0\lt -3/4`$. For a unit $`u\perp w_0`$
write $`x_u=u^{\ast}Cu`$. The three other diagonal entries in
an orthonormal basis sum to $`-x_0-x_u`$, so

$$
x_0^2+x_u^2+(x_0+x_u)^2/3\le5/4.
$$

The left side is greater than $`5/4`$ on
$`x_0\le-3/4,\ x_u\le-23/50`$.
Hence $`T(P(u))\gt m-23y/50\gt m-y/2`$.
For $`z\in[1/5,1/2]`$, $`T-2-z\gt 0`$ because $`y\le4A_{\max}`$.
The same inherited latitude inequality would require
$`\gamma y^2+\kappa z(1-A_{\max}-z-y/2)-B_0\lt 0`$.
The expression is concave in $`z`$ and increasing in $`y`$ on
these ranges. Both endpoint values at $`y=3/10`$ are positive,
$`1910687/310500000`$ and $`5015207/310500000`$.
This excludes the entire closed interval.

The trace is $`\gt 13/5`$ on the hyperplane, so at most two
squares above $`1/2`$ would give an insufficient trace.
Four squares above $`1/2`$ give $`F\ge1/2`$.
To see this, minimize the multi-affine expression
$`F=2e_2-4T+6`$ over those four entries in $`[1/2,1]`$
and the remaining entry in $`[0,1]`$. The dependence on the
remaining entry is nondecreasing, and the four-entry
vertices give the stated lower bound. The inherited
pointwise ceiling is at most $`B_0-\gamma y^2\lt 1/2`$.
Consequently exactly three squares lie above $`1/2`$, and both
remaining squares lie below $`1/5`$.
[Latitude and cofactor bounds](residual-gram-crossing-14333.md)

## A common lower-subspace condition

Let $`L`$ be the tautological line with $`x=c_1(L)`$.
The map $`w\otimes v\mapsto P(w)v`$ identifies $`L\otimes E_R`$
with $`E_L`$. Write $`c(F_R)=1+bx+dx^2`$.
Inverting for $`c(E_R)`$, twisting by $`L`$, and using
$`c(E_L)c(F_L)=1`$ gives
$`c(F_L)=1+(b-3)x+(d-4b+6)x^2`$ and $`d=2b-2`$ from degree
six. This uses the same Whitney and twist identities as the
first crossing on $`\mathbb{CP}^4`$.
[Original crossing calculation](README.md#a-chern-class-crossing-at-the-optimized-threshold)

Choose a fixed four-dimensional input space $`V`$. The bundle map

$$
F_R\longrightarrow E_L\oplus(X\times V^\perp),\qquad z\longmapsto(\Pi_{E_L}Az, \Pi_{V^\perp}z)
$$

cannot be fiberwise injective. Its quotient would have rank two
and total Chern class $`1/[c(F_R)c(F_L)]`$. Its degree-six
coefficient is $`(2b-3)[1-2(b-1)(b-2)]`$, an odd integer.
The coefficient of $`x^3`$ must vanish for a rank-two complex
bundle, while $`x^3`$ generates $`H^6(X;\mathbb Z)`$.
A nonzero kernel vector at some $`w_1`$ belongs to $`F_R(w_1)\cap V`$
and its image under $`A`$ belongs to $`F_L(w_1)`$. With $`V`$
spanned by four largest right singular directions of $`A`$, this
gives

$$
\lVert \Pi_{F_L(w_1)} A\Pi_{F_R(w_1)}\rVert_F^2\ge \rho_4.
$$

[Chern class reference](https://press.princeton.edu/books/paperback/9780691081229/characteristic-classes)

## Phase constraint

Write $`B=P(w_1)`$ and set
$`K=\operatorname{tr}(A^{\ast}A B^{\ast}B)+\operatorname{tr}(AA^{\ast}BB^{\ast})`$.
For a slice $`C`$, put $`T(C)=\operatorname{tr}(C^{\ast}C)`$ and
$`F(C)=(T(C)-2)^2+2-\operatorname{tr}[(C^{\ast}C)^2]`$.
On the complex phase circle
$`C=\sqrt p A+e^{i\theta}\sqrt{1-p} B`$, expansion gives

$$
\mathbb E_{\theta}F(C) =p^2 F(A)+(1-p)^2F(B)+2p(1-p)D,
$$

where

$$
D=(T(A)-2)(T(B)-2)+2+|\operatorname{tr}(A^{\ast}B)|^2-K.
$$

Both endpoints satisfy $`F(A),F(B)\le C_{\max}`$. Dividing the remaining quadratic
inequality by $`2p(1-p)`$ and minimizing over $`p/(1-p)\gt 0`$
gives the necessary inequality

$$
D\le C_{\max}+ \sqrt{(C_{\max}-F(A))(C_{\max}-F(B))}.
$$

The formula also holds when one endpoint has zero slack, by the
corresponding limit.

If $`B`$ is a rank-three partial isometry, contraction of the
whole phase circle forces the top-to-top block of $`A`$ in the
singular bases of $`B`$ to vanish. For each unit top right vector
$`z`$, the two-column Gram matrix of $`Az,Bz`$ is bounded by the
identity. Since $`\lVert Bz\rVert=1`$, its off-diagonal entry is zero.
Polarization gives the claimed block equality.
Expanding the squared Frobenius norms of the four blocks then
gives $`K=T(A)-\lVert \Pi_{F_L}A\Pi_{F_R}\rVert_F^2\le T(A)-\rho_4`$.
Thus $`F(B)=0`$, $`D\ge\rho_4`$, and

$$
\rho_4\le C_{\max}+\sqrt{C_{\max}(C_{\max}-F(A))}.
$$

At $`a=167/1250`$, $`y=7/20`$, and $`\Delta=0`$, take the
marked spectrum $`(1,1,5427/20000,27/100,0)`$. It gives
$`F(A)=146529/10^6`$ and $`C_{\max}=339757/2000000`$.
The inherited marked scalar budget has positive slack
$`965537/46000000`$. A rank-three partial isometry at the
coupled direction requires a phase mean of at least
$`2700/14573`$ at $`p=10000/14573`$, exceeding the ceiling
by $`448721239/29146000000`$. The exact calculation
excludes this class of coupled slices at those scalar data.
Other spectra at the coupled direction and the full
$`14.332`$ trial remain open.

## Replay

The standard-library replay verifies the integer Chern polynomial,
the rational trace and spectral margins, and the optimized phase
weight. The bundle argument and the conditional phase identity are
given above.

~~~sh
python3 -IBS verify_coupled_slice.py
~~~
