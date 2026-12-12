# Full-spread upper bound for the complex five-mode Gram maximum

Let $`M_{\mathbb C}`$ be the maximum of the sum of the five largest
eigenvalues of a Hermitian PSD Gram $`G`$ on
$`\mathbb C^5\otimes\mathbb C^5`$ with
$`(x\otimes z)^*G(x\otimes z)\le\|x\|^2\|z\|^2`$ for every complex
product. Then

$$
12\le M_{\mathbb C}<3583/250=14.332.
$$

The coordinate product tests give $`\operatorname{tr}(G)\le25`$.
The PSD condition and all product caps define a closed set, and the
trace bound makes it bounded. Hence the continuous objective
attains its maximum. The five explicit skew modes attain 12.
[Gram reduction and feasible witness](README.md)

## One pencil and two closed exclusions

Suppose the top-five sum is at least $`3583/250`$. Top-five PSD
truncation preserves the product cap and yields a complex trilinear
contraction tensor by factoring the five retained modes. Fix an
index of least centered marginal spread in that tensor. Let $`a`$
be three minus one fifth of the truncated trace and let
$`y=\sqrt{4h_i/5}`$, where $`h_i`$ is the squared centered Frobenius
norm of that marginal. This fixing depends only on the tensor.
The quadrature and nonnegativity of the defect give

$$
0\le a\le167/1250,\qquad
0\le y\le4a\le334/625.
$$

For this fixed pencil, the high-spread argument at $`3583/250`$
excludes $`[7/20,334/625]`$. The low-spread argument below excludes
$`[0,7/20]`$ already under the weaker hypothesis
$`\operatorname{tr}(G_{\le 5})\ge1433/100`$, which gives
$`a\le67/500`$. For both bounds the reference square $`u`$ can
change with the spread band. The original convention is
$`s=5427/20000`$. The local $`f`$ and $`z`$ refer to the chosen reference
crossing. The invariants $`a,y,\Delta`$ are computed from the fixed
pencil throughout. The two closed intervals cover the full spread
range with the common face $`7/20`$.
[High-spread proof and replay](packed-reference-spread.md)

## Low-spread exclusion at trial 14.33

The following inequality uses all physical values at each reference
mark, including vanishing bottom square and both endpoints of the
original $`q`$ interval. It uses the same Haar quadrature, reciprocal
fourth-minor estimate and two-witness construction as the high-spread
proof. At the trial $`1433/100`$, the remaining range is
$`y>7/20`$ with $`167/1250<a\le67/500`$.
[Haar quadrature and reciprocal estimate](residual-gram-crossing-14333.md) · [Two perpendicular witnesses](two-coupled-directions.md)

## First-order fourth-minor mass

For each chosen $`u<1/2`$, assume the spectrum avoids $`u`$. The
number $`b`$ of squares above $`u`$ is constant on the sphere.
Pointwise, the difference between each square and its indicator
is at most its contribution to $`D`$ divided by $`u`$. Averaging
gives $`|b-(3-a)|\le a/u`$. The verified bounds
$`3-A-A/u>2`$ and $`3+A(1/u-1)<4`$ force $`b=3`$.
The complex bundle obstruction on $`\mathbb{CP}^4`$ then forces
a crossing. [Chern class calculation](README.md#a-chern-class-crossing-at-the-optimized-threshold)

The exact latitude budget is $`(50/3)a^2-(25/24)y^2-5\Delta/6`$.
At every direction it bounds the nonnegative $`F`$. The reciprocal
estimate gives $`F\ge6e_4/(3+2v)`$ whenever $`F<6v^2`$.
The checker chooses $`v`$ outward from $`\sqrt{B(y_\ell)/6}`$
and verifies the reciprocal guard. At squared latitude $`1/6`$,
the Haar sum of squared fourth minors retains the constant
term, the first-order term and a contribution along each witness.
Their coefficients in the budget are $`k`$, $`5k`$ and $`125k/7`$.
For the last coefficient, project each pure fourth power
onto the two orthogonal witness axes and use
$`\mathbb E|v_i|^8=1/35`$ on the unit sphere in $`\mathbb C^4`$.
[First-order minor and orthogonal terms](first-order-reference-spread.md)

Use the Haar identity and reciprocal fourth-minor credit with $`A=67/500`$, $`h_0=3-A-y`$, $`B=(25/24)((4A)^2-y^2)`$, $`k=1/[9(3+2v)]`$, and $`c=(125/7)k`$. For each spread band the count and rank-three Chern argument force a square $`u`$ at a reference slice. The common latitude budget retains the marked defect and fourth minor, $`5kJ_1`$ from the first-order minors, and $`c(e_{4,1}+e_{4,2})`$ once a pair of orthogonal witnesses has been selected. Before the latter selection, the first two credits fit the same budget. Write $`R_0=1-A-u-y`$, $`R=R_0+z`$, $`P=(2+k)u`$, and $`J=2+k(1+2u)`$.

Delete one copy of $`u`$ and write $`r_1\ge r_2\ge r_3\ge f`$ for the remaining four squares. The retained bound $`F_0+k e_{4,0}\ge PR`$ gives $`R\le R_{\max}=B(y_{\ell})/P<1`$. The two majorizer branches give $`f<.17`$. To bound $`r_3`$, assume $`2-r_1-r_2\ge d=1/25`$. The list $`(1,1-d,R+d,0)`$ is sorted because $`R_{\max}+2d<1`$. Its first two partial sums dominate those of the undeleted squares, and its third partial sum is their total. Transferring mass to the extremal list weakly lowers the cost because the coefficient of the pair product at fixed pair sum is $`2+k e_2`$ of the other three squares. The list contributes four-square defect $`2d(1-R-d)`$. The inequalities $`e_3\ge R`$ and $`e_4\ge0`$ on that four-cube give

$$
F_0+k e_{4,0}\ge PR+2d(1-R-d)\ge PR_0+2d(1-R_0-d)>B.
$$

The final inequality is checked throughout each closed band. Consequently $`r_3\le R_{\max}+d`$. Both $`r_3`$ and $`u`$ are bounded above by $`3/7`$.

Order the four retained singular coordinates as $`r_1,r_2,r_3,u`$, with singular values $`d_i`$, and let $`p=\prod_{i\le4}d_i^2`$. The inequality $`\prod_{i=1}^3r_i\ge r_1+r_2+r_3-2=R-f>0`$ gives $`p\ge u(R-f)`$. For the perpendicular slice $`C`$, use uniform averaging on the unit sphere of $`\mathbb C^4`$. Let $`H`$ be the sum of the expected fifth-row and fifth-column squared masses, $`q_{55}=\mathbb E|C_{55}|^2`$, and $`\ell`$ the sum of the four expected squared entries coupling index 5 to the retained $`r_3,u`$ coordinates. Each of the four entries coupling index 5 to $`r_1,r_2`$ is a scalar linear functional of norm at most one by pencil contractivity. Its expected squared modulus is at most $`1/4`$. Hence $`H-2q_{55}-\ell\le1`$.

The off-diagonal first-order coefficients have weights $`p/d_i^2`$, at least $`p`$ on the $`r_1,r_2`$ terms and at least $`(1+\alpha)p`$ on the $`r_3,u`$ terms for every used $`\alpha\le4/3`$. The principal coefficients $`L_i`$ satisfy

$$
\sum_{i\le4}d_i L_i-3\sqrt f L_5=4\sqrt{p} C_{55}.
$$

The verified norm guard $`T_0+8f<16/(2+2\alpha)`$ gives the principal contribution $`(2+2\alpha)pq_{55}`$. These terms yield

$$
 J_1\ge p[H+\alpha(\ell+2q_{55})]
      \ge p[H+\alpha(H-1)_+].
$$

The coefficient identity only divides by the four positive retained singular values. Its $`\sqrt f L_5`$ term vanishes at $`f=0`$.

The side-marginal estimate is $`H\ge(h_0-f-2\Delta/(5y))/2`$. Since $`H+\alpha(H-1)_+\ge0`$, first replace $`p`$ by $`u(R-f)`$, then bound the bracket by $`(1+\alpha)H-\alpha`$. For $`M_\alpha=(1+\alpha)5ku/2`$, $`h_\alpha=h_0-2\alpha/(1+\alpha)`$, this gives $`5kJ_1\ge M_\alpha(R-f)(h_\alpha-f-2\Delta/(5y))`$. The inherited debit $`5\Delta/6`$ absorbs the side-marginal charge. The trace-mean debit has favorable sign. The constant-only band through $`11/100`$, including $`y=0`$, uses the crossing cost $`PR_0>B`$ and needs no side-marginal tangent.

## Signed budget and orthogonal witnesses

After the coarse cap, a first application uses $`\alpha=9/10`$ or $`1`$. For $`b\le f\le R_0/2`$, the cost is bounded below by $`PR_0+Jf(R_0-f)+M_\alpha(R_0-f)(h_\alpha-f)`$. This is concave in $`f`$. For $`R_0/2\le f<.17`$, the marked baseline is at least $`2Pf+Jf^2`$, and adding $`M_\alpha(R_0-f)(h_\alpha-f)`$ leaves a strictly increasing function. Both endpoint cost tests exceed $`B`$, so $`f<b`$, with $`b=.085`$ or $`.090`$. The verifier checks signs and extrema on the entire band. The fine cap permits a second application, using $`\alpha=4/3`$ except on the first band after $`11/100`$, where $`\alpha=6/5`$. Use $`M=M_\alpha`$, $`h=h_\alpha`$, $`K=P+Mh`$, and $`S=B-KR_0`$. The resulting necessary signed inequality is

$$
 Kz+f[(J-M)(R-f)-Mh]+c(e_{4,1}+e_{4,2})\le S(y).
$$

The bracketed packing term increases from zero on $`[0,b]`$. The marked terms alone suffice through $`39/200`$. In the witness region the signed budget bounds $`z`$ by less than $`y/5`$. The normalized marked trace entry is at most $`-4/5`$. A perpendicular entry at or below $`-39/100`$ would give squared marginal norm larger than $`5/4`$, by squaring the two entries and applying Cauchy–Schwarz to the other three. This proves the perpendicular trace floor $`3-A-(39/100)y`$.

The same crossing cost at the two ends of $`[t,1/2]`$ excludes every square in that interval by concavity. The verifier takes $`t=1/4`$ for bands ending at most at $`1/4`$, and $`t=6/25`$ on the rest. The trace floor exceeds $`2+3t`$, and four high squares would give $`F\ge1/2>B`$. Thus the perpendicular space has the three-high, two-low pattern required by the Chern argument for the perpendicular space. It supplies two orthogonal witnesses whose erased squared norms are each at least $`\min(u,R-f)`$.

For each rational floor $`\rho`$ of this squared norm, the [two-harmonic determinant calculation](#determinant-bound-for-general-witness-compressions) proves each top-three deficit $`d_i`$ exceeds $`D=(101/200)\rho+1/4000`$. The two bottom squares have sum $`d_i-\eta_i<1/2`$ for trace $`3-\eta_i`$. Since $`D<1/5`$, the product comparison

$$
(1-d_i)(d_i-\eta_i)-(1-D)(D-\eta_i)
=(d_i-D)(1-D-d_i+\eta_i)
$$

is nonnegative. This gives $`e_{4,i}\ge(1-D)[D-\eta_i]_+`$. The rank-two witness projector and the trace-free perpendicular marginal give the inherited signed lower bound

$$
e_{4,1}+e_{4,2}\ge (1-D)\left[-2A+(y-z)/2+2D-\sqrt{(5/4)z(2y-z)}\right]_+ .
$$

The checker bounds the packing term at the lower $`f`$ face and the erased norm at the upper $`f`$ face of each cell. It checks the sign of the affine side before squaring against the outward radical. This verifies a strict budget excess above $`1/10000`$ on the entire closed cover. At the scalar control $`y=.345,z=.030,f=0,u=.273`$, the old signed comparison is below $`-7/10000`$. The extra first-order credit raises it above $`9/2500`$ at the same trial and with the same witness deficit. This control concerns the two budget expressions.

## Determinant bound for general witness compressions

For either perpendicular witness, erase the marked slice's top-to-top
block $`M`$ in its singular coordinates. The witness rank drop gives
rank at most three after erasure. The kernel of the remaining matrix
meets the top-four right singular space of the marked slice, so
$`\|M\|_{\mathrm{op}}^2\ge\rho_4`$. Let $`B_3`$ be the invertible
top block of the witness slice. For a unit $`v`$ maximizing $`\|Mv\|`$,
choose a two-dimensional input space containing $`v`$ and
$`B_3^{-1}Mv`$, and use its image under $`B_3`$ as output space. This
compression preserves $`\|Mv\|`$. Its witness singular values
$`\beta_1\ge\beta_2>0`$ have total squared deficit
$`X=2-\beta_1^2-\beta_2^2`$ at most the top-three deficit $`d`$.
[Rank drop and erased block](two-coupled-directions.md#a-rank-drop-on-each-projective-plane) · [Paired compression and Haar bound](orthogonal-latitude.md#the-marked-trace-and-compression)

Use the compressed witness $`G=\operatorname{diag}(\beta_1,\beta_2)`$
and marked matrix $`E`$. Set $`t=\beta_1^2-\beta_2^2`$,
$`\Pi=\beta_1\beta_2`$, $`r=\|E\|_F^2`$,
$`Q=\beta_2 E_{11}+\beta_1 E_{22}`$,
$`\tau=\operatorname{tr}(GE)`$, and $`e=\det E`$. At ratio $`n>2`$ the
nonnegative contraction determinant, multiplied by $`(1+n)^2`$, has
mean $`m`$ and two harmonic coefficients.

$$
\begin{aligned}
m&=1+nX+n^2(X^2-t^2)/4-(1+n)r+n|Q|^2+|e|^2,\\
a_1&=\sqrt n[-(1+n)\tau+n\Pi Q+e\overline Q],\\
a_2&=n\Pi e.
\end{aligned}
$$

Averaging opposite phases at the second-harmonic minimum gives
$`m\ge2|a_2|`$. Averaging at angles $`\pm\pi/4`$ from the first-harmonic
minimum gives $`m\ge\sqrt2|a_1|`$. The two-column Gram estimates for the
pencil and its adjoint give $`r+|\tau|^2\le X(3-r)`$. The diagonal
bounds $`|E_{ii}|^2\le1-\beta_i^2`$ imply

$$
|Q|^2\le3X-(1+X)r+t(X+t)/2,\qquad
|\tau-Q|\le t\frac{\sqrt{X+\sqrt{X^2-t^2}}}{\beta_1+\beta_2}.
$$

With $`\rho\le\|E\|_{\mathrm{op}}^2\le1`$, we have
$`|e|^2\le r-\rho`$. Insert these bounds and complete the square in $`t`$.
The result is

$$
m\le1-(2n+1)\rho+n(4-\rho)X+
 \left(\frac{n^2}{4}+\frac{n}{4(n-2)}\right)X^2
 -\frac{n(n-2)}4\left(t-\frac{X}{n-2}\right)^2.
$$

On each rectangle this bounds $`m`$ by a rational $`m_{\max}`$. The
second harmonic bounds $`|e|`$ above by $`e_{\max}`$ using
$`\Pi\ge\sqrt{1-X}`$. With $`q=|Q|`$ and
$`C=1+nX_{\mathrm{lo}}/2`$, the first harmonic gives
$`Cq\le m/\sqrt{2n}+st+|e|q`$, where $`s`$ is a directed upper bound on
the slope of $`(n+1)|\tau-Q|`$. If $`e_{\max}<C`$, this gives an upper
bound $`q_{\max}`$ by using the upper limits on $`m,t,|e|`$.

For $`e_{\max}<\rho`$, the function $`x+|e|^2/x`$ increases on
$`x\ge\rho`$. Apply it with $`x=\|E\|_{\mathrm{op}}^2`$ to get
$`r-\rho\ge |e|^2/\rho`$. Put $`\lambda=(n+1)/\rho-1`$. For
$`C^2>nq_{\max}^2/\lambda`$, the Cauchy–Schwarz inequality applied to
$`Cq\le m/\sqrt{2n}+st+|e|q_{\max}`$ gives

$$
nq^2-\lambda|e|^2\le
 \frac{n(m/\sqrt{2n}+st)^2}{C^2-nq_{\max}^2/\lambda}.
$$

The resulting upper bound for the determinant mean minus $`m`$ is
convex in $`m`$. Evaluate at $`0`$ and $`m_{\max}`$ and maximize each
quadratic over the closed $`t`$ interval. The negative maxima certify
$`d>D`$ whenever the verifier rules out every rectangle with $`X\le D`$.
The inverse in the compression uses $`B_3`$. At a marked slice of rank
four the bottom marked square may vanish.

## Exact replay

Run both commands from this directory with Bash and Python's standard
library. The full-spread verifier recomputes the low-spread arithmetic
and checks the closed join against the pinned high-spread receipt.

~~~bash
set -o pipefail
python3 -IBS verify_packed_reference_spread.py | cmp - packed-reference-spread.exact.json
python3 -IBS verify_full_spread.py | cmp - full-spread.exact.json
~~~

The low-spread receipt covers the initial constant-only interval and
20 further closed bands. The witness bands contain 155 spread tiles,
379 spread–slack strips, 1,228 spectral cells, and 39,920 determinant
phase tiles counted per band. The comparisons use exact fractions and
directed integer roots. The proof supplies the cap reduction, Haar
identities and complex bundle arguments used by the finite replay.
[Exact receipt](full-spread.exact.json)
