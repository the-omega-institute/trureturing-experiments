# A joint latitude bound from two orthogonal coupled slices

Use the least-spread complex contraction pencil at trial $`3583/250`$,
with marked squared singular value $`s=5427/20000`$ and its inherited
[uniform middle gap](coupled-projective-slice.md#middle-gap-on-the-orthogonal-hyperplane).
The two-direction latitude bound excludes the marked crossing on the
following closed regions. Every row covers all physical bottom-entry
values $`0\le q\le1-f`$, including zero and saturation.

| Spread $`y`$ | Smallest residual square $`f`$ | Slack $`L`$ | Positive leaves | Directed floor in units of $`10^{-12}`$ |
| --- | --- | --- | ---: | ---: |
| $`[3/10,334/625]`$ | Every physical $`f`$ | $`[0,1/25000]`$ | 839 | 1,285,248 |
| $`[3/10,334/625]`$ | $`[0,1/40]`$ | $`[0,19/10000]`$ | 2,475 | 1,130,978 |
| $`[67/200,89/250]`$ | $`[0,11/2000]`$ | $`[0,7/2500]`$ | 237 | 1,456,800 |
| $`[3/10,8/25]`$ | Every physical $`f`$ | $`[0,7/50000]`$ | 181 | 3,437,778 |
| $`[21/50,334/625]`$ | Every physical $`f`$ | $`[0,1/10000]`$ | 67 | 33,085,461 |

The marked-crossing data determine $`a\le a_0=167/1250`$,
$`y\le4a`$ and $`L=\delta+z/2+4\Delta/5`$ with nonnegative slacks.
The global trial remains open.
[Marked-crossing variables and assumptions](residual-gram-crossing-14334.md)

## A rank drop on each projective plane

Let $`W=w_0^\perp`$, where $`w_0`$ is the unit marked direction. Write
$`E_R,E_L`$ for the top-three singular bundles and $`F_R,F_L`$ for their
rank-two orthogonal complements. On the projectivization of any complex
three-plane in $`W`$, let $`x`$ be the first Chern class of the
tautological line. The pencil identifies the top left bundle with the
top right bundle twisted by that line. If $`c(F_R)=1+bx+jx^2`$, inverting,
twisting and inverting gives $`c(F_L)=1+(b-3)x+(j-4b+6)x^2`$.

For $`A=P(w_0)`$, use the bundle map $`\Pi_{E_L}A|_{F_R}`$. If it were
injective on every fiber of the projective plane, its quotient would be
a line with total Chern class $`1/[c(F_R)c(F_L)]`$. The coefficient of
$`x^2`$ is $`3b^2-5b+3-2j`$, odd for integers $`b,j`$. A line has zero
second Chern class, while $`x^2`$ generates the fourth cohomology.
Thus there is a unit direction $`v`$ where the map has rank at most one.
Apply the same argument on the three-plane $`v^\perp\cap W`$ to obtain
an orthogonal direction $`v'`$. The first three-plane may be the kernel
of the regional bottom entry, so the first witness can be in that
kernel.

In the paired singular coordinates of $`P(v)`$, removing the top-to-top
block of $`A`$ leaves a matrix of rank at most three. Its top block row
has rank at most one and its bottom block row has two rows. The kernel
of that matrix meets the top-four right singular space of $`A`$. Hence
the erased block has squared norm at least $`\rho_4(A)`$, the fourth
square of $`A`$. The same applies to $`v'`$. In each case the
[paired compression estimate](orthogonal-latitude.md#the-marked-trace-and-compression)
gives the Gram and phase-mean lower bounds on the sum $`d`$ of the top
three deficits. The replay uses a common rational threshold
$`D\le 1/5`$ for both directions.

## Keeping both fourth minors at the marked center

Let $`B=P(v)`$ and $`B'=P(v')`$. At squared latitude $`1/6`$ from $`w_0`$,
expand the fourth minors in perpendicular coordinates beginning with
$`v,v'`$. Under Haar averaging their two pure fourth-power monomials
are mutually orthogonal and orthogonal to the constant term. Each pure
term uses the same squared moment $`1/35`$. With the reciprocal bound
at $`v_0=37/200`$ this gives, for $`k=100/3033`$ and $`c=12500/21231`$,

$$
F(A)+k e_4(A)+c(e_4(B)+e_4(B'))\le C,
\qquad C=(50/3)a^2-(25/24)y^2-5\Delta/6 .
$$

For either direction write $`\eta=3-T(B)`$ and $`h=d-\eta`$ for its
bottom-square sum. The product of its top three squares is at least
$`1-d`$, so $`e_4(B)\ge(1-d)(d-\eta)`$. If $`D\le\eta`$, use
nonnegativity. Otherwise $`d\lt2/5+\eta`$ by the middle gap, and
$`(1-d)(d-\eta)`$ is increasing from $`D`$ on this range because
$`\eta\lt D\le1/5`$. Summing the two inequalities yields

$$
e_4(B)+e_4(B')\ge(1-D)[T(B)+T(B')-6+2D]_+ .
$$

The trace sum of the selected pair is at least the sum of the smallest
two eigenvalues of the perpendicular coefficient trace compression. The
same latitude comparison thus bounds that eigenvalue sum from above.

Write $`W_*=(1-D)[T(B)+T(B')-6+2D]_+`$. The expansion of $`F(B)`$
also gives $`F(B)\ge2(1-d)(d-\eta)`$, so both $`F`$ terms sum to at
least $`2W_*`$. Apply the latitude identity at each witness center,
retaining both other pure monomials. Averaging gives

$$
c e_4(A)+(2+k+c)W_*/2\le C .
$$

## Both phase harmonics strengthen the common deficit

Put $`X=2-\beta_1^2-\beta_2^2`$, $`t=\beta_1^2-\beta_2^2`$,
$`P_0=\beta_1\beta_2`$, $`u=\|E\|_F^2`$,
$`\tau=\operatorname{tr}(GE)`$, $`Q_E=\beta_2 E_{11}+\beta_1 E_{22}`$
and $`e=\det E`$. At phase ratio $`n\gt2`$, scale the contraction
determinant by $`(1+n)^2`$. It has mean and first two coefficients

$$
\begin{aligned}
m&=1+nX+n^2(X^2-t^2)/4-(1+n)u+n|Q_E|^2+|e|^2,\\
a_1&=\sqrt n[-(1+n)\tau+nP_0Q_E+e\overline{Q_E}],\\
a_2&=nP_0 e .
\end{aligned}
$$

For $`\rho\le\rho_4(A)`$, the earlier Gram and phase-mean tests give
$`X\ge g`$ and $`m\le H_n(X,\rho)-n(n-2)(t-X/(n-2))^2/4`$.
For a candidate $`D\le1/5`$ suppose $`g\le X\le D`$ and put
$`M=H_n(D,\rho)`$. A negative $`M`$ contradicts nonnegativity.
Otherwise $`m\ge2|a_2|`$ and $`m\ge\sqrt2|a_1|`$ by opposite phases
and by the two phases at $`\pm\pi/4`$ from the first-harmonic minimum.
Since $`1-D\le P_0\le1-X/2`$, these give
$`|e|\le B_0=M/[2n(1-D)]`$. The entry bounds give
$`|\tau-Q_E|\le t\sqrt{2D}/(2-D)`$. If $`W=1+ng/2-B_0\gt0`$, then

$$
|Q_E|\le\alpha+\beta t,\qquad
\alpha=\frac{M}{\sqrt{2n}W},\quad
\beta=\frac{(n+1)\sqrt{2D}}{(2-D)W} .
$$

The phase-mean bound confines $`t`$ to
$`[0,\min(D,D/(n-2)+\sqrt{4M/[n(n-2)]})]`$. Substitute the outward
bounds into the exact mean and maximize the resulting quadratic on
that interval. A negative maximum certifies $`X\gt D`$. The replay
checks this directed condition at three integer phase ratios. At
$`\rho=1/4`$ it certifies a deficit strictly above $`113/1000`$.

## Keep the signed marked trace increment

Set $`R=T(A)-2-s`$, $`R_0=1-a_0-s-y`$ and $`z=R-R_0`$.
The marked centered trace is $`x_A=T(A)-(3-a)=-y+\epsilon`$, with
$`0\le\epsilon\le z\le2L`$. The centered perpendicular trace compression
has squared Frobenius norm at most $`5(y^2-x_A^2)/4`$. The trace-free
part of a rank-two projection in dimension four has squared Frobenius
norm one. Every perpendicular orthonormal pair has trace sum at least

$$
6-2a_0+y/2-z/2-\sqrt{(5/4)z(2y-z)} .
$$

The loss is increasing in $`z`$ on the verified domain $`2L\lt y`$.
Delete one occurrence of $`s`$ and order the remaining squares
as $`r_1\ge r_2\ge r_3\ge f`$. Then
$`\rho_4(A)=\max(f,\min(s,r_3))`$ and
$`r_3=R-f+\delta\ge R-f`$, giving $`2f\le R_0+2L`$. On the certified
slabs $`L\lt R_0/2`$, so transfer from $`r_3`$ to make $`r_1=r_2=1`$.
The donor $`R-f`$ remains nonnegative. These transfers weakly decrease
$`e_2`$ and $`e_4`$. At $`(1,1,s,R-f,f)`$ the expansions give

$$
\begin{aligned}
F(A)+k e_4(A)&\ge(2+k)sR+[2+k(1+2s)]f(R-f),\\
e_4(A)&\ge sR+(1+2s)f(R-f) .
\end{aligned}
$$

For each slack ceiling $`L_{\max}`$ use the lower endpoints of $`R_0`$
and $`z`$ in the marked terms and the upper $`z`$ endpoint in the trace
loss. The all-physical rows use $`f=u(R_0/2+L_{\max})`$ for
$`u\in[0,1]`$. Both nonnegative factors of $`f(R-f)`$ increase with
$`R_0`$ at fixed $`u`$. At the lower $`R_0`$ endpoint the product is
concave in $`u`$, so one of the two endpoints supplies the lower bound.
The fixed-$`f`$ rows use $`f=uf_{\max}`$. The exact closed bisection in
$`y,u,z`$ checks all 3,799 leaves. At each leaf at least one of the two
latitude comparisons contradicts the upper budget. Both apply to
every physical $`q`$.

~~~sh
set -o pipefail
python3 -IBS verify_two_coupled_directions.py | cmp - two-coupled-directions.exact.json
~~~

[Exact replay](two-coupled-directions.exact.json)

[High-spread and high-smallest-square exclusions](high-spread-and-f-tail.md)

[First-order Gaussian Gram cover at the original mark](gaussian-gram-cover.md)
