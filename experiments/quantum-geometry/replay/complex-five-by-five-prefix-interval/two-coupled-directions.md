# A joint latitude bound from two orthogonal coupled slices

Use the least-spread complex contraction pencil at trial $`3583/250`$,
with marked squared singular value $`s=5427/20000`$ and its inherited
[uniform middle gap](coupled-projective-slice.md#middle-gap-on-the-orthogonal-hyperplane).
The two-direction latitude bound excludes the marked crossing on the
following closed regions. Every row covers all physical bottom-entry
values $`0\le q\le1-f`$, including zero and saturation.

| Spread $`y`$ | Smallest residual square $`f`$ | Slack $`L`$ | Positive leaves | Directed floor in units of $`10^{-12}`$ |
| --- | --- | --- | ---: | ---: |
| $`[3/10,334/625]`$ | $`[0,1/100]`$ | $`[0,1/1000]`$ | 188 | 54,843,577 |
| $`[67/200,89/250]`$ | $`[0,11/2000]`$ | $`[0,13/10000]`$ | 56 | 98,665,266 |
| $`[3/10,334/625]`$ | Every physical $`f`$ | $`[0,1/400000]`$ | 2,455 | 50,018,078 |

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

## A uniform lower bound and closed coverage

Set $`R=T(A)-2-s`$, $`R_0=1-a_0-s-y`$ and $`z=R-R_0`$. The marked
centered trace is $`x_A=T(A)-(3-a)=-y+\epsilon`$ with
$`0\le\epsilon\le z\le2L`$. The centered perpendicular trace
compression has squared Frobenius norm at most $`5(y^2-x_A^2)/4`$.
The trace-free part of a rank-two orthogonal projection in dimension
four has squared Frobenius norm one. Thus every perpendicular
orthonormal pair has trace sum at least

$$
6-2a_0+y/2-L-\sqrt{5yL} .
$$

Delete one occurrence of $`s`$ and order the remaining squares
$`r_1\ge r_2\ge r_3\ge f`$. Then
$`\rho_4(A)=\max(f,\min(s,r_3))`$, with
$`r_3=R-f+\delta\ge R_0-f`$ and
$`2f\le R_0+2L`$. On the certified slabs $`L\lt R_0/2`$, so the transfer
of spectral mass from $`r_3`$ to make $`r_1=r_2=1`$ leaves a nonnegative
donor $`R-f`$. The transfer weakly decreases $`e_2`$ and $`e_4`$. On
$`(1,1,s,R-f,f)`$ we obtain the marked lower estimate

$$
F(A)+k e_4(A)\ge(2+k)s R_0+[2+k(1+2s)]f(R_0-f) .
$$

The verifier uses the upper endpoint of each spread panel for the lower
bound on $`R_0`$ and rounds the trace loss upward. It uses the lower
endpoint for the upper latitude budget. For the all-physical row use
$`f=u(R_0/2+L_{\max})`$ with $`u\in[0,1]`$. At fixed $`u`$ both factors
of $`f(R_0-f)`$ increase with $`R_0`$ on the checked domain. The product
is concave in $`u`$ and its lower bound on each panel is attained at an
endpoint. The other rows use $`f=u f_{\max}`$.
The replay checks the sum of the lower marked and joint fourth-minor
terms against the upper latitude budget on complete closed bisections.
The inequality has no dependence on $`q`$ or on the shifted deficits.

~~~sh
set -o pipefail
python3 -IBS verify_two_coupled_directions.py | cmp - two-coupled-directions.exact.json
~~~

[Exact replay](two-coupled-directions.exact.json)
