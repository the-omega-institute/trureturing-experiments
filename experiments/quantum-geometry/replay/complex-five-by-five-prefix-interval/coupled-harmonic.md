# First-harmonic bounds on the coupled trace

Use the [coupled slice](coupled-trace-interval.md) of the least-spread
complex contraction pencil at trial $`3583/250`$. The orthogonal direction
$`B`$ has the inherited middle gap and the coupled bottom-vector property.
The common two-dimensional compression gives positive
$`G=\operatorname{diag}(\beta_1,\beta_2)`$ with $`\beta_1\ge\beta_2`$, and the
compressed marked slice $`E`$ satisfies $`\lVert E\rVert_{\mathrm{op}}^2\ge\rho`$,
where $`\rho`$ is any certified lower bound on the fourth marked square.

At $`a=167/1250`$, $`y=7/20`$, $`\Delta=0`$, and marked squared spectrum
$`(1,1,5427/20000,27/100,0)`$, the coupled trace satisfies

$$
2.822004864313783 \lt T(B) \lt 2.9533.
$$

The upper endpoint uses the coupled compression. The lower endpoint holds
for every unit direction orthogonal to the mark. In the inherited domain,
the same upper-bound argument gives the following strict ceilings.

| Additional assumptions | Upper ceiling for $`T(B)`$ |
| --- | ---: |
| $`\rho_4(A)\ge26999/100000`$, $`y\ge6999/20000`$ | $`5907/2000`$ |
| $`y\in[7/20,71/200]`$ and smallest residual square $`f\le1/20`$ | $`29999/10000`$ |

In the second row we use $`\rho\ge\min(s,1-167/1250-y-f-s)`$, where
$`s=5427/20000`$. In both rows the largest latitude budget at a fixed $`y`$
comes from $`a=167/1250`$ and $`\Delta=0`$. The global trial remains open.

## Retaining a product of top deficits

Write $`u=1-\beta_1^2`$, $`v=1-\beta_2^2`$, $`x=u+v`$, $`t=v-u`$, and $`X=uv`$.
If $`d`$ is the sum of the top three deficits of $`B`$, $`S`$ their pairwise
product sum, and $`P`$ their triple product, interlacing gives $`x\le d`$,
$`X\le S`$, and $`P\le(d-x)S`$. Put $`h=\lambda_4+\lambda_5`$,
$`k=20/621`$, and $`K=2+k`$. The retained terms in the latitude budget give
$`C\ge K(1-d)h+2S+kh(S-P)`$. Here $`C`$ denotes the applicable upper budget.

For a proposed violation $`T(B)\ge3-\eta`$, one has $`h\ge d-\eta`$.
The preceding phase mean guard at weight $`15/16`$ places $`x`$ strictly
above the lower bracket verified by the replay. The latitude budget
places $`d`$ below the upper bracket. On this interval both
$`(1-d)(d-\eta)`$ and $`(d-\eta)(1-d+x)`$ increase with $`d`$.
Using $`d\ge x`$ therefore gives

$$
C \ge K(1-x)(x-\eta) + (2+k(x-\eta))X.
$$

## First Fourier coefficient

For $`p\in\{15/16,47/50\}`$, put $`w=1-p`$ and $`b=pw`$. Apply the contraction
bound to $`L=\sqrt p\,G+e^{i\theta}\sqrt w\,E`$. The nonnegative determinant
$`\det(I-L^\ast L)`$ has degree at most two. Write $`m`$ for its mean,
$`\tau=\operatorname{tr}(GE)`$, $`q_E=\beta_2 E_{11}+\beta_1 E_{22}`$,
and $`z=|q_E|`$. Its first Fourier coefficient is

$$
a_1=\sqrt{b}\bigl(p\beta_1\beta_2q_E-\tau+w\det(E)\overline{q_E}\bigr).
$$

Rotate the phases so that the first coefficient is real and nonnegative.
The average at angles $`3\pi/4`$ and $`-3\pi/4`$ cancels the second harmonic
and gives $`m\ge\sqrt2|a_1|`$. Let $`r=\lVert E\rVert_F^2`$ and $`e=r-\rho`$.
The verified upper bracket gives $`r\le3x/(1+x)\lt2\rho`$. The larger
squared singular value of $`E`$ is at least $`\rho`$, so the product of its
two squares is at most $`\rho e`$. Set

$$
C_0=w^2+bx+p^2X-w\rho,\quad
\gamma=w-w^2\rho,\quad R=\sqrt{2b},\quad H=(w+pv)\beta_1/\beta_2.
$$

The phase mean obeys $`m\le C_0+bz^2-\gamma e`$.
Use the identity
$`\tau-p\beta_1\beta_2q_E=H q_E-(t/\beta_2)E_{22}`$
and the entry bound $`|E_{22}|^2\le v`$. The first harmonic then gives an
upper bound involving $`-\gamma e/R+w\sqrt{\rho e}\,z`$. Completing the
square in $`\sqrt e`$ yields

$$
H z\le \frac{C_0+bz^2}{R}
       +\frac{w^2\rho R}{4\gamma}z^2
       +t\sqrt{\frac{v}{1-v}}.
$$

The replay partitions the feasible $`(u,v)`$ region into closed boxes.
It discards each box using its geometry, the retained latitude inequality,
a negative phase mean bound, or the first harmonic. When the upper bound
$`C_{0,\max}`$ on $`C_0`$ is negative, the mean requires
$`z^2\ge-C_{0,\max}/b`$. The Haar estimate and $`|E_{22}|^2\le v`$ bound
$`z^2`$ from above. An outward bound makes the difference of the left and
right sides of the harmonic inequality a concave quadratic in $`z`$.
A strictly positive lower estimate at both endpoints excludes the
whole interval. The rational replay encloses each square root in a
verified rational interval. At the exact mark it closes all 1,640
boxes, including the two boxes excluded by geometry.

The lower trace bound follows from the coefficient-form inequality
$`(4x_1+x_0)^2\le15(1-x_0^2)`$ with $`x_0=-6501/7000`$. The weaker
algebraic endpoint is

$$
\frac{235813}{80000}-\frac7{80}\sqrt{\frac{20210997}{9800000}}.
$$

Evaluation of the variance inequality at the stated rational lower
endpoint has a strictly positive excess, and the excess increases for
smaller $`T(B)`$. Attainment by an admissible pencil remains open.

## Replay

~~~sh
set -o pipefail
python3 -IBS verify_coupled_harmonic.py | cmp - coupled-harmonic.exact.json
~~~

[Exact transcript](coupled-harmonic.exact.json)

[Two-harmonic bound on a closed marked neighborhood](coupled-two-harmonics.md)
