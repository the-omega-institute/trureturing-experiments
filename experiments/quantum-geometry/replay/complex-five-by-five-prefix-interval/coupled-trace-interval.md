# A trace interval at the coupled raw slice

Fix the marked complex contraction pencil and the Chern-selected
direction of [the coupled spectral obstruction](coupled-projective-slice.md).
The marked matrix is $`A=P(w_0)`$ and the coupled matrix is $`B=P(w_1)`$,
with orthogonal unit coefficient directions. Assume the inherited
middle gap $`\lambda_3>1/2`$ and $`\lambda_4<1/5`$ for the ordered squared
singular values of $`B`$. A unit bottom-right vector for $`B`$ lies in
the top-four right space of $`A`$ and its image under $`A`$ lies in the
bottom-left space of $`B`$.

Let $`\rho`$ be the fourth squared singular value of $`A`$. Write $`M`$
for the top-to-top block of $`A`$ in paired singular coordinates of
$`B`$. Zeroing $`M`$ leaves a rank-at-most-three matrix because the
top-right block has a nonzero kernel. Its kernel intersects the
top-four right space of $`A`$. Testing that vector gives
$`\lVert M\rVert_{\mathrm{op}}^2\ge\rho`$.
[Top-three deficit](coupled-deficit.md)

## A two-dimensional compression

In the paired top-three coordinates, choose a unit norm-attaining
vector $`x`$ for $`M`$. Compress both slices to a two-dimensional
subspace containing $`x`$ and $`Mx`$, enlarging their span when needed.
This preserves the norm of $`M`$. The compression of the top
diagonal of $`B`$ is still positive. Use the same basis change on
both sides to diagonalize it as $`G=\operatorname{diag}(\beta_1,\beta_2)`$
with $`\beta_1\ge\beta_2\ge0`$, and call the compression of $`M`$ by $`E`$.
Interlacing gives $`\beta_1^2\ge\lambda_2`$ and
$`\beta_2^2\ge\lambda_3`$.

Put $`r=\lVert E\rVert_F^2`$, $`d_2=2-\beta_1^2-\beta_2^2`$ and
$`\tau=\operatorname{tr}(GE)`$. Both coefficient slices form a
contraction pencil after compression. Apply the two-column Gram
determinant inequality on each side and average over complex unit
vectors in dimension two. The moment identity has denominator six.
In paired coordinates the two Haar terms give $`\lVert GE\rVert_F^2+\lVert EG\rVert_F^2+2|\tau|^2`$. Moving the two diagonal deficiency terms adds $`(1-\beta_i^2)+(1-\beta_j^2)`$ to the weight $`\beta_i^2+\beta_j^2`$ of $`|E_{ij}|^2`$. The sum is two for each entry. Since $`r\ge\rho`$ and $`d_2\ge0`$, the resulting bound is

$$
2r+2|\tau|^2\le d_2(6-2r),\qquad
(1-\lambda_2)+(1-\lambda_3)\ge d_2\ge \frac{\rho}{3-\rho}.
$$

For the exact marked spectrum of the earlier experiment,
$`\rho=27/100`$. Write
$`q=\beta_2 E_{11}+\beta_1 E_{22}`$. On the phase circle
$`L=\sqrt p G+e^{i\theta}\sqrt{1-p}E`$, contraction gives
$`\det(I-L^\ast L)\ge0`$. Using the two-by-two identity for the determinant of $`I-L^\ast L`$, the phase average is

$$
(1-p\beta_1^2)(1-p\beta_2^2)-(1-p)r
    +p(1-p)|q|^2+(1-p)^2|\det E|^2.
$$

The scalar entry bound gives $`|E_{22}|^2\le1-\beta_2^2`$.
The identity
$`|q|^2-|\tau|^2=(\beta_1^2-\beta_2^2)(|E_{22}|^2-|E_{11}|^2)`$
then gives $`|q|^2\le3d_2-(1+d_2)\rho+d_2^2`$.
The squared determinant of $`E`$ is at most $`r^2/4`$ and
$`r\le3d_2/(1+d_2)`$. The product $`(1-p\beta_1^2)(1-p\beta_2^2)`$ is at most $`(1-p+pd_2/2)^2`$ by the arithmetic–geometric mean inequality. At $`p=47/50`$ all three upper bounds increase with $`d_2\ge0`$ for $`\rho=27/100`$. Substituting
$`d_2\le229/2000`$ bounds the displayed phase average above by
$`-429265214003/22081960000000000`$. This contradicts
contraction and proves $`d_2>229/2000`$ for these marked data.

## Trace bounds at the specified marked spectrum

Put $`d=3-\lambda_1-\lambda_2-\lambda_3`$ and $`h=\lambda_4+\lambda_5`$.
The trace is $`3-d+h`$, with $`h<2/5`$ and $`d\ge d_2`$.
The spectral cube gives

$$
F(B)\ge 2(1-d)h,\qquad e_4(B)\ge(1-d)h.
$$

Indeed the product of the three top squares is at least $`1-d`$.
Expanding $`F(B)`$ adds nonnegative terms for pairs of top
deficiencies and the product of the two bottom squares. The
previous latitude inequality retains $`20e_4(B)/621`$ in addition
to $`F(B)`$, so $`(1262/621)(1-d)h\le C_{\max}`$.

At $`a=167/1250`$, $`y=7/20`$ and $`\Delta=0`$, with the specified
marked spectrum $`(1,1,5427/20000,27/100,0)`$, the ceiling is
$`339757/2000000`$. Set
$`\eta=3-3290557/1104250`$. A trace at least $`3-\eta`$ would give
$`h\ge d-\eta`$ and $`d<2/5+\eta`$. On the relevant interval
$`(1-d)(d-\eta)`$ is strictly increasing. The lower endpoint
$`d=229/2000`$ already saturates the ceiling, ruling out every
larger $`d`$ at that trace.

For a lower trace bound, center and scale the coefficient form by
$`m=3-a`$ and $`y`$, making its trace zero and Frobenius norm squared
$`5/4`$. The diagonal entries at $`w_0`$ and $`w_1`$ are $`x_0`$ and
$`x_1`$. The other three diagonal entries imply

$$
x_0^2+x_1^2+(x_0+x_1)^2/3\le 5/4.
$$

Here $`x_0=-6501/7000`$. At trace $`1411/500`$ the left side is
above $`5/4`$ by $`163/12250000`$. Its derivative in $`x_1`$ is $`(8x_1+2x_0)/3<0`$ throughout the lower trace half-line.
Therefore the coupled slice at these marked data satisfies

$$
\frac{1411}{500} < T(B) < \frac{3290557}{1104250}.
$$

The upper bound applies to directions with the stated coupled
vector property. The lower bound applies to all directions
orthogonal to the mark at these data. Feasibility in the remaining
interval and the global trial $`3583/250`$ remain open.

## Replay

~~~sh
python3 -IBS verify_coupled_slice.py
~~~

## Trace bounds across the full spread range

Keep the coupled-vector and middle-gap hypotheses above. Use the inherited ranges
$`0\le a\le167/1250`$, $`3/10\le y\le4a`$, and $`\Delta\ge0`$.
Remove one occurrence of the marked square $`s=5427/20000`$ and order the four
remaining squares as $`r_1\ge r_2\ge r_3\ge f`$. Set
$`R=T(A)-2-s`$ and $`\delta_A=2-r_1-r_2`$. Inserting $`s`$ into the four
values gives $`\rho=\max(f,\min(s,r_3))`$ and $`r_3=R+\delta_A-f`$.
The inherited trace bound $`T(A)\ge3-a-y`$ implies
$`\rho\ge\min(s,1-a-y-s-f)`$, including ties.

Use the same compression, with $`t=\beta_1^2-\beta_2^2\ge0`$.
The scalar entry bound gives
$`|q|^2\le3d_2-(1+d_2)r+t(d_2+t)/2`$.
If $`\xi=\lVert E\rVert_{\mathrm{op}}^2`$, the squared determinant is
$`\xi(r-\xi)\le r-\rho`$ because $`\rho\le\xi\le1`$.
With phase weight $`p=15/16`$, the phase-averaged determinant $`m`$ satisfies

$$
256m=1+15d_2+\tfrac{225}{4}(d_2^2-t^2)-16r+15|q|^2+|\det E|^2.
$$

Substituting the two bounds and completing the square gives

$$
0\le256m
\le1+60d_2+\tfrac{735}{13}d_2^2-(31+15d_2)\rho
 -\tfrac{195}{4}(t-d_2/13)^2-(30+15d_2)(r-\rho).
$$

The polynomial part on the right is strictly increasing in $`d_2\ge0`$
for $`0\le\rho\le1`$. Therefore a positive determinant margin

$$
(31+15D)\rho-1-60D-\tfrac{735}{13}D^2>0
$$

at any $`D\ge0`$ gives $`d\ge d_2>D`$.

For a proposed trace ceiling $`3-\eta`$ with
$`0\le\eta<\min(D,1/5)`$ and $`D<1`$, a violating trace would give
$`h\ge d-\eta`$ and $`d<2/5+\eta`$ by the middle gap.
The derivative of $`(1-d)(d-\eta)`$ is positive on that range.
Consequently the inherited budget
$`C=(50/3)a^2-(25/24)y^2-5\Delta/6`$ would have to exceed
$`(1262/621)(1-D)(D-\eta)`$. A nonnegative margin over the largest
possible budget rules out the violating trace.

| Bound on the smallest residual square | Strict upper bound on the coupled trace |
| ---: | ---: |
| $`f\le1/40`$ | $`29999/10000`$ |
| $`f\le3/200`$ | $`14977/5000`$ |

Both rows cover $`y\in[3/10,334/625]`$ subject to the inherited $`y\le4a`$.
The verifier uses $`a=167/1250`$ and $`\Delta=0`$ for the largest budget
at each $`y`$. It linearly interpolates $`D`$ between four rational nodes
for each row. The lower bound on $`\rho`$ is affine on each of the
three closed pieces. The determinant and budget margins are quadratic
on every piece, so the replay checks both endpoints and any interior
minimum exactly. The phase and spectral inequalities are established
above. The replay checks their rational margins.

Every coupled direction with the stated hypotheses satisfies these
bounds. The pencil can still satisfy the surviving necessary conditions,
and the global trial remains open.

[Full-spread bound from orthogonal fourth minors](orthogonal-latitude.md)
