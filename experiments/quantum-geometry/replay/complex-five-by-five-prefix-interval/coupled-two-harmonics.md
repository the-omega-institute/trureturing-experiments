# Two-harmonic bound near the marked spectrum

In the least-spread complex contraction pencil at trial $`3583/250`$, every
coupled slice in the following closed parameter box satisfies
$`T(B)\lt2953/1000`$. The box includes the mark of the
[first-harmonic calculation](coupled-harmonic.md). The ordered squares
of the marked slice $`A`$ are $`(\alpha,\beta,s,\rho_4,f)`$.

| Parameter | Closed interval |
| --- | --- |
| $`a`$ | $`[133/1000,167/1250]`$ |
| $`y`$ | $`[87/250,44/125]`$ |
| $`\Delta`$ | $`[0,1/1000]`$ |
| $`\alpha,\beta`$ | $`[997/1000,1]`$ each |
| $`s`$ | $`[5427/20000,5427/20000]`$ |
| $`\rho_4`$ | $`[67/250,271/1000]`$ |
| $`f`$ | $`[0,1/1000]`$ |

The inherited contraction and coefficient form still apply. The bound
is conditional on these hypotheses and the marked inputs. The global
trial remains open. [Coupled pencil](coupled-projective-slice.md)

## Uniform compression

The latitude bound $`F+k e_4\le C(a,y,\Delta)`$ has $`k=20/621`$ and
$`C=50a^2/3-25y^2/24-5\Delta/6\le256999/1500000`$ throughout the box.
For the centered form use $`x_0=(T(A)-(3-a))/y\lt-3/4`$. Every orthogonal
unit direction has $`x_0^2+x_1^2+(x_0+x_1)^2/3\le5/4`$, so
$`x_1\gt-23/50`$ and its trace exceeds $`16903/6250`$.
If a square $`z_0\in[1/5,1/2]`$ occurs in that direction, deleting it from
$`F`$ leaves the nonnegative four-square expression plus
$`2z_0(T(B)-2-z_0)`$. This term exceeds the latitude budget at both
endpoints by the exact checks. Concavity excludes the interval.
Two large squares would cap the trace at $`13/5`$, and four large squares
would force $`F\ge1/2`$ by multiaffinity. Thus there are three top squares
above $`1/2`$ and two bottom squares below $`1/5`$.

Use the coupled bottom-vector property and compress to the common paired
plane, as in the first-harmonic bound. Write the two slices as
$`G=\operatorname{diag}(\beta_1,\beta_2)`$ and $`E`$, with
$`\beta_1\ge\beta_2\gt0`$ and $`\|E\|_{\mathrm{op}}^2\ge\rho=67/250`$.
Set $`u=1-\beta_1^2`$, $`v=1-\beta_2^2`$, $`x=u+v`$, $`t=v-u`$ and $`X=uv`$.
If a slice violated the bound, $`T(B)\ge3-\eta`$ with $`\eta=47/1000`$.
The phase mean and retained latitude inequalities of the first-harmonic
calculation give $`29/250\lt x\lt31/200`$ and

$$
C\ge(2+k)(1-x)(x-\eta)+(2+k(x-\eta))X .
$$

## Diagonal entries and both Fourier coefficients

The two-column contraction $`[Ge_2,Ee_2]`$ gives
$`|E_{22}|^2\le v(1-|E_{12}|^2)`$. Applying the adjoint pencil gives
the same inequality with $`E_{21}`$. Adding and using
$`r=\|E\|_F^2\ge\rho`$ and $`|E_{11}|^2\le u`$ yields

$$
|E_{22}|^2\le\min\left(v,\frac{v(2-\rho+u)}{2-v}\right),\qquad
|E_{11}|^2\le\min\left(u,\frac{u(2-\rho+v)}{2-u}\right).
$$

Put $`q_E=\beta_2 E_{11}+\beta_1 E_{22}`$, $`z=|q_E|`$ and
$`\tau=\operatorname{tr}(GE)`$. The Haar bound gives
$`z^2\le3x-(1+x)\rho+t|E_{22}|^2`$. For $`p\in\{15/16,47/50\}`$, set
$`w=1-p`$, $`b=pw`$, and $`\Pi=\beta_1\beta_2`$.
For $`L=\sqrt pG+e^{i\theta}\sqrt w E`$, the nonnegative polynomial
$`\det(I-L^*L)`$ has second harmonic $`a_2=b\Pi\det(E)`$ and mean $`m`$.
An opposite pair of phases cancels the first harmonic and gives
$`m\ge2|a_2|`$. The first-harmonic phase pair gives $`m\ge\sqrt2|a_1|`$.
Let

$$
J(z)=w^2+bx+p^2X-w\rho+bz^2 .
$$

The bound $`r\le3x/(1+x)\lt2\rho`$ implies
$`|\det(E)|^2\le\rho(r-\rho)`$. The exact mean is
$`m=J(z)-w(r-\rho)+w^2|\det(E)|^2\le J(z)`$. Hence the second harmonic
gives $`|\det(E)|\le J(z)/(2b\Pi)`$. Insert this into the first harmonic
using either of the identities

$$
\begin{aligned}
\tau-p\Pi q_E&=(w+pv)(\beta_1/\beta_2)q_E-(t/\beta_2)E_{22},\\
\tau-p\Pi q_E&=(w+pu)(\beta_2/\beta_1)q_E+(t/\beta_1)E_{11}.
\end{aligned}
$$

If $`H`$ denotes the corresponding multiplier of $`q_E`$ and $`F_d`$ the
upper bound on the entry term from the displayed diagonal bounds, then

$$
Hz\le \frac{J(z)}{\sqrt{2b}}+\frac{wzJ(z)}{2b\Pi}+F_d .
$$

Over each closed $`(x,t)`$ box the replay inflates $`J`$, uses
$`J\ge0`$ and the Haar bound to enclose $`z`$, and rounds square roots
outward using rational inequalities. The difference between a lower
bound on the left side and the inflated right side is concave in
$`z\ge0`$. Positive margins at both endpoints thus exclude the full
interval. The rational subdivision closes 854 leaves, using both entry
identities, with smallest recorded directed margin $`20659/10^{12}`$.

~~~sh
set -o pipefail
python3 -IBS verify_coupled_two_harmonics.py | cmp - coupled-two-harmonics.exact.json
~~~

[Exact replay](coupled-two-harmonics.exact.json)
