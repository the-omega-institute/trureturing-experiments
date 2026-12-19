# Orthogonal fourth minors bound the coupled trace

In the least-spread complex contraction pencil at trial $`3583/250`$,
use the mark $`s=5427/20000`$ and the [coupled direction](coupled-projective-slice.md).
Every such slice satisfies $`T(B)\lt5967/2000`$ throughout the inherited
spread interval $`y\in[3/10,334/625]`$. The hypotheses include
$`0\le a\le167/1250`$, $`y\le4a`$, $`\Delta\ge0`$, and the middle gap
$`\lambda_3(B)\gt1/2`$, $`\lambda_4(B)\lt1/5`$. The bound admits every
value of the smallest residual square $`f`$ allowed by these hypotheses.
The global trial remains open.

## Fourth minors from both centers

Write $`F=2e_2-4T+6`$ and
$`C=(50/3)a^2-(25/24)y^2-5\Delta/6`$. At each unit center $`w`$, the
inherited latitude identity is $`F(P(w))+24q_{F,w}(1/6)=C`$.
Here $`q_{F,w}`$ averages over unit perpendicular directions. The pointwise
reciprocal bound is $`F\ge[6/(3+2v_0)]e_4`$ for $`v_0=37/200`$.

The reciprocal bound at this value follows from $`6v_0^2\gt C`$ across
the whole range and the spectral-cube inequality $`F\ge2e_4-4e_5`$.
For a positive spectrum, if the sum of reciprocals were at most
$`2+3/v_0`$, then $`F\ge6v_0^2`$. To see this, minimize $`F`$ at a fixed
reciprocal sum and among minimizers minimize the sum of squared
reciprocals. For two reciprocals above one at fixed pair sum, $`F`$ is
constant plus a coefficient divided by their product. The minimum either
equalizes the pair or brings one to one. Thus the nonunit reciprocals all
coincide. With two to four unit squares the minimum over the allowed
reciprocal sums occurs at $`2+3/v_0`$, and the replay checks each such
spectrum. With zero or one unit square the minima without the sum
restriction are one and $`2/3`$. With five unit squares $`F=6`$.
These cases give
$`e_5\le e_4/(2+3/v_0)`$, which also holds when any square vanishes.

At squared latitude $`t=1/6`$, expand the matrix fourth minors of
$`P(\sqrt t\,w+\sqrt{1-t}\,z)`$. Distinct monomials in the perpendicular
coordinates of $`z`$ are orthogonal under the Haar mean by independent
coordinate phases. The constant term contributes $`t^4e_4(P(w))`$.
Choose the first perpendicular coordinate along a fixed unit $`w'`$.
The degree-four monomial $`z_1^4`$ contributes
$`(1-t)^4\mathbb E|z_1|^8 e_4(P(w'))`$. In complex dimension four,
$`\mathbb E|z_1|^8=4!3!/7!=1/35`$. The remaining terms contribute
nonnegative squared norms. Multiplying by the latitude and reciprocal
weights gives $`k=100/3033`$ and $`c=12500/21231`$. For orthogonal slices
$`A=P(w_0)`$ and $`B=P(w_1)`$, the two centers therefore give

$$
F(A)+k e_4(A)+c e_4(B)\le C,\qquad
F(B)+k e_4(B)+c e_4(A)\le C.
$$

## The marked trace and compression

Suppose $`T(B)\ge3-\eta`$ with $`\eta=33/2000`$. Write
$`R=T(A)-2-s`$ and $`x_D=(T(D)-(3-a))/y`$. For the two orthogonal coefficient
projections, the trace-free part of their difference with weights $`1`$
and $`n=1/16`$ has squared norm $`1+n^2-(1-n)^2/5`$. Its pairing with the
centered trace form, whose squared norm is $`5/4`$, gives
$`|x_A-n x_B|\le\sqrt{1+n^2+n/2}\lt m=101743/100000`$.
Since $`y x_B\ge a-\eta`$, the marked residual satisfies

$$
R\ge R_0(y)=1-s-(1-n)(167/1250)-n\eta-my .
$$

Delete one occurrence of $`s`$ from the marked spectrum and order the
remaining squares as $`r_1\ge r_2\ge r_3\ge f`$. The fourth square is
$`\rho=\max(f,\min(s,r_3))`$, and $`r_3\ge R-f`$.
Consequently $`\rho\ge\min(s,R/2)\ge R_0(y)/2`$ on the verified range.
The coupled-vector property gives a two-dimensional compression
$`(E,G)`$ with $`G=\operatorname{diag}(\beta_1,\beta_2)`$ and
$`\|E\|_{\mathrm{op}}^2\ge\rho`$. Write $`d`$ for the sum of the top three
spectral deficits of $`B`$, $`x=2-\beta_1^2-\beta_2^2\le d`$,
$`t=\beta_1^2-\beta_2^2\ge0`$, and $`u=\|E\|_F^2`$. The two-sided
Gram bound gives $`u+|\operatorname{tr}(GE)|^2\le x(3-u)`$ and hence
$`d\ge\rho/(3-\rho)`$.

For a supplied bound $`z\le\rho`$, use phase weight $`p=q/(1+q)`$
with $`q\gt2`$. Put $`Q_E=\beta_2 E_{11}+\beta_1 E_{22}`$.
The same two-sided bound and the diagonal entry estimate give
$`|Q_E|^2\le3x-(1+x)u+t(x+t)/2`$. The determinant obeys
$`|\det E|^2\le u-z`$. Averaging the determinant of
$`I-(\sqrt p G+e^{i\theta}\sqrt{1-p}E)^*(\sqrt p G+e^{i\theta}\sqrt{1-p}E)`$
and dividing by $`(1-p)^2`$ gives

$$
1+qx+q^2(x^2-t^2)/4-(1+q)u+q|Q_E|^2+|\det E|^2 .
$$

It is nonnegative. Substitution and completion of the square bound it
above by

$$
H_q(x,z)=1+4qx+\left(q^2/4+q/[4(q-2)]\right)x^2-(2q+1+qx)z .
$$

The discarded terms are
$`-(2q+qx)(u-z)-q(q-2)(t-x/(q-2))^2/4`$.
Since $`H_q(x,z)`$ increases in $`x\ge0`$, a positive margin
$`-H_q(D,z)`$ gives $`d\gt D`$. On the last panel the direct Gram bound
supplies the two deficit thresholds.

## Two contradictory budgets

On each closed panel choose an affine split $`b`$ with
$`R_0/2\le b\lt\min(s,R_0)`$. If $`\rho\lt b`$, then $`f`$ and $`g=R-f`$
are below $`b`$, and $`g\gt0`$. Transfer spectral mass from $`r_3`$ to
raise $`r_1,r_2`$ to one, leaving $`g`$. Each transfer decreases a fixed-sum
pair product, so both $`e_2`$ and $`e_4`$ weakly decrease. On the resulting
spectrum $`(1,1,s,g,f)`$, the expression $`F+k e_4`$ equals
$`KsR+Jfg`$ with $`K=2+k`$ and $`J=2+k(1+2s)`$. The identity
$`fg-b(R-b)=(b-f)(b-g)\gt0`$ retains the marked bottom product.
If $`\rho\ge b`$, use $`e_4(A)\ge sR`$ from the multiaffine inequality
$`e_3(r_1,r_2,r_3,f)\ge r_1+r_2+r_3+f-2`$ on the unit cube.

The sum $`h`$ of the bottom two squares of $`B`$ has $`h\ge d-\eta`$ and
$`d\lt2/5+\eta`$. The expansions of $`e_4(B)`$ and $`F(B)`$ give lower
bounds $`(1-d)h`$ and $`2(1-d)h`$, respectively. The function
$`\phi(d)=(1-d)(d-\eta)`$ is increasing on this deficit interval.
Use a deficit threshold $`D_A`$ from the compression at $`z=R_0/2`$
in the A-centered comparison, and a threshold $`D_B`$ at $`z=b`$
in the B-centered comparison. The two cases respectively require

$$
K s R_0+J b(R_0-b)+c\phi(D_A)\le C,\qquad
K\phi(D_B)+c s R_0\le C .
$$

The replay uses five contiguous closed panels and affine
$`b,D_A,D_B`$ on each. With
$`C\le(25/24)((334/625)^2-y^2)`$, both budget margins and both
compression margins are quadratic on each panel. It checks the
endpoints and any interior minimum. The twenty minima all exceed
$`1/10000`$. This excludes the proposed trace violation throughout
the inherited spread range.

The Chern argument forces a coupled direction somewhere on the
orthogonal projective hyperplane. This bound confines that locus to
$`h\lt d-33/2000`$. Connecting that locus to the bottom axis or kernel
in the marked-crossing reduction remains an open step.

~~~sh
set -o pipefail
python3 -IBS verify_orthogonal_latitude.py | cmp - orthogonal-latitude.exact.json
~~~

[Exact replay](orthogonal-latitude.exact.json)

[Joint latitude bound for two orthogonal coupled slices](two-coupled-directions.md)
