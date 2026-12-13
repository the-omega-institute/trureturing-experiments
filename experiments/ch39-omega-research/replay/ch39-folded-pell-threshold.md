# A strong-pinching threshold bracket for the fixed Pell readout

In the all-depth Pell experiment, the sharp absolute score over all
finite preparation words is $`14/5`$ for
every supplied strength $`1893/10000\le\eta\le1`$, with equality at the
empty word. Three repeats of one native address exceed $`14/5`$ exactly
for $`0<\eta<\eta_3`$, where $`183913/10^6<\eta_3<183914/10^6`$.
An interleaved six-beat word exceeds $`14/5`$ at $`\eta=37/200`$. If
$`\eta_{\sup}`$ is the supremum of positive strengths at which some
finite word exceeds $`14/5`$ in magnitude, then
~~~math
\eta_3<\frac{37}{200}<\eta_{\sup}\le\frac{1893}{10000},\qquad
\frac{1893}{10000}-\frac{37}{200}=\frac{43}{10000}.
~~~
The sufficient strength improves #3747's $`1-\sqrt{53-20\sqrt2}/7`$.
The exact value of $`\eta_{\sup}`$ remains open. The definition
by supremum and the two bounds apply without a monotonicity assumption
on reachable scores as functions of strength.
[Experiments #3747](https://github.com/the-omega-institute/trureturing-experiments/pull/3747) ·
[Book #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) ·
[Chapter 39 Q2](https://github.com/the-omega-institute/trureturing-books/issues/10341)

## Fixed protocol

Use only the Pell seed $`(m,n)=(2,1)`$ on a definite sheet, with occupied
payload $`ww^{\mathsf T}/10`$ for $`w=(2,1,1,-2)`$ in slot order
$`(1,i,j,k)=(00,01,10,11)`$. A beat uses one of the
64 retained J.5 addresses, swaps the occupied sheet, conjugates its
payload by the corresponding orthogonal gate, pinches with
$`D_c(Y)=cY+(1-c)\operatorname{diag}(Y)`$ at retention $`c=1-\eta`$, and
applies $`Y\mapsto Y^2/\operatorname{tr}(Y^2)`$. Keep
the same real $`\eta\in[0,1]`$ for every beat and every word in a mixture.
Use the same sheet-blind joint terminal readout and score
$`S=E_{ZZ}+E_{ZX}+E_{XZ}-E_{XX}`$ as in #3745. The word, or the common
mixture of completed words, is selected before the terminal setting.
The four fixed terminal effects have signed pullbacks $`F,D,A,-N`$ in
the Pauli notation of #3747.
[Retained-address protocol and terminal parities](ch39-folded-pell-positive-pinching.md) ·
[All-depth Pell experiment](ch39-folded-pell-all-depth.md) ·
[Pinned Appendix J.5](https://github.com/the-omega-institute/trureturing-books/blob/dbffb3806abff0345b038d1a06543f289edff88b/books/quantum-geometry/en/appendix-j-s05-klein64-two-sheet-beat.md#L116-L149)

## The last pinch and the terminal cross

By #3747, all co-moving payloads have the form
$`(I+x(A+D)+aF+bN+zQ)/4`$ with nonnegative coefficients and
$`0\le z\le1`$. If $`\Gamma`$ is the full gate product, the last pinch
retains the preimage of row 1 under $`\Gamma`$. Gate transport permutes
rows and columns separately. A matching transported terminal cross
requires $`\Gamma`$ to fix row 3 and column 3, so its final pinch retains
row 1 or 2. A nonmatching cross gives $`|S|\le2`$. For a matching
cross, $`|S|\le 2x'+a'+b'`$ in the output coordinates.
[Gate transport, cone and score bound at the #3747 merge](https://github.com/the-omega-institute/trureturing-experiments/blob/ce293e97356239e8c27cf1cae76ebd9f42777dd1/experiments/ch39-omega-research/replay/ch39-folded-pell-all-depth.md#L15-L87)

Immediately before the last pinch put
~~~math
u=\frac{2x}{1+z},\qquad v=\frac{a+b}{1+z},\qquad
t=\frac{1-z}{1+z},\qquad d=\frac{a-b}{1+z}.
~~~
For row 2 exchange $`a,b`$ in the definition of $`d`$. Positivity of
the $`Q`$ blocks gives $`u,v\ge0`$, $`u^2+v^2\le1`$,
$`0\le t\le1`$ and $`|d|\le t`$. Write
$`e=(1-c)/(1+c)`$ and $`k=1-e`$. After the pinch, divide both blocks by
the scalar part of the plus block. The resulting plus and minus blocks
are $`I_++UA_++VF_+`$ and $`JI_-+KF_-`$, where, with the sign of the
minus axis chosen for the retained row,
~~~math
U=k\,\frac{u}{1+et},\qquad V=\frac{v+ed}{1+et},\qquad
J=\frac{e+t}{1+et},\qquad K=\frac{ev+d}{1+et}.
~~~
For example, row 1 sends $`(x,a,b,z)`$ to $`(cx,a,cb,cz)`$ and
substitution in the two blocks gives these ratios. The minus axis
changes sign when the definition of $`d`$ is reversed. Square the
blocks and normalize their common trace. The arm sum becomes
~~~math
2x'+a'+b'=\frac{4(U+V)}{1+U^2+V^2+J^2+K^2}.
~~~

The pair $`(u/(1+et),V)`$ is the weighted average of $`(u,v)`$ and
$`(0,d/t)`$ with weights $`1/(1+et)`$ and $`et/(1+et)`$, with zero
second weight when $`t=0`$. Both pairs lie in the unit disk. Also
$`V\ge0`$ because $`v\ge|d|`$ and $`e\le1`$. We have $`J\ge e`$ and
~~~math
J+K-e(1+V)=\frac{(1-e^2)(t+d)}{1+et}\ge0.
~~~
Expanding the squares about $`(e,eV)`$ and using
$`K-eV\ge-(J-e)`$ gives
~~~math
J^2+K^2-e^2(1+V^2)\ge 2e(1-V)(J-e).
\tag{1}
~~~
The maximum over the cone with unrestricted incoming PSD payload is
therefore the maximum of
~~~math
G_c(U,V)=\frac{4(U+V)}{U^2+(1+e^2)(1+V^2)},\qquad
U=kW,\quad W,V\ge0,\quad W^2+V^2\le1.
~~~
Every point in this disk achieves its displayed value in the relaxation.
Take $`z=1,x=W,a=b=V`$, a final identity frame and a row-1 pinch, so
$`t=d=0`$ and equality holds in (1). Two copies of the witness gate
$`H`$ below give the identity endpoint since $`H`$ is symmetric and
orthogonal. The incoming payload in the relaxation is free. With
this endpoint the fixed score equals the arm sum. The maximum is
continuous in $`c`$ by the disk parametrization.
It is strictly increasing because the domain in $`(U,V)`$ expands and
the denominator strictly decreases at every point with positive
numerator as $`c`$ increases.

## Rational certificate using the preceding pinch

Let $`\alpha=5/7`$ and $`\lambda=29/500`$. For comparison retention
$`C>0`$, denote $`e_C=(1-C)/(1+C)`$, $`k_C=1-e_C`$,
$`j_C=1+e_C^2`$, and now put $`W=U/k_C`$. Set
~~~math
\begin{aligned}
A_C &= k_C^2+\lambda,& B_C &= j_C+\lambda,\\
W_C &= \alpha k_C/A_C,& V_C &= \alpha/B_C,\\
\rho_C &= j_C-\lambda-A_C W_C^2-B_C V_C^2.
\end{aligned}
~~~
Completing two squares gives
~~~math
\begin{aligned}
U^2+j_C(1+V^2)-2\alpha(U+V)
={}&\rho_C+A_C(W-W_C)^2+B_C(V-V_C)^2\\
&+\lambda(1-W^2-V^2).
\end{aligned}
\tag{2}
~~~
The arm sum is at most $`14/5`$ if its denominator minus
$`2\alpha(U+V)`$ is nonnegative. When $`c\le C`$ we have
$`1+e^2\ge j_C`$ and $`0\le W\le u/(1+et)`$. In particular
$`W^2+V^2\le1`$. By (1) and (2) the true difference is bounded
below by the right side of (2) plus $`2e(1-V)(J-e)`$.

At $`C_0=40499/50000`$ the residue exceeds $`2/10^6`$, so the
relaxation certifies the ceiling for $`c\le C_0`$. At $`c=81/100`$,
take $`W=(1-q^2)/(1+q^2)`$ and $`V=2q/(1+q^2)`$ with
$`q=44/115`$ in $`G_c(kW,V)`$. The relaxed score exceeds $`14/5`$ by
$`94133578/35875082123215`$. Thus the unique crossing of the
unrestricted cone in strength lies in $`(19/100,9501/50000)`$.

For $`C_0\le c\le C=8107/10000`$, the two centers in (2) are inside
~~~math
[18/25,77/100]\times[13/20,7/10].
~~~
Outside this rectangle the residue plus a single square is bounded
below by the corresponding edge margin. The least of the four edge
margins exceeds $`19/100000`$. A depth-one word has $`z=1,a=b=3/5`$
on entry, hence $`V=3/5`$, and is covered by this case.

Inside the rectangle, the history has at least two beats.
Throughout the comparison range, $`1/10\le e\le11/100`$.

- If the preceding pinch retained row 1 or 2, its minus to plus trace
  ratio before squaring was at least $`e`$, since that pinch sends
  $`z`$ to $`cz`$ and $`z\le1`$. A normalized two-dimensional PSD
  block has purity in $`[1/2,1]`$. The squared blocks therefore
  give $`t\ge e^2/2`$ at entry to the last pinch. Using
  $`J-e=(1-e^2)t/(1+et)\ge(1-e)t`$, the correction in (1) is at
  least $`267/10^6`$. Its sum with $`\rho_C`$ exceeds $`10/100000`$.
- If the preceding pinch retained row 3, we have $`u\ge W\ge18/25`$
  and $`v=(1+et)V-ed\ge V-et(1-V)\ge1223/2000`$. Let
  $`(U_0,V_0)`$ be the preceding pinched plus coordinates and
  $`r^2=U_0^2+V_0^2`$. The preceding square sends these coordinates to
  $`(u,v)=2(U_0,V_0)/(1+r^2)`$. The rational inequality
  $`(18/25)^2+(1223/2000)^2>(140/149)^2`$, and monotonicity of
  $`2r/(1+r^2)`$ on $`[0,1]`$, give $`r>7/10`$ and
  $`V_0\ge (1223/2000)(149/200)`$. By the preceding row-3 ellipse
  $`U_0^2+V_0^2/c^2\le1`$ and $`1/C^2-1>13/25`$, we obtain
  ~~~math
  1-r^2\ge h,\qquad h=\frac{13}{25}
  \left(\frac{1223}{2000}\frac{149}{200}\right)^2.
  ~~~
  The radial slack on entry to the final pinch is
  $`1-u^2-v^2=((1-r^2)/(1+r^2))^2\ge(h/(2-h))^2`$.
  Convexity of the squared norm in the disk average, and
  $`W\le u/(1+et)`$, give
  $`1-W^2-V^2\ge(1-u^2-v^2)/(1+et)`$. The slack term in (2)
  is at least $`\lambda(h/(2-h))^2/(111/100)`$. Its sum with
  $`\rho_C`$ exceeds $`7/10^6`$.

These margins give $`|S|<14/5`$ for every nonempty finite word at
$`\eta\ge1893/10000`$. The empty word gives $`S=14/5`$. Linearity and
the triangle inequality extend the upper bound to common pre-setting
mixtures.

## The depth-three crossing

Let $`H`$ be the gate with address
$`u=(1-i-j+k)/2,\ v=(1-i+j+k)/2`$ and $`B=2H`$ its doubled matrix.
Use $`M_0=ww^{\mathsf T}`$ and the unnormalized recurrence
~~~math
M_{\ell+1}=\left[D_{1-\eta}(BM_\ell B^{\mathsf T})\right]^2.
~~~
Each $`M_\ell`$ is nonzero and PSD for $`\eta\in[0,1]`$, by trace
preservation of pinching, invertibility of $`B`$, and positivity of
the trace of the square of a nonzero PSD matrix. The omitted positive
scalars cancel from
$`S=\operatorname{tr}((F+D+A+N)M_\ell)/\operatorname{tr}M_\ell`$.
The replay checks that conjugation by $`H`$ fixes $`F+D+A+N`$. In
the co-moving cone the score of $`H^\ell`$ is then $`2x+a+b\ge0`$,
so its signed score equals its magnitude.

At depth three the sign of $`S-14/5`$ is the sign of
$`\eta P(\eta)`$. The primitive polynomial $`P`$ has these
coefficients in ascending order.
~~~text
288000000, -3729760000, 19270681600, -56631537216, 108539159296,
-145073270720, 140005613024, -99097031348, 51515884928, -19430564918,
5166785886, -917589179, 97831200, -4787200
~~~
The recurrence gives degree at most $`2,6,14`$ after successive beats,
so $`5\operatorname{tr}((F+D+A+N)M_3)-14\operatorname{tr}M_3`$ has
degree at most $`14`$. The replay verifies that this numerator is a
positive integer times $`\eta P(\eta)`$ by checking equality at
15 distinct integer arguments. These arguments are polynomial
evaluation nodes. The model uses physical strengths in $`[0,1]`$.

The ascending coefficient signs of
$`(1+T)^{13}P(T/(1+T))`$ are `++------------`. Descartes' rule gives at
most one positive root, hence at most one root of $`P`$ in $`(0,1)`$.
The signs at $`183913/10^6`$ and $`183914/10^6`$ are respectively
positive and negative, and $`P(0)>0`$. The leading transformed
coefficient is $`P(1)<0`$. This gives the stated interval of strict
exceedance. At $`\eta=1/10`$ the replay recovers the #3747 exact
score $`62498155224126739248/22197028796061236239`$.

## Six-beat lower witness

In chronological order use $`(H,H,H,H,G,G^{-1})`$. The address of
$`G`$ swaps the two quaternion labels of $`H`$. The native address
of $`G^{-1}`$ is $`((1-i-j-k)/2,\,(1-i+j-k)/2)`$. The replay checks
$`H^2=I`$ and $`G^{-1}G=I`$ from the addressed matrices, so the word
ends in the laboratory frame.

At $`\eta=37/200`$, apply the same matrix recurrence with the doubled
matrix of each gate and integer pinch weights $`200`$ on the diagonal
and $`163`$ off the diagonal. These weights multiply the true pinch by
a common positive factor, which cancels in the score. The fixed
terminal score satisfies
~~~math
\frac{118836248}{10^{12}}<S-\frac{14}{5}<\frac{118836249}{10^{12}}.
~~~
The trace denominator stays positive by the same argument as for
$`H^3`$, since every addressed gate is invertible. The fixed word's
score is continuous in strength, so the strict excess persists at
some strength above $`37/200`$ and gives the strict lower bound on
$`\eta_{\sup}`$.

## Exact replay and scope

From the experiment repository root run both standard-library Python
replays.
~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-all-depth.py
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-threshold.py
~~~
The first checks the finite gate, Pauli and terminal premises. The
second checks the polynomial identity and root signs, the six-beat
score interval, the relaxed crossing tests, and the rational margins
in the history certificate.
The transport, positivity and preceding-pinch arguments above extend
the bound to arbitrary finite words. Physical realization of the
normalized square, an endogenous choice of pinching strength, and
access to separated regional detectors remain open model questions.
