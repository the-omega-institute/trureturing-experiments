# Uniform fixed-readout bound for positive-pinching Pell histories

For the definite-sheet Pell seed $`w=(2,1,1,-2)`$, retention
$`c=1-\eta=9/10`$, and the fixed terminal score
$`S=E_{ZZ}+E_{ZX}+E_{XZ}-E_{XX}`$ of Experiments #3745, every finite
retained-address history satisfies $`|S|\le K=14121/5000<2\sqrt{2}`$.
This includes depth zero and common pre-setting mixtures of completed
histories. Five repeats of one native address give $`S>28211/10000`$.
Thus the supremum of $`|S|`$ lies in $`(28211/10000,14121/5000]`$, with
its sharp value open.
[#3745 protocol](ch39-folded-pell-positive-pinching.md) ·
[Chapter 39 research](https://github.com/the-omega-institute/trureturing-books/issues/8453) ·
[Question 2](https://github.com/the-omega-institute/trureturing-books/issues/10341)

## Transport the pinch and the readout

The occupied sheet swaps at each beat. In slot order $`(00,01,10,11)`$ its
payload starts at $`ww^{\mathsf T}/10`$. A beat conjugates by the native
payload gate $`G`$, applies $`D_c(Y)=cY+(1-c)\operatorname{diag}(Y)`$,
then applies $`\Theta(Y)=Y^2/\operatorname{tr}(Y^2)`$. Use the J.5 Pauli
square with the usual real $`X,Z`$ and $`W=XZ`$.

| Row | Column 1 | Column 2 | Column 3 |
| --- | --- | --- | --- |
| 1 | $`I\otimes Z`$ | $`Z\otimes I`$ | $`F=Z\otimes Z`$ |
| 2 | $`X\otimes I`$ | $`I\otimes X`$ | $`-N=X\otimes X`$ |
| 3 | $`A=X\otimes Z`$ | $`D=Z\otimes X`$ | $`Q=-W\otimes W`$ |

The replay checks orthogonality and the signed conjugation of all nine
axes for each of the 64 gates. Each induced action permutes rows and
columns separately. Signed permutations with that property are closed
under composition and inversion, so the check covers every gate
product $`\Gamma=G_t\cdots G_1`$ and its inverse. For the current step,
write $`Y=\Gamma_{t-1}^{\mathsf T}P_{t-1}\Gamma_{t-1}`$ for the incoming
payload in the co-moving frame. Since $`\Gamma_t=G_t\Gamma_{t-1}`$, the
rotated laboratory payload is $`\Gamma_tY\Gamma_t^{\mathsf T}`$. The
diagonal projection is the trace-orthogonal projection onto the span
of the identity and row 1. Pulling it back by $`\Gamma_t`$ projects
onto the identity and the preimage of row 1, with weight $`1-c`$ added
to $`cY`$. Orthogonal conjugation commutes with $`\Theta`$, giving a
pinch retaining one row before each normalized square.
[Appendix J.5](https://github.com/the-omega-institute/trureturing-books/blob/dbffb3806abff0345b038d1a06543f289edff88b/books/quantum-geometry/en/appendix-j-s05-klein64-two-sheet-beat.md#L116-L149)

## The positive cone and the terminal score

In the co-moving frame the seed has the form
$`P=(I+x(A+D)+aF+bN+zQ)/4`$ with
$`(x,a,b,z)=(4/5,3/5,3/5,1)`$. The row pinch retains respectively
$`a`$, $`b`$, or $`(x,z)`$ and scales the other coefficients by $`c`$.
For the pinched tuple the normalized square is
~~~math
(x',a',b',z') =
\frac{2\bigl(x(1+z),\, a+bz,\, b+az,\, z+x^2+ab\bigr)}
     {1+2x^2+a^2+b^2+z^2}.
~~~
Here $`AD=FN=Q`$, multiplication by $`Q`$ interchanges $`A,D`$ and
$`F,N`$, and each of $`A,D`$ anticommutes with each of $`F,N`$. The
formula preserves the form and positivity of its four coefficients.
The pinch preserves positive semidefiniteness and trace. The square
preserves positive semidefiniteness and is normalized to trace one. Since $`Q`$ is an involution, $`0\le z\le1`$.

The restrictions to the two-dimensional eigenspaces of $`Q`$ are
$`[(1+z)I_++2xA_++(a+b)F_+]/4`$ and
$`[(1-z)I_-+(a-b)F_-]/4`$. The plus axes are anticommuting involutions and $`F_-`$ is an
involution. The restricted Pauli axes $`A_+,F_+,F_-`$ are traceless by
Pauli trace orthogonality against the block projectors $`(I\pm Q)/2`$.
The density blocks have traces $`(1\pm z)/2`$. Positive semidefiniteness gives
~~~math
u=\frac{2x}{1+z},\qquad v=\frac{a+b}{1+z},\qquad
u^2+v^2\le1,\qquad |a-b|\le1-z.
~~~

The fixed terminal pullbacks have support on the four arms of the cross
centered at row 3, column 3. Transporting them by the endpoint frame
gives a signed cross with its center omitted. If the centers share a
row or a column, only the two arms along that line can meet the payload
support. If the centers share neither, the two crosses intersect in
two cells. Each coefficient has magnitude at most one by positivity
and the involution property, so $`|S|\le2`$ for distinct centers. A
matching center gives $`|S|\le 2x'+a'+b'`$ for the output tuple.

For the final pinched input let $`U,V`$ be the two normalized plus-block
coordinates. They are nonnegative with $`U^2+V^2\le1`$. Squaring sends
them to $`2(U,V)/(1+U^2+V^2)`$. With $`m`$ the output plus-block trace
weight, the matching-center bound is $`m f(U,V)`$, where
$`f(U,V)=4(U+V)/(1+U^2+V^2)`$. On the unit disk
$`f\le2\sqrt2`$ by Cauchy–Schwarz and $`2r\le1+r^2`$ for
$`r=\sqrt{U^2+V^2}`$.

## Rational certificate for the last row

For $`U^2+V^2/s^2\le1`$ with $`s,L>0`$ and $`\lambda\ge0`$,
~~~math
L(1+U^2+V^2)-4(U+V)
\ \ge\
L-\lambda-\frac4{L+\lambda}-\frac4{L+\lambda/s^2}.
~~~
Add the nonpositive term $`\lambda(U^2+V^2/s^2-1)`$ to the left
side and complete both squares to obtain the lower bound. The same
formula applies with the coordinates exchanged.

- **Row 3.** Here $`(U,V)=(u,cv)`$. With
  $`(L,\lambda,s)=(K,3/20,c)`$ the residue is positive, so
  $`m f(U,V)\le K`$ using $`m\le1`$.
- **Rows 1 and 2, input $`z\le199/200`$.** The pre-square trace weights
  are $`(1\pm cz)/2`$. Each normalized two-dimensional PSD block has
  purity in $`[1/2,1]`$, giving
  $`m\le M(z)=2(1+cz)^2/[2(1+cz)^2+(1-cz)^2]`$.
  This increases on $`[0,1]`$ because $`(1-cz)/(1+cz)`$ decreases
  there. The exact inequality $`K^2>8M(199/200)^2`$ and the unit-disk
  bound yield $`m f(U,V)<K`$.
- **Rows 1 and 2, input $`z\ge199/200`$.** Put
  $`\delta=(1-c)(1-z)/(2(1+cz))\le1/7582`$. Then
  $`U=c(1+z)u/(1+cz)\le(18/19)u`$ and
  $`V=(1-\delta)v\pm(1-c)(a-b)/(2(1+cz))\le v+\delta`$
  by the PSD bound. Thus $`V_0=\max(0,V-\delta)\le v`$,
  $`0\le V-V_0\le\delta`$, and $`U^2/(18/19)^2+V_0^2\le1`$.
  Apply the exchanged-coordinate certificate with
  $`(L,\lambda,s)=(14137/5000,3/40,18/19)`$ to bound
  $`f(U,V_0)\le L`$. The denominator of $`f`$ is nondecreasing
  from $`V_0`$ to $`V`$, so $`f(U,V)\le f(U,V_0)+4\delta`$.
  The rational inequality $`M(1)(L+4/7582)<K`$, with
  $`M(1)=722/723`$, finishes this case.

The empty word gives $`14/5`$. Linearity of the common terminal score
extends the bound to pre-setting mixtures. The gap is strict since
$`8-K^2=597359/25000000`$.

## A strict all-depth gap for every positive pinching strength

Use the fixed seed, shared pre-setting history, fixed terminal effects,
and co-moving Pauli coordinates above.
Let $`c=1-\eta`$ with $`0\leq c<1`$. The row pinches and normalized
square preserve the same support and nonnegative coordinates throughout
this retention range. All traces that normalize a nonzero trace-one PSD
input square are positive.

For a nonempty word with a matching final readout cross, put
$`r^2=U^2+V^2\leq1`$, where $`U,V\geq0`$ are the normalized plus-block
coordinates immediately after the final pinch. The absolute score is at
most $`m f(U,V)`$, with $`m\leq1`$ the plus-block weight after squaring
and $`f(U,V)=4(U+V)/(1+r^2)`$.

If the final row keeps the $`x,z`$ coefficients, $`U=u,V=cv`$ for
$`u^2+v^2\leq1`$. Then $`U+V\leq\sqrt{1+c^2}`$ and $`U+V\leq\sqrt2\,r`$.
Let $`r_*=\sqrt{(1+c^2)/2}\leq1`$. On $`r\leq r_*`$ the function
$`4\sqrt2\,r/(1+r^2)`$ is increasing. On $`r\geq r_*`$, the function
$`4\sqrt{1+c^2}/(1+r^2)`$ is decreasing. Their joined bound attains its
maximum at $`r_*`$, giving
~~~math
f(U,V)\leq C_3(c)=\frac{8\sqrt{1+c^2}}{3+c^2}.
~~~
Indeed $`8-C_3(c)^2=8(1-c^2)^2/(3+c^2)^2>0`$.

If the final row keeps $`a`$ or $`b`$, write $`z\in[0,1]`$ for the entry
coefficient of the plus-block involution. The plus and minus traces
immediately after pinching are $`(1+cz)/2`$ and $`(1-cz)/2`$. For a
normalized positive $`2\times2`$ block the purity lies in $`[1/2,1]`$, so
$`m\leq 2(1+cz)^2/(2(1+cz)^2+(1-cz)^2)`$. This bound increases in $`z`$
because $`(1-cz)/(1+cz)`$ decreases. Thus
~~~math
m f(U,V)\leq C_{12}(c)
= 2\sqrt 2\,\frac{2(1+c)^2}{2(1+c)^2+(1-c)^2}<2\sqrt2.
~~~
The last strict inequality uses $`c<1`$. A nonmatching readout cross
gives absolute score at most $`2`$, and the empty word gives $`14/5`$.
Consequently every finite word and every common pre-setting mixture
satisfies
~~~math
|S|\leq\max\{14/5,C_3(1-\eta),C_{12}(1-\eta)\}<2\sqrt2
\qquad (0<\eta\leq1).
~~~
At $`\eta=1`$ the right side is $`14/5`$, attained by the empty word.
For $`\eta=1/10`$ the separate rational certificate $`14121/5000`$
is sharper. As $`\eta\downarrow0`$ the displayed envelope tends to
$`2\sqrt2`$; the coherent endpoint itself has the sharp value $`14/5`$.

### A range where the coherent ceiling is attained through every depth

Let $`c_*=\sqrt{53-20\sqrt2}/7`$. The squared row-3 bound is at most
$`196/25`$ exactly when
$`49(c^2)^2-106c^2+41\geq0`$ on $`0\leq c\leq1`$, which is $`c\leq c_*`$.
Moreover $`c_*<5/7`$ since $`28<20\sqrt2`$. The row-1 or row-2 bound
increases with $`c`$. At $`5/7`$ its square is $`8(72/73)^2<196/25`$.
So if $`\eta\geq 1-c_*`$, the sharp all-depth bound, with depth zero
allowed, is $`14/5`$. The derivation certifies this interval without
asserting it is maximal.
The [threshold follow-up](ch39-folded-pell-threshold.md) certifies the
larger interval $`1893/10000\le\eta\le1`$ and gives a lower bound on the
supremum of strengths admitting a finite-word exceedance.

## Exact replay and scope

From the experiment repository root run

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-all-depth.py
~~~

The replay checks the finite gate predicate, the Pauli identities and
terminal pullbacks, and the rational certificate margins. It then uses
the #3745 integer matrix kernel to repeat the native address
$`u=(1-i-j+k)/2,\ v=(1-i+j+k)/2`$ five times. The depth-three score
$`62498155224126739248/22197028796061236239`$ exceeds the sharp
through-two ceiling $`604588860/215166211`$, and depth five supplies the
stated lower bound. The all-depth upper bound follows from the cone
induction and final-pinch argument.

The bounds use the supplied Pell singleton, the stipulated nonlinear
preparation, and the fixed sheet-blind joint terminal analyzer of #3745.
The interval between the depth-five witness and the rational upper bound
uses strength $`\eta=1/10`$. Physical implementation of the
normalized square and separate regional detector access remain open
model questions.
