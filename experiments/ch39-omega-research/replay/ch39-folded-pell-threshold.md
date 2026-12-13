# A strong-pinching threshold bracket for the fixed Pell readout

In the all-depth Pell experiment, the sharp absolute score over all
finite preparation words is $`14/5`$ for
every supplied strength $`467799/2500000\le\eta\le1`$. The empty word
attains it, every nonempty word lies strictly below it in absolute
score, and every common pre-setting mixture satisfies $`|S|\le14/5`$.
A mixture attains equality exactly when it assigns unit mass to the
empty word. For $`46767/250000\le\eta\le3743/20000`$, every nonempty
native word reaching $`|S|\ge14/5`$ ends in chronological retained rows
`132` or `231`.
Three repeats of one native address exceed $`14/5`$ exactly
for $`0<\eta<\eta_3`$, where $`183913/10^6<\eta_3<183914/10^6`$.
A fixed interleaved six-beat word exceeds $`14/5`$ exactly for
$`0<\eta<\eta_6`$, where
$`185294383139/10^{12}<\eta_6<185294383140/10^{12}`$. A native
seventeen-beat word at $`\eta=46767/250000`$ has
$`674946/10^{12}<S-14/5<674947/10^{12}`$. If
$`\eta_{\sup}`$ is the supremum of positive strengths at which some
finite word exceeds $`14/5`$ in magnitude, then
~~~math
\eta_3<\frac{37}{200}<\eta_6<\frac{46767}{250000}
<\eta_{\sup}\le\frac{467799}{2500000},
\qquad
\frac{467799}{2500000}-\eta_{\sup}<\frac{129}{2500000}.
~~~
The sufficient strength improves the #3750 endpoint $`3743/20000`$
by $`76/2500000`$.
The exact value of $`\eta_{\sup}`$ remains open. The definition
by supremum and the two bounds apply without a monotonicity assumption
on reachable scores as functions of strength.
[Experiments #3750](https://github.com/the-omega-institute/trureturing-experiments/pull/3750) ·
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

## Refined all-depth upper certificate

Keep $`\alpha,\lambda`$ and the last-pinch formulas (1)–(2). The
preceding certificate covers $`c\le8107/10000`$. For
$`8107/10000\le c\le C=1623/2000`$, put $`W=U/k_C`$ as before and
write
~~~math
D=1+U^2+V^2+J^2+K^2-2\alpha(U+V).
~~~
Equations (1)–(2) give
~~~math
D\ge \rho_C+A_C(W-W_C)^2+B_C(V-V_C)^2
  +\lambda(1-W^2-V^2)+2e(1-V)(J-e).
~~~
The comparison uses $`1+e^2\ge j_C`$. The disk bound and $`J\ge e`$
give nonnegative last two terms.

The two centers lie inside the rectangle
~~~math
[1447/2000,191/250]\times[6503/10000,6863/10000].
~~~
With $`w_{\min},w_{\max},v_{\min},v_{\max}`$ denoting its edges, the
replay checks $`\rho_C>-345/10^6`$ and that the residue plus the
corresponding single square exceeds $`3/10^7`$ at each edge. The
same edge margin applies farther out. In particular, a depth-one
word has $`V=3/5<v_{\min}`$.

Inside the rectangle set $`E_0=13/125`$, $`E_1=21/200`$ and
$`t_0=27/5000`$. Over the whole comparison interval
$`E_0<e<E_1`$. For $`t\ge t_0`$, use
$`J-e=(1-e^2)t/(1+et)`$ and the increasing function
$`t/(1+E_1t)`$ to get
~~~math
2e(1-V)(J-e)\ \ge\
\frac{2E_0(1-v_{\max})(1-E_1^2)t_0}{1+E_1t_0}
>\frac{348}{10^6}.
~~~
For $`t<t_0`$, a preceding row 1 or 2 would give
$`t\ge e^2/2>E_0^2/2>t_0`$ by the earlier purity argument. The
preceding row is therefore 3. The last-pinch formulas and $`d\le t`$
give $`u\ge w_{\min}`$ and
$`v\ge v_*:=v_{\min}-E_1t_0(1-v_{\min})`$. Let $`(U_0,V_0)`$ be
the plus vector after the preceding pinch and $`r`$ its radius.
The preceding square sends it to $`2(U_0,V_0)/(1+r^2)`$. At
$`r_0=789/1000`$ the replay verifies
~~~math
w_{\min}^2+v_*^2>\left(\frac{2r_0}{1+r_0^2}\right)^2,
~~~
so $`r>r_0`$. Then $`V_0\ge v_*(1+r_0^2)/2`$ and the row-3
ellipse $`U_0^2+V_0^2/c^2\le1`$ gives
~~~math
1-r^2\ge h:=\left(\frac{1}{C^2}-1\right)
      \left(\frac{v_*(1+r_0^2)}{2}\right)^2,\qquad 0<h<1.
~~~
The preceding square gives radial slack
$`1-u^2-v^2\ge(h/(2-h))^2`$. Using the last-pinch disk average,
~~~math
\lambda(1-W^2-V^2)\ge
\frac{\lambda}{1+E_1t_0}\left(\frac{h}{2-h}\right)^2
>\frac{350}{10^6}.
~~~
Both interior margins exceed $`-\rho_C`$. Thus $`D>0`$ for each
matching nonempty word in the added interval. Nonmatching words
have $`|S|\le2`$. Together with the preceding certificate this
gives $`|S|<14/5`$ for every nonempty word at $`\eta\ge377/2000`$.
The empty word gives equality, and common pre-setting mixtures
satisfy $`|S|\le14/5`$ by linearity and the triangle inequality.

## Uniform certificate using two preceding beats

The preceding certificates cover $`c\le1623/2000`$. For
$`1623/2000\le c\le C=16257/20000`$, set $`e_0=(1-C)/(1+C)`$,
$`k_0=1-e_0`$, $`E=21/200`$, $`T=2/125`$ and $`T_3=2T^2`$.
Throughout this interval $`e_0\le e<E`$ and $`k\le k_0`$.
In a fixed orientation a row-3 pinch gives
$`(U,V,J,K)=(u,cv,t,cd)`$, by scaling the $`a,b`$ coordinates
and retaining $`x,z`$. In the orientation of any pinch, put
$`r^2=U^2+V^2`$. The square sends the plus vector, trace ratio,
and signed minus coordinate respectively to
~~~math
\frac{2(U,V)}{1+r^2},\qquad
\frac{J^2+K^2}{1+r^2},\qquad
\frac{2JK}{1+r^2}.
~~~
The minus coordinate changes sign if the next row uses the opposite
orientation.

Every prefix has $`t\le T`$, and one ending in row 3 has $`t\le T_3`$.
The seed is $`(u,v,t,d)=(4/5,3/5,0,0)`$. If the next pinch is row 1
or 2, then $`J\le e+t`$ and
$`|K|\le eV+t`$ since $`K=eV+(1-e^2)d/(1+et)`$.
For $`0\le V\le1`$ one has $`(1+V)/(1+V^2)\le5/4`$ since
$`5V^2-4V+1>0`$. Dividing $`(e+t)^2+(eV+t)^2`$ by
$`1+V^2\le1+r^2`$ bounds the new trace ratio by
$`E^2+(5/2)ET+2T^2<T`$. At row 3 the new ratio is bounded by
$`2T^2<T`$ since $`|d|\le t`$. This proves the caps by induction.

At a matching last pinch put $`W=U/k_0`$ and keep $`D`$ as in the
preceding section. The disk average gives $`W\le u`$,
$`0\le V\le1`$ and $`1-W^2-V^2\ge(1-u^2-v^2)/(1+et)`$.
Writing $`\ell=(1-e^2)/(1+et)`$, the full minus-block correction is
~~~math
M=J^2+K^2-e^2(1+V^2)
 =2e\ell(t+Vd)+\ell^2(t^2+d^2)\ge0 .
~~~
Use the square completion (2) with $`\lambda=307/5000`$ and the
comparison retention $`C`$ of this section. Write
$`Q_0(W,V)=\rho_C+A_C(W-W_C)^2+B_C(V-V_C)^2`$.
Since $`1+e^2\ge1+e_0^2`$, we have
~~~math
D\ge Q_0+\lambda(1-W^2-V^2)+M.
\tag{3}
~~~
The replay checks the positive $`V=3/5`$ edge margin of $`Q_0`$
and $`V_C>3/5`$, so $`V\le3/5`$ suffices for $`D>0`$.
This covers the seed at depth one. At depth two with a penultimate
row 3, that row preserves $`t=d=0`$ and gives
$`v=2c(3/5)/(1+(4/5)^2+c^2(3/5)^2)<3/5`$ since
$`2C<1+(4/5)^2`$. The final pinch has $`V=v`$, so the same
edge covers this case.

### Penultimate row 1 or 2

Suppose $`D\le0`$. The positive edge margins and the centers of
$`Q_0`$ force $`W>71/100`$ and $`V<7/10`$. Let $`r`$ be the
penultimate pinched plus radius and $`s=(1-r^2)/(1+r^2)`$.
The post-square coordinates are $`(u,v)=(1+s)(U_{\rm p},V_{\rm p})`$,
where $`(U_{\rm p},V_{\rm p})`$ is the penultimate pinched plus
vector, and $`1-u^2-v^2=s^2`$. Its rescaled disk
$`(U_{\rm p}/k)^2+V_{\rm p}^2\le1`$ gives
~~~math
g_1 u^2\le 2s(1+s),\qquad g_1=k_0^{-2}-1.
~~~
The replay checks $`g_1(71/100)^2>2(57/1000)(1+57/1000)`$,
so $`s>57/1000`$. For the penultimate minus coordinates
$`J_{\rm p},K_{\rm p}`$ the square yields
$`t=(J_{\rm p}^2+K_{\rm p}^2)/(1+r^2)`$ and
$`d=\pm2J_{\rm p}K_{\rm p}/(1+r^2)`$. Completing the square in
$`K_{\rm p}`$ gives
~~~math
t+Vd\ge\frac{(1-V^2)J_{\rm p}^2}{1+r^2}
\ge\frac{(1-V^2)e^2}{2}.
~~~
Using this in $`M`$, and using the radial slack and trace cap in
(3), gives
~~~math
D\ge\rho_C+
\frac{\lambda(57/1000)^2+e_0^3(1-E^2)(1-(7/10)^2)}{1+ET}
>\frac1{20000}.
~~~
This contradicts $`D\le0`$.

### Penultimate row 3

With depths one and two covered for this case, the penultimate
pinch has an older beat. Let $`(p,q)`$ be its plus input and
$`b_{\rm r}=\sqrt{1-p^2-q^2}`$ its input radial deficit in square
root form. The row-3 pinch gives $`(p,cq)`$ of radius $`r`$,
and the square sends it to $`(u,v)=(1+s)(p,cq)`$ for
$`s=(1-r^2)/(1+r^2)`$. Writing $`Z=(1+s)b_{\rm r}`$ gives the
two identities
~~~math
1-u^2-v^2=s^2,\qquad
2s(1+s)=(c^{-2}-1)v^2+Z^2.
~~~
The second follows by multiplying
$`1-r^2=(c^{-2}-1)(cq)^2+b_{\rm r}^2`$ by $`(1+s)^2`$.
Now $`t\le T_3`$, so (3) gives $`D\ge Q_0+\lambda s^2/(1+ET_3)`$.
The replay checks $`\rho_C+\lambda(21/200)^2/(1+ET_3)>0`$,
forcing $`s<21/200`$ if $`D\le0`$.

Set $`a_0=21/200`$, $`g_3=C^{-2}-1`$ and
$`h=\lambda/((1+ET_3)(2+1/a_0))`$. The square $`(s-a_0)^2`$
gives $`2s(1+s)\le a_0+(2+1/a_0)s^2`$. Since
$`d\le t`$ and $`V\le1`$, the final pinch gives
$`v\ge v_{\rm lo}(V)=(1+ET_3)V-ET_3`$. The square
$`(v-2/3)^2`$ gives $`v^2\ge L_3(V)=2(2/3)v_{\rm lo}(V)-(2/3)^2`$.
Together with the row-3 identity these imply
~~~math
D\ge Q_3(W,V)+hZ^2,\qquad Q_3=Q_0+h(g_3L_3(V)-a_0).
~~~
Completing the $`V`$ square in $`Q_3`$ gives minimum $`\rho_3`$.
The replay checks that its centers lie above $`147/200`$ in $`W`$
and $`33/50`$ in $`V`$ and that the corresponding edge margins
are positive. Hence $`D\le0`$ forces $`W>147/200`$ and
$`V>33/50`$.

The older beat has its own pinched plus radius $`r_{\rm o}`$.
Because its square produced $`(p,q)`$, we have
$`b_{\rm r}=(1-r_{\rm o}^2)/(1+r_{\rm o}^2)`$. If the older row
was 1 or 2, its rescaled disk gives
$`g_1p^2\le2b_{\rm r}(1+b_{\rm r})`$. If the older row was 3,
its ellipse gives $`g_3q^2\le2b_{\rm r}(1+b_{\rm r})`$.
Multiplying either inequality by $`(1+s)^2`$ shows that
$`2Z(1+s+Z)`$ is at least $`g_1u^2`$ or $`g_3(v/C)^2`$,
respectively. Both lower bounds at $`u=147/200`$ and
$`v=v_{\rm lo}(33/50)>0`$ exceed
$`2(113/2000)(1+21/200+113/2000)`$. Thus $`Z>113/2000`$
in either case. The replay checks
$`D\ge\rho_3+h(113/2000)^2>2/10^6`$, again contradicting $`D\le0`$.

This covers every matching nonempty word on the added interval.
Nonmatching words have $`|S|\le2`$. With the preceding certificates
the strict nonempty-word bound holds for all $`\eta\ge3743/20000`$.
The empty word gives $`S=14/5`$, and the triangle inequality extends
the ceiling to common pre-setting mixtures.

## Forced three-row suffix near the threshold

Take $`c_{\min}=16257/20000\le c\le C`$ with
$`C=203233/250000`$ for the structural interval
$`[46767/250000,3743/20000]`$. The argument also uses two smaller
comparison retentions within this interval. Use the caps $`E,T,T_3`$,
the comparison $`e_0,k_0`$, and $`\lambda,Q_0,M`$ from (3), evaluated
with the current $`C`$. A word with $`|S|\ge14/5`$ has a matching cross,
ends with row 1 or 2 and satisfies $`D\le0`$. The short-word and
penultimate side-row comparisons above remain strict at each of the
three retentions. Hence $`V>3/5`$, the penultimate row is 3 and there
is an older beat before it.

Set $`\zeta=ET_3,\ a_0=1+\zeta,\ L=\lambda/a_0`$ and
$`v_{\rm lo}(V)=a_0V-\zeta>0`$. The last-pinch formula and $`|d|\le t`$
give $`v\ge v_{\rm lo}(V)`$. Use the radial variables $`s,b_{\rm r},Z`$
from the penultimate row-3 argument. The row-3 identity and the
older beat's rescaled disk or ellipse give
~~~math
\begin{aligned}
2s(1+s)&\ge g_3v_{\rm lo}(V)^2+Z^2,\\
2Z(1+s+Z)&\ge
\begin{cases}
g_1W^2 & \text{older row 1 or 2},\\
g_3(v_{\rm lo}(V)/C)^2 & \text{older row 3},
\end{cases}
\end{aligned}
~~~
where $`g_1=k_0^{-2}-1`$ and $`g_3=C^{-2}-1`$. In the older-beat
constraints we used $`u\ge W`$ and $`v/c\ge v_{\rm lo}(V)/C`$.
The last-pinch disk bound in (3) gives $`D\ge Q_0+Ls^2+M`$.

Use the multipliers $`h=53/10000`$ and $`m=3/12500`$ for these two
radial inequalities. After extracting their $`W,V`$ terms, the
quadratic in $`s,Z`$ is
~~~math
H s^2-2m sZ+I_0 Z^2-2h s-2m Z,\qquad
H=L-2h,\quad I_0=h-2m .
~~~
The replay verifies $`H>0`$ and $`\Delta=HI_0-m^2>0`$, so the
unconstrained minimum is $`-R`$ with
~~~math
R=\frac{I_0h^2+2hm^2+Hm^2}{\Delta}.
~~~
Thus $`D\ge Q_0+\alpha_0W^2+\beta_0v_{\rm lo}(V)^2-R+M`$,
with $`(\alpha_0,\beta_0)=(mg_1,hg_3)`$ for an older side row
and $`(0,g_3(h+m/C^2))`$ for an older row 3. Completing the $`W,V`$
squares gives weights $`A'=A_C+\alpha_0,\ B'=B_C+\beta_0a_0^2`$
and centers $`W'=A_CW_C/A',\ V'=(B_CV_C+\beta_0a_0\zeta)/B'`$.
The minimum is
~~~math
\mu=\rho_C+A_CW_C^2+B_CV_C^2+\beta_0\zeta^2-A'(W')^2-B'(V')^2-R .
~~~
For an older row 3, $`\mu>0`$ excludes that case. For an older side
row the centers and positive edge margins force
$`W>W_f=147/200`$ and $`V_f=33/50<V<V_c=67/100`$ whenever
$`D\le0`$. Put $`v_f=v_{\rm lo}(V_f)`$. The replay checks
~~~math
\begin{aligned}
\rho_C+Ls_c^2&>0,& g_3v_f^2&>2s_f(1+s_f),\\
Z_c^2&>2s_c(1+s_c)-g_3v_f^2,&
g_1(W_f/(1+s_c))^2&>2b_f(1+b_f),
\end{aligned}
~~~
where $`s_f=1/10,\ s_c=53/500,\ Z_c=11/100,\ b_f=1/20`$.
These imply $`s_f<s<s_c,\ Z<Z_c,\ b_{\rm r}>b_f`$. The second
plus coordinate at the older pinch was
$`y=q/(1+b_{\rm r})=v/[c(1+s+Z)]`$. The replay checks
$`v_f/[C(1+s_c+Z_c)]>y_f=2/3`$, so $`y>y_f`$.

Orient the older minus block toward its own retained row. For input
$`(t_{\rm in},d_{\rm in})`$ the pinched block is
$`J_{\rm o}=e+\ell_{\rm o}t_{\rm in}`$ and
$`K_{\rm o}=ey+\ell_{\rm o}d_{\rm in}`$, where
$`\ell_{\rm o}=(1-e^2)/(1+et_{\rm in})`$. By (1),
$`J_{\rm o}^2+K_{\rm o}^2\ge e^2(1+y^2)`$. Also $`J_{\rm o}>0`$,
so $`d_{\rm in}\ge-t_{\rm in}`$ gives
~~~math
J_{\rm o}K_{\rm o}\ge e^2y-e\ell_{\rm o}(1-y)t_{\rm in}
-(\ell_{\rm o}t_{\rm in})^2
>e_0^2y_f-E(1-y_f)T-T^2.
~~~
The older square divides the ratios by $`2/(1+b_{\rm r})`$. Its
output trace ratio $`\tau`$ and signed coordinate $`\delta`$ exceed the
strictly positive floors
~~~math
\tau_f=(1+b_f)e_0^2(1+y_f^2)/2,\qquad
\delta_f=(1+b_f)(e_0^2y_f-E(1-y_f)T-T^2).
~~~
After the row-3 square, $`t=(1+s)(\tau^2+c^2\delta^2)/2`$ and the
magnitude of the signed coordinate is $`|d|=(1+s)c\tau\delta`$.
Define
~~~math
t_*=(1+s_f)(\tau_f^2+c_{\min}^2\delta_f^2)/2,\qquad
d_*=(1+s_f)c_{\min}\tau_f\delta_f,\qquad
\gamma=2e_0(1-E^2)/a_0 .
~~~
Then $`t>t_*`$ and $`|d|>d_*`$. If the last row repeats the older one,
its orientation gives $`d>0`$. Using $`2e\ell\ge\gamma`$ in $`M`$ gives
$`D\ge\mu+\gamma(t_*+V_fd_*)>476292/10^{12}`$ at the structural
comparison $`C=203233/250000`$. The older and final rows must therefore
be opposite, giving suffix `132` or `231`. In the state entering the
last pinch, just after the row-3 square, the replay verifies
~~~math
t>51667097/10^{12},\qquad d<-47620758/10^{12}
~~~
in the orientation of the final retained row.

A matching cross with mixed signs has
$`|S|\le2`$. Opposite signs on its two $`x`$ terms cancel them.
For equal $`x`$ signs, factor out their common sign. Reversing
both $`a,b`$ terms gives $`|2x-a-b|\le\max(2x,a+b)\le2`$, and
reversing one gives at most $`2x+|a-b|\le(1+z)+(1-z)=2`$ by the
PSD blocks. Thus reaching $`14/5`$ in magnitude requires a signed Bell
endpoint $`\Gamma^{\mathsf T}B\Gamma=\pm B`$ for $`B=F+D+A+N`$.

## Revised uniform ceiling

Now use $`C=10161/12500`$ for $`\eta\ge2339/12500`$ up to the
landed ceiling. The preceding argument forces opposite orientations,
so the incoming $`d=-(1+s)c\tau\delta`$. Complete the signed square
~~~math
t+Vd=\frac{1+s}{2}\big((c\delta-V\tau)^2+(1-V^2)\tau^2\big).
~~~
It follows that $`M\ge\gamma(1-V_c^2)(1+s_f)\tau_f^2/2`$.
The exact squared-norm identity for the last-pinch disk average,
with $`P=1/(1+et)`$, gives
~~~math
1-W^2-V^2 \ge
P s^2+P(1-P)\big(u^2+(v-d/t)^2\big).
~~~
Here the second disk vector $`(0,d/t)`$ has norm at most one. The
first term supplies the earlier radial contribution because $`P\ge1/a_0`$.
In the second term $`P(1-P)\ge e_0t_*/a_0^2`$, while $`u>W_f`$ and
$`v-d/t>v_f+d_*/T_3`$. Combining the distinct contributions gives
~~~math
D\ge
\mu+\gamma(1-V_c^2)(1+s_f)\tau_f^2/2+
\lambda\frac{e_0t_*}{a_0^2}\left(W_f^2+(v_f+d_*/T_3)^2\right).
~~~
The right side exceeds $`174788/10^{12}`$ at $`C=10161/12500`$.
At the larger comparison retention $`C=2032201/2500000`$ all the
same prerequisites hold, and the right side exceeds $`80448/10^{12}`$.
Each test is uniform for $`c_{\min}\le c\le C`$. The latter comparison
therefore extends the strict nonempty-word ceiling down to
$`\eta=467799/2500000`$. The #3750 certificate covers all strengths
from $`3743/20000`$ through $`1`$. The empty word attains $`S=14/5`$.
By the triangle inequality any common pre-setting mixture with positive
mass on nonempty words has $`|S|<14/5`$.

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

## The unique crossing of the six-beat word

In chronological order use $`(H,H,H,H,G,G^{-1})`$. The address of
$`G`$ swaps the two quaternion labels of $`H`$. The native address
of $`G^{-1}`$ is $`((1-i-j-k)/2,\,(1-i+j-k)/2)`$. The replay checks
$`H^2=I`$ and $`G^{-1}G=I`$ from the addressed matrices, so the word
ends in the laboratory frame.

For $`0\le\eta<1`$, write $`T=\eta/(1-\eta)`$. Multiplying the
pinch by $`1+T`$ gives weights $`1+T`$ on the retained row and the
identity, and weight $`1`$ on the other axes. The successive retained
rows in the co-moving frame are $`(2,1,2,1,3,1)`$. Use
unnormalized coordinates $`(k,x,a,b,z)`$ for
$`kI+x(A+D)+aF+bN+zQ`$ and start at $`(5,4,3,3,5)`$ for
$`2ww^{\mathsf T}`$. The pinch multiplies $`k`$ and the retained
coordinates ($`a`$, $`b`$ or $`(x,z)`$ for rows 1, 2 or 3). For
the weighted tuple $`(K,X,A_0,B_0,Z_0)`$ the square gives
~~~math
\bigl(
K^2+2X^2+A_0^2+B_0^2+Z_0^2,\;
2X(K+Z_0),\;
2(KA_0+B_0Z_0),\;
2(KB_0+A_0Z_0),\;
2(KZ_0+X^2+A_0B_0)
\bigr).
~~~
The identity endpoint gives $`S=(2x+a+b)/k\ge0`$ and
$`S-14/5=P(T)/(5k)`$ for $`P(T)=5(2x+a+b)-14k`$. The recurrence
keeps $`k>0`$ for $`T\ge0`$. The replay checks $`k`$ and
$`2x+a+b`$ against the native matrix kernel, after accounting for
their common positive scale. Both pairs of polynomials have
degree at most $`126`$ because each beat sends a degree bound
$`d`$ to $`2(d+1)`$. Equality at the 127 distinct nodes
$`T=0,1,\ldots,126`$ verifies the polynomial identities.

The degree-126 polynomial $`P`$ has zero constant coefficient,
positive coefficients at degrees 1 through 10 and negative
coefficients at degrees 11 through 126. Its positive content is
$`2^{33}`$. The SHA-256 of its primitive ascending coefficients,
including the initial zero, as comma-separated ASCII with no
spaces or final newline, is
`f7bfc10cd7f398e38307082994fb6c133c5301bc644f2c3cef18fe3c5d2b7a1b`.
The excess has these exact open bounds.

| Strength $`\eta`$ | Interval for $`10^{16}(S-14/5)`$ |
| --- | --- |
| $`185294383139/10^{12}`$ | $`(559,560)`$ |
| $`185294383140/10^{12}`$ | $`(-3487,-3486)`$ |

Descartes' rule gives at most one positive root counted with
multiplicity, and the opposite endpoint signs give one simple
root. The map $`T=\eta/(1-\eta)`$ is strictly increasing on
$`[0,1)`$. The low-order positive coefficients and the negative
leading coefficient give strict excess exactly for $`0<\eta<\eta_6`$.
At $`\eta=0`$ the word gives $`S=14/5`$. At $`\eta=1`$ the native
kernel gives $`S=0`$ with positive trace. This word yields
$`\eta_{\sup}\ge\eta_6`$ by approaching its root from below.

At $`\eta=37/200`$, apply the same matrix recurrence with the doubled
matrix of each gate and integer pinch weights $`200`$ on the diagonal
and $`163`$ off the diagonal. These weights multiply the true pinch by
a common positive factor, which cancels in the score. The fixed
terminal score satisfies
~~~math
\frac{118836248}{10^{12}}<S-\frac{14}{5}<\frac{118836249}{10^{12}}.
~~~
The trace denominator stays positive by the same argument as for
$`H^3`$, since every addressed gate is invertible.

## A seventeen-beat native witness

Index the eight quaternion labels from 0 through 7 by the lexicographic
order of the $`(i,j,k)`$ signs, with $`-1`$ before $`1`$ and scalar
part $`1/2`$. In chronological order the address pairs are
~~~text
(0,1) (0,0) (0,0) (0,0) (1,0)
(0,0) (0,0) (0,0) (0,0) (0,0) (0,0) (0,0) (0,0)
(1,1) (1,1) (1,3) (3,1)
~~~
The replay composes the native matrices and checks the unique
diagonal Pauli row at each prefix. The word retains row 3 four
times, row 1 eleven times, then rows 3 and 2. Its final frame
$`\Gamma`$ has doubled matrix
~~~math
2\Gamma=\begin{pmatrix}
-1&-1& 1& 1\\
-1&-1&-1&-1\\
 1&-1&-1& 1\\
 1&-1& 1&-1
\end{pmatrix}.
~~~
Conjugation by $`\Gamma`$ fixes the signed Bell operator
$`F+D+A+N`$. Thus the actual signed score is $`2x+a+b`$ in the
normalized co-moving coordinates.

At $`\eta=46767/250000`$, start with the exact tuple
$`(x,a,b,z)=(4/5,3/5,3/5,1)`$. The replay stores lower and upper
endpoints as integers in units of $`10^{-30}`$. At each beat, set
$`k=1`$, apply the retained-row pinch to this tuple, and use the
square polynomials from the six-beat section. All coefficients of
those polynomials are nonnegative, so the two input endpoints
bound each square coordinate and the positive square scalar.
Dividing the lower coordinates by the upper scalar and the upper
coordinates by the lower scalar, then applying integer floor and
ceiling at scale $`10^{30}`$, encloses the normalized result at
every beat. The final excess is enclosed by the closed interval
~~~math
\left[\frac{674946034950692230879133}{10^{30}},
      \frac{674946034950692298502273}{10^{30}}\right]
\subset
\left(\frac{674946}{10^{12}},\frac{674947}{10^{12}}\right).
~~~
The latter interval also results from the independent native matrix
evaluation at this strength.

For this fixed word, each pinching map depends continuously on
$`\eta`$ and each normalization divides by a positive trace.
The strict excess therefore persists at some strengths above
$`46767/250000`$. This gives the strict lower endpoint for
$`\eta_{\sup}`$. The rational endpoints differ by $`129/2500000`$,
so $`467799/2500000-\eta_{\sup}<129/2500000`$.
Continuity and the strict ceiling give at least one equality
strength for the same witness in the open bracket.

For excess strengths tending to $`\eta_{\sup}`$, pass to a subsequence
with one forced suffix. The PSD
payloads before the suffix range over a compact set. The strength
and payload limits therefore give a limiting prefix at
$`\eta_{\sup}`$ whose three-row continuation has arm sum at least
$`14/5`$. To obtain equality, increase the strength of each word
to its first crossing of $`14/5`$ in magnitude. These crossing
strengths also tend to $`\eta_{\sup}`$ since each is approached by
strict excesses of that word from below. This uses joint closure
in strength and payload. Finite attainment at $`\eta_{\sup}`$ and
the full numerically admissible prefix set remain open.

## Exact replay and scope

From the experiment repository root run both standard-library Python
replays.
~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-all-depth.py
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-threshold.py
~~~
The first checks the finite gate, Pauli and terminal premises. The
second checks both fixed-word polynomial identities and crossing
signs, the six-beat score at $`37/200`$, the relaxed crossing tests,
the rational margins of the history certificates, including all three
suffix comparisons, and the seventeen-beat native rows, endpoint and
outward score interval.
The transport, positivity and preceding-pinch arguments above extend
the bound to arbitrary finite words. Physical realization of the
normalized square, an endogenous choice of pinching strength, and
access to separated regional detectors remain open model questions.
