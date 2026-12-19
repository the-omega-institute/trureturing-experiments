# Strict upper bound of 14.32 for the complex five-mode Gram maximum

For a Hermitian PSD Gram on $`\mathbb C^5\otimes\mathbb C^5`$ with unit complex product cap, the sum of the top five eigenvalues is strictly below $`358/25`$. The new certificate excludes the closed spread interval $`[263/1000,397/1000]`$. R350, R353, and R351 give the adjoining intervals $`[0,263/1000]`$, $`[397/1000,1621/4000]`$, and $`[1621/4000,68/125]`$. The joined verifier reproduces their exact receipts byte for byte. [Lower-spread receipt](r350_low.exact.json) · [Closed seam receipt](r353_seam.exact.json) · [Upper-spread receipt](r351_upper.exact.json)

## Marked crossing and first-order Gram charge

Assume the top-five sum is at least $`358/25`$. Apply cap-preserving top-five truncation and fix a least-spread pencil. With $`a=3-\tau/5`$, $`A=17/125`$, and spread $`y`$, we have $`0\le y\le 4a\le4A`$. Every closed panel $`[\ell,b]`$ takes a mark $`u`$ with positive count reserves $`1-A-A/u`$ and $`1+A-A/u`$. The count and Chern argument gives a crossing at $`u`$ in the fixed pencil. Delete one occurrence of $`u`$, order the unmarked squares as $`r_1\ge r_2\ge r_3\ge f`$, and write

$$
s(y)=1-A-y,\quad R_0(y)=s(y)-u,\quad R=r_1+r_2+r_3+f-2=R_0(y)+z,\quad
\delta=2-r_1-r_2,\quad W=R-f.
$$

Then $`z\ge A-a\ge0`$ and $`r_3=W+\delta`$. Put $`B(y)=25((4A)^2-y^2)/24`$. Choose $`v>\sqrt{B(\ell)/6}`$ by directed rounding and set

$$
 k=\frac1{9(3+2v)},\qquad c=\frac{125k}{7},\qquad
 P=(2+k)u,\qquad J=2+k(1+2u),\qquad G=5ku.
$$

The Haar and reciprocal bounds at squared latitude $`1/6`$ give

$$
 F_0+k e_{4,0}+5kJ_1+25kJ_2+\tfrac56\Delta+c\sum_{i=1}^4 e_{4,i}\le B(y).
$$

Here $`\Delta\ge0`$ is the combined side spread increment, $`J_j`$ is the mean squared norm of the degree-$`j`$ fourth-minor coefficient in the perpendicular slice, and the $`e_{4,i}`$ are the fourth minors' squared masses along a perpendicular orthonormal basis. The relative phase separates degrees. Within degree four the four pure powers are orthogonal, each with squared moment $`1/35`$. [Fixed-pencil reduction and latitude identity](../full-spread.md) · [Four-slice comparison](#witness-and-secant-comparisons)

The marked cost gives $`R\le R_{\max}=B(\ell)/P`$. The two majorizers at $`R=2F_c`$ give a coarse cap $`f<F_c`$. If $`\delta\ge d_0=1/20`$, the list $`(1,1-d_0,R+d_0,0)`$ majorizes the unmarked squares. Its four-square defect is $`2d_0(1-R-d_0)`$, and the verifier excludes the case by the lower cost at $`R_0(y)`$, using $`P>2d_0`$. Thus $`r_3\le X=R_{\max}+d_0`$. The sorted list $`(1,1,R-f,f)`$ majorizes the unmarked squares throughout the coarse range, including $`R<2f`$. Its fourth minor is at most the actual fourth minor and its exact defect difference yields

$$
 F_0+k e_{4,0}\ge PR+Jf(R-f)+2\delta(1-r_3).
$$

Use the R353 seam principal-minor combination with $`p=u r_1r_2r_3`$. Its principal charge is at least $`4p \mathbb E|C_{55}|^2/(u+R+\delta)-2u\chi\sqrt{f\delta}`$, where $`\chi=X/(u+X)`$. This uses $`p/(u+R+\delta)\le u\chi`$, the entry bounds, and the polynomial identity at $`f=0`$. With $`H`$ the expected bottom row-plus-column mass, the off-diagonal weights and principal charge give

$$
 J_1\ge p[H+(\beta-1)(H-1)_+]-2u\chi\sqrt{f\delta},\qquad
 \beta=1/\max(u,R+\delta)\ge1.
$$

Apply $`p\ge uW`$ in the nonnegative bracket and $`H\ge1+(s(y)-f)/2-\Delta/(5y)`$. For $`q=\max(u,R)`$ use $`\beta\ge1/q-\delta/q^2`$ and slope at most $`1/R`$ in $`H`$. With $`r=R_0(b)`$ the total loss in $`5kJ_1`$ is at most $`G s(\ell)\delta/(2r)+G\Delta/(5\ell)+2G\chi\sqrt{f\delta}`$. Apply Young with $`\epsilon=3/4`$. The remaining top-pair credit is $`C_\delta=2(1-X)-\epsilon-Gs(\ell)/(2r)>0`$. The verifier absorbs the side debit $`G\Delta/(5\ell)`$ in $`5\Delta/6`$.

The marked and first-order lower bound, after absorbing that debit, is

$$
 C_0(y)+Kz+f[L(r+z)-E-J'f]+C_\delta\delta.
$$

For $`R\ge u`$, expand $`G(R-f)(1+(s(y)-f)/(2R))`$ and retain its positive $`f^2`$ term. This gives $`K=P+G`$, $`C_0=KR_0+Gs(y)/2`$, $`L=J`$, $`J'=J-G/(2\max(u,R_{\max}))`$, and $`E=G(3/2+s(\ell)/(2\max(u,r)))+G^2\chi^2/\epsilon`$. For $`R\le u`$, substitute $`s(b)`$ in the analogous expression with denominator $`2u`$. This gives $`K=P+G(1+s(b)/(2u))`$, $`C_0=KR_0`$, $`L=J'=J-G/(2u)`$, and $`E=G(1+s(b)/(2u))+G^2\chi^2/\epsilon`$.

## Witness and secant comparisons

For either closed branch put $`\sigma=\max(B-C_0)+1/100000`$ on the panel. The concave packing $`p_0(f)=f(Lr-E-J'f)`$ is nonnegative on $`[0,F_c]`$ by its endpoints. A crossing within the target excess has $`z\le\sigma/K<\ell/5`$. The R351 perpendicular trace, forbidden-band, and high-square guards then supply two orthogonal Chern witnesses with erased squared norm at least $`\min(u,R-f)`$. Complete them to an orthonormal perpendicular basis. On a cell $`[z_l,z_h]\times[f_l,f_h]`$ set

$$
 \rho=\lfloor10000\min(u,r+z_l-f_h)\rfloor/10000,\qquad
 D=\lfloor100000(0.501+0.117\rho)\rho\rfloor/100000-0.00030.
$$

For every floor retained by a terminal witness comparison, the two-harmonic replay proves deficit above $`D`$ for both witnesses. The witness directions satisfy $`e_{4,i}\ge(1-D)[T_i-3+D]_+`$, and the other two satisfy $`e_{4,i}\ge[T_i-3]_+`$ by the cube test. Since $`\sum_i T_i=12+A-5a+y-z`$, this yields the four-slice lower bound $`(1-D)[-4A+y-z+2D]_+`$. The signed pair alone also yields $`(1-D)[-2A+(y-z)/2+2D-\sqrt{(5/4)z(2y-z)}]_+`$. [Guarded phase and signed trace proof](../full-spread.md#determinant-bound-for-general-witness-compressions)

The packing secant gives $`p_0(f_l)+Lf_l z+\lambda(f-f_l)`$, where $`\lambda=L(r+z_l)-E-J'(f_l+f_h)`$. Use $`\min(0,\lambda)(f_h-f_l)`$ and retain $`C_\delta[2f_l-R_0(\ell)-z_h]_+`$ from $`r_3\ge f`$. This leaves an affine lower bound on the marked part as a function of $`z`$. Clip to where that part alone has excess at most $`1/100000`$. The four-slice comparison checks both closed affine faces. The signed pair comparison checks the affine sign and then its exact squared difference against the radical square with $`b`$ in place of $`y`$.

When needed retain the R353 quadratic cofactor floor. With $`W_l=r+z_l-f_h`$, $`W_h=\min(R_{\max},R_0(\ell)+z_h)-f_l`$, $`x=2-A-b-f_h`$, $`p_l=uW_l`$, $`\mu=3+b`$, $`L_M=5+13b/4+2f_h`$, and $`g=3(2+u+W_h+\sqrt{2(u+W_h+d_0)})/160`$, it is

$$
 S=p_l(x^2+(x-1)^2)/20,\qquad
 j_2=(\sqrt S-\sqrt{g f_h L_M(L_M+\mu)})_+^2 .
$$

The signal argument loses at most $`p_l(4x-2)\Delta/(50\ell)`$, and the residual amplitude increases by at most $`(6/5)\sqrt{g f_h}\Delta/\ell`$. For the latter use the trace increment $`4\Delta/(5\ell)`$ and the derivative bound $`3/2`$ for $`\sqrt{L_M(L_M+\mu)}`$. The positive-part square is 1-Lipschitz in the signal argument and $`2\sqrt S`$-Lipschitz in the residual amplitude at fixed $`S`$. The verifier directs all roots and checks that the combined degree-one and degree-two debits fit within $`5\Delta/6`$. [Quadratic cofactor inequality](#quadratic-cofactor-inequality)

## Quadratic cofactor inequality

At a marked crossing write $`P(w_0)=D_4\oplus\sqrt f`$, with $`D_4>0`$ diagonal having squared entries $`r_1,r_2,u,r_3`$ and $`f`$ a smallest square. Write $`P(v)`$ in blocks $`M,U,V,Z`$, with $`Z=C_{55}`$. Take any complex three-plane $`K\subset w_0^\perp\cap\ker Z`$. This covers $`Z\equiv0`$. If $`D_t=D_4+tM`$ then $`\det(P(w_0)+tP(v))=\sqrt f\det D_t-t^2V\operatorname{adj}(D_t)U`$ on $`K`$. Differentiating in the entries of $`D_t`$ shows that the sixteen indicated quadratic cofactors are the sum of $`\sqrt f[t^2]\operatorname{adj}D_t`$ and a term with squared norm at least $`p\|U\|^2\|V\|^2`$, $`p=\det(D_4)^2`$. Up to transposition, this term is $`\det D_4 D_4^{-1/2}(ab-(ba)I_4)D_4^{-1/2}`$ with $`a=D_4^{-1/2}U`$, $`b=VD_4^{-1/2}`$. The middle norm squared is $`\|a\|^2\|b\|^2+2|ba|^2`$, and $`D_4\preceq I`$. These polynomial identities cover $`f=0`$ and repeated squares.

For a homogeneous holomorphic quadratic, the Haar norm is $`2/[d(d+1)]`$ times the symmetric tensor norm squared. Restriction from $`d=4`$ to $`3`$ gives the factor $`3/5`$ multiplying the restricted Haar norm squared. The $`U,V`$ Gram operators $`G_U,G_V`$ on $`K`$ are contractions of trace at least $`x_*=(2-a-\sqrt{y^2+4\Delta/5}-f)_+`$. Each full side trace at row or column 5 is bounded below by the side marginal, then excluding the mark costs $`f`$ and removing one perpendicular direction costs at most one. The minimum eigenvalue bound uses $`h_j,h_k\le h_i+\Delta`$. The restricted fourth moment is $`(\operatorname{tr}G_U\operatorname{tr}G_V+\operatorname{tr}(G_UG_V))/12`$. For $`1\le x_*\le2`$ the minimum overlap is $`(x_*-1)^2`$. Scale traces down to $`x_*`$, minimize linearly at eigenvalue lists $`(1,x_*-1,0)`$, and pair these in reverse order. For $`x_*\le1`$ disjoint support gives zero. This yields a signal squared of at least $`p[x_*^2+(x_*-1)_+^2]/20`$ after restriction.

The linear incidence map taking $`\wedge^2 M`$ to the quadratic third-minor coefficients has disjoint off-diagonal row supports, of squared norm at most $`T=\sum_i d_i^2`$ with $`d_i=(D_4)_{ii}`$. The diagonal row Gram is $`T I+dd^{\mathsf T}-2\operatorname{diag}(d_i^2)`$. Its largest eigenvalue is $`T+\xi`$ for $`\sum_i d_i^2/(\xi+2d_i^2)=1`$. Cap the first two squares by one and apply concavity in the last two squares to get $`\xi\le \sqrt{2(u+r_3)}`$. Also $`\|\wedge^2M\|_F^2\le(3/8)\|M\|_F^4`$. The restricted Haar average of $`\|M\|_F^4`$ equals $`(L^2+\operatorname{tr}G_M^2)/12\le L(L+\mu)/12`$, where $`L=\operatorname{tr}G_M`$ and $`\mu\ge\|G_M\|`$. The squared residual after restriction is at most $`3f(T+\sqrt{2(u+r_3)})L(L+\mu)/160`$. The positive part of signal amplitude minus residual amplitude, squared, is the reverse triangle bound and assumes no correlation sign.

For a closed cell, use $`p_\ell=uW_\ell>0`$, $`W_\ell\le R-f\le W_h`$, $`\delta\le d_0`$, $`x=2-A-b-f_h\in(1,2)`$, $`\mu=3+b`$, $`L_0=5+13b/4+2f_h`$, and $`g=3(2+u+W_h+\sqrt{2(u+W_h+d_0)})/160`$ with $`y\in[\ell,b]`$, $`\ell>0`$. Here $`p\ge u(R-f)`$ follows from $`r_1r_2\ge1-\delta`$, $`r_3=R-f+\delta`$, $`r_3\le1`$. The centered rank-three projector contributes at most $`\sqrt{3/2} y`$ to the restricted full trace, so $`L\le3(3-a)+\sqrt{3/2} y-2x_*\le L_0+4\Delta/(5\ell)`$. Use $`x_*\ge(x-2\Delta/(5\ell))_+`$. Convexity with slope $`4x-2`$ bounds the loss from $`S_0=p_\ell[x^2+(x-1)^2]/20`$ by $`p_\ell(4x-2)\Delta/(50\ell)`$. The residual amplitude increases by at most $`(6/5)\sqrt{g f_h}\Delta/\ell`$ by the derivative of $`\sqrt{L(L+\mu)}`$ on $`L\ge L_0>\mu`$. The positive-part square is 1-Lipschitz in the nonnegative signal argument and $`2\sqrt{S_0}`$-Lipschitz in the residual amplitude at fixed $`S_0`$. This gives the two terms of the cofactor debit in R354. The original verifier checks the combined degree-one and degree-two debit against $`5\Delta/6`$ on every cell where it charges the directed positive-part cofactor floor.

## Replay and closed joins

Run the exact replay with standard-library Python from the candidate directory.

~~~sh
python3 -IBS replay_1432.py
~~~

The new interval uses 134 closed panels and 4,435 terminal cells, including 705 signed quadratic comparisons. The smallest downward affine and signed squared reserves are $`119129/10^{12}`$ and $`256176/10^{12}`$, respectively. The 502 erased-floor phase checks use 37,403 tiles with directed ceiling $`-313256/10^{12}`$. The replay checks both children of each closed split and reproduces the three inherited receipts using the guarded determinant checker. The join covers $`[0,68/125]`$, including vanishing bottom squares and repeated squares. The feasible Gram set is compact by the coordinate-product trace bound $`\operatorname{tr}G\le25`$. Its continuous top-five sum attains a maximum, so the exclusion of $`\tau\ge358/25`$ gives the stated strict bound. [Verifier](replay_1432.py) · [Schedule](schedule.txt) · [Exact receipt](trial-1432.exact.json)
