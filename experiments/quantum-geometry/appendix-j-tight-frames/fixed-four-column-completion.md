# Completing four fixed columns

Supports Appendix J.3.2, proof of `prop-seven-slot-genus-four-completion`: the local test for the correlation curve, the three examples with squared lengths $204$, $396$ and $7884$, and the counterexample to the Hasse principle with its Brauer–Manin obstruction.

## Setting

Fix $n>0$ and $q=\operatorname{diag}(1,7,7)/n$. Four rational $q$-unit columns $v_1,\dots,v_4$ leave the operator $T=\frac73I-\sum_iv_iv_i^{\mathsf T}q$, and $D=Tq^{-1}=\frac73q^{-1}-\sum_iv_iv_i^{\mathsf T}$. Put $S=\frac12\operatorname{tr}(T-I)^2$ and $C=\frac12\det(T-I)$. Three completing unit columns $X$ have Gram matrix $B=X^{\mathsf T}qX$ with unit diagonal and off-diagonal entries $x,y,z$, and $TX=XB$ gives
$$x^2+y^2+z^2=S,\qquad xyz=C.$$
Write $X_{S,C}$ for this affine curve. The book proves that it is smooth of genus four when $C\ne0$ and $S^3\ne27C^2$, that its Jacobian is isogenous to $E_0\times E_1^3$, and that a correlation triple completes to columns exactly when a square root exists in the cubic algebra $\mathbb Q[B]$. For a correlation triple, the three points
$$P_x=\Bigl(-\frac{2C}x,\ -\frac{2C(y-z)}x\Bigr),\quad P_y,\quad P_z$$
(cyclic permutations) lie on $E_1:\ Y^2=X^3+SX^2-4C^2$, a Weierstrass model of the curve $E_1$ of the book. Substituting $xyz=C$ shows $(y-z)^2x=Sx-x^3-2C$, which is the curve equation at $X=-2C/x$.

## 1. Local points of the correlation curve

**Proposition 1.** Let $C\ne0$ and $S^3\ne27C^2$.

1. $X_{S,C}(\mathbb R)\ne\varnothing$ if and only if $S>0$ and $S^3>27C^2$.
2. If $p\equiv1\pmod4$, then $X_{S,C}(\mathbb Q_p)\ne\varnothing$.
3. At $p=2$ put $a=\lfloor v_2(S)/2\rfloor$, $U=S/2^{2a}$, $D=C/2^{3a}$ and $k=v_2(D)$. There are no points if $k<0$. For $k=1,2,3$ and $k\ge4$ the allowed classes of $U\bmod8$ are $\{6\}$, $\{1,2\}$, $\{2,5\}$, $\{1,2,5\}$. For $k=0$ the condition is that $U$ is odd and $v_2(U^3-27D^2)$ is even and at least $6$.
4. Let $p\equiv3\pmod4$, $s=v_p(S)$, $t=v_p(C)$.
   * If $2t>3s$, then $s=2a$ must be even. With $U=S/p^{2a}$, $D=C/p^{3a}$, $k=v_p(D)>0$, there are points for $p\ge7$, and for $p=3$ exactly when $U\equiv2\pmod3$ or $k\ge2$.
   * If $2t\le3s$, then $3\mid t$ is necessary; put $U=S/p^{2t/3}$ and $D=C/p^{t}$, units. For $p\ge67$ there are always points. For $7\le p\le59$ there are points exactly when $x^2+y^2+z^2\equiv U$, $xyz\equiv D$ has a residue solution, except when $p=7$, $D\equiv\pm1$ and $U\equiv3,5,6\pmod7$; then the condition is $U/h^2\equiv3\pmod{49}$, where $h$ is the $7$-adic unit with $h^3=D$ and $3h^2\equiv U\pmod7$. For $p=3$ choose $c_0\in\{1,2,4\}$ with $D/c_0$ a $3$-adic cube, $h^3=D/c_0$ and $L=U/h^2$: the condition is $L\equiv2+c_0^2\pmod9$ for $c_0=2,4$ and $L\bmod81\in\{3,12,39,57,66\}$ for $c_0=1$.

So only $2$, the primes $3,7,11,19,23,31,43,47,59$ and the primes $p\equiv3\pmod4$ dividing a numerator or denominator of $S$ or $C$ need a test.

*Proof.* (1) If $(x,y,z)$ is real, $S>0$ and the arithmetic–geometric mean inequality gives $S^3\ge27C^2$, with equality excluded. Conversely $x=y>0$, $z=C/x^2$ makes $2x^2+C^2/x^4$ take every value above its minimum $3C^{2/3}$, which is less than $S$.

(2) The projective closure has the point $(1:\sqrt{-1}:0:0)$ at infinity, which is smooth and defined over $\mathbb Q_p$. Points of the curve near it in the $p$-adic topology are affine.

(3) Scale so that the smallest valuation of $x,y,z$ is $0$: a triple with one or three odd entries has an odd sum of squares, and a triple with two odd entries has a sum of valuation $1$, so the smallest valuation is $a$. The squares of the unit entries are $1\bmod8$, an entry of valuation $1$ has square $4\bmod8$, and higher valuations give $0\bmod8$. Listing the valuations $(0,e,k-e)$ gives the table. For sufficiency take these valuations and adjust the units so that the product is exactly $D$. Fix $y$ and replace a unit $x$ and a non-unit $z$ by $xt$, $z/t$. At $t=1$ the derivative of the sum of squares is $2(x^2-z^2)$, of valuation $1$, and the value is correct modulo $8$, so Hensel's lemma gives $t$. If $k=0$, all three entries are units. Cubing is a bijection on $\mathbb Z_2^\times$, so divide by $h$ with $h^3=D$. The squares become $A,B,(AB)^{-1}$ with $A,B\in1+8\mathbb Z_2$. Write $A=1+2^rb$, $B=1+2^rd$ with $r\ge3$ maximal. Then $(A+B+(AB)^{-1}-3)/2^{2r}\equiv b^2+bd+d^2\equiv1\pmod2$, so the sum minus $3$ has even valuation $2r\ge6$ (or the sum is $3$). Conversely, from $(b,d)\equiv(1,0)\pmod2$ a partial derivative is a unit and Hensel's lemma reaches any target $3+2^{2r}\cdot(\text{unit})$; the signs of the square roots can be chosen so that the product is $1$. Finally $v_2(U/h^2-3)=v_2(U^3-27D^2)$ for odd $U$ by the difference of cubes.

(4) Let $p\equiv3\pmod4$, so $-1$ is not a square modulo $p$ and $x^2+y^2\equiv0$ forces $x\equiv y\equiv0$. If the smallest valuation $m$ of $x,y,z$ is attained by one or two entries, the sum of squares has valuation exactly $2m$ and the product has valuation larger than $3m$; this is the case $2t>3s$, with $s=2m$. If it is attained by all three, then $t=3m$ and $s\ge2m$. In the first case scale to $m=0$. For $p\ge7$ the norm-one circle $x^2+y^2=U$ over $\mathbb F_p$ has $p+1$ points, at most four on the axes, so there is a residue point with $x,y\ne0$ and $z=0$. There the two gradients are independent, and the point lifts with $z$ of valuation $k$. For $p=3$: if $U\equiv2\pmod3$, two units work in the same way; if $U\equiv1\pmod3$, exactly one entry is a unit, so two entries lie in $3\mathbb Z_3$ and $k\ge2$. Conversely, for $k\ge2$ take $y=3$, $z=D/(3x)$ and lift $x$ from a unit residue.

In the second case divide by $p^{t/3}$, so all three entries are units with sum $U$ and product $D$. A residue point with $x^2,y^2,z^2$ not all equal is smooth and lifts. For $p\ge67$ and $U^3\not\equiv27D^2$, the reduction is a smooth complete intersection of genus four, so it has at least $p+1-8\sqrt p>0$ points by the Hasse–Weil bound. The points at infinity need $\sqrt{-1}$, so all of them are affine, and they are smooth. If $U^3\equiv27D^2$, rescale by $h=3D/U$ to $(U,D)=(3,1)$. Take $v^2+w^2=-2$ (there are $p+1$ solutions), put $u=(w^2-v^2)/4$, so $v^2=-1-2u$ and $w^2=-1+2u$. Then $u\ne0$, and $u=\pm1$ removes at most eight points. With $x=1/u$, $y-z=(x-1)v$ and $y+z=(x+1)w$ one checks $x^2+y^2+z^2=3$ and $xyz=1$. All three squares would be equal only if $x=\pm1$. So a smooth residue point exists.

For $7\le p\le59$ the program lists, for each unit product $D$, the classes of $U$ reached by residue points and whether a smooth residue point reaches them. Only $p=7$ has classes reached at singular points alone, namely $D\equiv\pm1$ and $U\in\{3,5,6\}$. There $x^2\equiv y^2\equiv z^2\equiv h^2$. After fixing signs and dividing by $h$, write $x=1+7b$, $y=1+7d$, $z=(xy)^{-1}$. The sum of squares minus $3$ is $49\cdot4(b^2+bd+d^2)$ modulo $343$. The binary form $b^2+bd+d^2$ is nondegenerate and split modulo $7$, so every residue, zero included, is taken at a smooth point. This gives the condition $U/h^2\equiv3\pmod{49}$.

For $p=3$ the unit cubes are $\pm1\bmod9$, so $c_0$ exists and is unique. Put $x'=x/h$ and so on, with product $c_0$ and sum $L$. The program enumerates $x,y\bmod243$ with $z=c_0/(xy)$. The classes reached are exactly the stated ones, and every reached class has a representative at which a partial derivative $2(x^2-z^2)/x$ or $2(y^2-z^2)/y$ has valuation at most $2$. Since $5>2\cdot2$, Hensel's lemma lifts each such representative. $\square$

## 2. Squared length 204

The columns $(1,-5,-2),(8,-4,2),(8,2,4),(13,1,2)$ have $q$-norm one for $n=204$, and
$$D=\begin{pmatrix}178&8&-72\\8&22&-12\\-72&-12&40\end{pmatrix},\qquad\det D=168^2.$$
The leading minors $178,3852,28224$ are positive and $\operatorname{tr}T=3$, so the columns complete over $\mathbb R$: write $D=RR^{\mathsf T}$ with a real $3\times3$ matrix $R$; the completions are $X=RO$ with $O$ orthogonal and $(RO)^{\mathsf T}q(RO)$ of unit diagonal, and such an $O$ exists by the Schur–Horn theorem because $R^{\mathsf T}qR$ is positive definite with trace $\operatorname{tr}T=3$. One finds $S=12067/102^2$, $C=171249/102^3$. With $(X,Y,Z)=102(x,y,z)$ the curve becomes $X^2+Y^2+Z^2=12067$, $XYZ=171249$. Over $\mathbb Q_3$ the three entries are integral (a negative smallest valuation would give a non-integral sum or product, as in Proposition 1). As $v_3(171249)=1$, two entries are units, and the sum of squares would be $2\bmod3$, but $12067\equiv1\pmod3$. So these four columns have no rational completion, although $204=4\cdot51$ satisfies the local conditions of the whole seven-slot shell.

## 3. Squared length 396

Take $n=396$ and the columns $(5,7,2),(9,-3,-6),(9,-3,6),(12,0,6)$. Then
$$D=\begin{pmatrix}593&19&-82\\19&65&-14\\-82&-14&20\end{pmatrix}=RR^{\mathsf T},\qquad R=\begin{pmatrix}-22&-10&3\\0&-4&-7\\4&0&2\end{pmatrix},$$
with leading minors $593,38184,504^2$, and $S=1571/2178$, $C=-625/15972$. Multiplying the correlations by $-66$ gives the curve with $(S,C)=(3142,11250)$; $3142=2\cdot1571$ and $11250=2\cdot3^2\cdot5^4$.

*Local points of the correlation curve.* At $2$, $k=1$ and $3142\equiv6\pmod8$. At $3$, $3142\equiv1\pmod3$ and $k=2$. At $7$, $(3,3,4)$ is a residue solution, all three squares are equal to $2$, $v_7(3142^3-27\cdot11250^2)=2$, and $3142/h^2\equiv3\pmod{49}$. At $1571$ the product is a unit and the sum is divisible by $p$, the case $p\ge67$. The prime $5$ splits. At $11,19,23,31,43,47,59$ the residue points $(1,5,6),(2,4,5),(6,9,9),(1,1,28),(5,15,21),(5,12,23),(6,7,15)$ are smooth. Proposition 1 covers every other place.

*No rational correlation triple.* For $(s,c)=(3142,11250)$ take
$$E_1:\ y^2=x^3+sx^2-4c^2,\qquad E_0:\ y^2=x^3+s^2x^2+8sc^2x+16c^4.$$
A rational triple gives a point of $E_1$ with abscissa $-2c/X$ and a point of $E_0$ with abscissa $-4c^2/X^2$. With PARI/GP 2.15 (`ellrank`, `elltors`), $E_1$ has rank bounds $[0,0]$ and trivial torsion, and $E_0$ has rank bounds $[0,0]$ and torsion of order $3$ generated by $(0,506250000)$. The $2$-descent of `ellrank` runs in the cubic field of the $2$-torsion; for both curves the class group and units of that field were certified with `bnfcertify`, so the result does not depend on the generalized Riemann hypothesis. Neither curve has an affine image point, since $E_1(\mathbb Q)=\{O\}$ and the torsion points of $E_0$ have abscissa $0\ne-4c^2/X^2$.

```gp
s=3142;c=11250;E=ellinit([0,s,0,0,-4*c^2]);F=ellinit([0,s^2,0,8*s*c^2,16*c^4]);
print([ellrank(E),elltors(E),ellrank(F),elltors(F)]);
print([bnfcertify(bnfinit(polredabs(x^3+s*x^2-4*c^2),1)),bnfcertify(bnfinit(polredabs(x^3+s^2*x^2+8*s*c^2*x+16*c^4),1))]);
```

*The columns do not complete at $3$.* A completion is $X=RO$ with $O^{\mathsf T}O=I$ and $O^{\mathsf T}NO$ of zero diagonal, where $N=66(R^{\mathsf T}qR-I)=M/3$,
$$M=\begin{pmatrix}100&110&-5\\110&-92&83\\-5&83&-8\end{pmatrix},\qquad\det(z-N)=z^3-3142z+22500.$$
Over $\mathbb Q_3$ the off-diagonal entries of the target matrix would have sum of squares $3142$ and product $-11250$. As above exactly one of them is a unit, so the target matrix modulo $3$ has a single nonzero symmetric pair of entries. The polynomial has three distinct roots modulo $3$; the root $\lambda\equiv0\pmod3$ satisfies $\lambda\equiv0\pmod9$, and in the target matrix its eigenline has a primitive generator reducing to the unused coordinate axis, so its squared length is a $3$-adic unit. For $N$, the cross product of the first two columns of $M-3\lambda$ divided by three is
$$(2890-5\lambda,\ -2950+83\lambda,\ -7100-8\lambda+3\lambda^2),$$
which is $(1,2,1)$ modulo $9$ with squared length $6\bmod9$. So every nonzero vector of this eigenline has squared length of odd valuation, and no orthogonal $O$ can carry one eigenline to the other.

*Completions at $2$ and $7$.* At $7$, the reflection $O_0=I-2vv^{\mathsf T}/45$ with $v=(4,2,5)$ sends the first row of $R$ to $(2,2,-2)$ modulo $7$. Modulo $7$ only this row contributes to $R^{\mathsf T}\operatorname{diag}(1,7,7)R$, so $O_0^{\mathsf T}(R^{\mathsf T}\operatorname{diag}(1,7,7)R-396I)O_0$ has zero diagonal and unit off-diagonal entries. A rotation in the plane $(i,j)$ moves the diagonal of a zero-diagonal symmetric matrix $A$ by $2A_{ij}(e_j-e_i)$ to first order, so two nonzero off-diagonal entries make the diagonal map from the orthogonal group submersive onto the trace-zero plane. Hensel's lemma gives an exact $7$-adic $O$. At $2$, put $B=2J-3I$, with $J$ the all-ones matrix, so $B/3$ is orthogonal, and
$$B^{\mathsf T}KB=\begin{pmatrix}-112&1316&-382\\1316&-1072&2450\\-382&2450&1184\end{pmatrix},\qquad K=R^{\mathsf T}\operatorname{diag}(1,7,7)R-396I.$$
Multiply on the right by rotations in the planes $(1,3)$ and $(2,3)$ with $\tan$ of the half angles equal to $s$ and $t$, and clear the denominators $(1+s^2)(1+t^2)$. The first two diagonal entries divided by $8$ are polynomials $F_1,F_2$ with integral coefficients, $F(0,0)=(-14,-134)$ and Jacobian $\operatorname{diag}(-191,1225)$ at the origin. Hensel's lemma gives $s,t\in2\mathbb Z_2$, the denominators are units, and the third diagonal entry vanishes because $\operatorname{tr}K=0$.

## 4. Squared length 7884

Take $n=7884$ and the columns $(4,32,10),(24,-12,30),(25,14,29),(88,2,-4)$. Then $D=RR^{\mathsf T}$ and
$$R=\begin{pmatrix}73&59&25\\-22&10&26\\-11&5&-25\end{pmatrix},\qquad K=3942(R^{\mathsf T}qR-I)=\begin{pmatrix}840&1191&-127\\1191&-1764&1210\\-127&1210&924\end{pmatrix}.$$
The completions are $X=RO$ with $O$ orthogonal and $O^{\mathsf T}KO$ of zero diagonal; changing the sign of one column fixes either orientation. The characteristic polynomial of $K$ is $t^3-St+2C$ with $S=5234246$, $C=2123628534$, and the off-diagonal entries of a zero-diagonal conjugate, after one common sign change, satisfy $x^2+y^2+z^2=S$, $xyz=C$.

*Every place.* Over $\mathbb R$ take a unit vector of Rayleigh quotient zero between the extreme eigenvectors, then two zero-diagonal directions in its orthogonal plane, which exist because the restricted form has trace zero. At $2$, $H=B^{\mathsf T}KB$ has diagonal $(2904,-5328,2424)$ and off-diagonal entries $13665,-6417,13218$. With rotations in the planes $(1,2)$ and $(1,3)$ as above, the first two diagonal entries divided by $4$ are integral polynomials that vanish modulo $2$ at the origin with odd Jacobian determinant, so Hensel's lemma applies. The primes dividing $2\det K\operatorname{disc}(\det(t-K))$ are $2,3,7,191,5189,617693,21277172986471$. For each odd prime $p<727$ and for $5189,617693,21277172986471$, the file [fixed-four-column-completion-certificates.txt](fixed-four-column-completion-certificates.txt) gives two orthogonal residue vectors $u,w$ (after a reflection with the listed normal for $p=5,13,29$). The program checks that $u,w,u\times w$ have nonzero square norms, that the quadratic form of $K$ vanishes on all three, and that at least two of the three off-diagonal entries are nonzero. Normalizing gives a residue orthogonal matrix with zero diagonal, which lifts as at $7$ above. For every other prime $p\ge727$ the oriented completion curve has good reduction of genus $13$; its reduction has at least $p+1-26\sqrt p>24$ points, at most $24$ of them lie over the six points at infinity of the correlation curve, and a smooth affine point lifts.

*No rational completion.* Suppose a rational correlation triple exists. At $79\equiv3\pmod4$, $S$ and $C$ are units, so $x,y,z$ are $79$-adic units and reduce to one of the $72$ ordered residue triples. $E_1:Y^2=X^3+SX^2-4C^2$ has good reduction at $79$, its cubic has the roots $1,62,73$ modulo $79$, and $\#E_1(\mathbb F_{79})=80$, so $E_1(\mathbb Q_{79})/2\cong E_1(\mathbb F_{79})/2\cong(\mathbb Z/2)^2$. The program computes the descent images $(X-r)$ modulo squares (with the derivative of the cubic when $X=r$) and finds that for every one of the $72$ triples the three points $P_x,P_y,P_z$ span the whole group. With PARI/GP 2.15, `ellrank` gives rank bounds $[1,1]$ with $s=0$ and `elltors` gives trivial torsion. By the relation $C=T+R+S$ in the documentation of `ellrank`, the $2$-Selmer group has dimension one. The class group and units of the cubic field $\mathbb Q[t]/(t^3-5234246t-4247257068)$ in which the descent runs were certified with `bnfcertify` (about six minutes). The image of $E_1(\mathbb Q)/2$ in $E_1(\mathbb Q_{79})/2$ is therefore at most one-dimensional, while the three points of a rational triple would span two dimensions. So $X_{S,C}(\mathbb Q)=\varnothing$, and the points at infinity need $\sqrt{-1}$.

```gp
s=5234246;c=2123628534;E=ellinit([0,s,0,0,-4*c^2]);print([ellrank(E),elltors(E)]);
print(bnfcertify(bnfinit(x^3-5234246*x-4247257068,1)));
```

*Brauer–Manin.* Let $G$ be the smooth projective correlation curve and pull back $[2]:E_1^3\to E_1^3$ along $(P_x,P_y,P_z):G\to E_1^3$. If a twist of this torsor had an adelic point, each of its three components would be a $2$-Selmer class of $E_1$, so the three local images at $79$ would lie in the same line, which the $72$ residue triples exclude. So no twist has adelic points, and Stoll's Theorem 7.1 (with Corollary 7.3 for curves) gives $G(\mathbb A_{\mathbb Q})^{\mathrm{Br}}=\varnothing$ ([Stoll, Finite descent obstructions and rational points on curves, Theorem 7.1](https://arxiv.org/abs/math/0606465)). The two oriented completion curves map to $G$, so by functoriality their Brauer–Manin sets are empty as well, while their adelic points come from the local completions above.

## Program

[fixed-four-column-completion.py](fixed-four-column-completion.py) uses only the Python standard library and reads the certificate file.

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/fixed-four-column-completion.py
```

It checks the residue tables of Proposition 1, the three examples (matrices, factorizations, residue points, eigenline, the two $2$-adic Hensel starts, the $7$-adic reflection), the $130$ odd-prime certificates, the count at $79$, and ends with `PASS 56 checks` in about a second. The two GP fragments above reproduce the descent results; they are not run by the program.

First posted as discussion comments on the book repository.
