# Rational tables of height at most 2000 on the fifteen leaf circles

Supports Appendix J.3.2, proof of `prop-seven-slot-leaf-family`, the statements: in the fixed coordinates of the fifteen circles there is no rational probability table with $H(t)\le2000$; in this range the only parameter other than the original anchors at which the three completing lines exist over every completion is $t=57/1762$ on the original circle $(4,3)$; with these four anchors the least number of irrational directed readings among the $64$ is exactly $20$, attained over a real quadratic field, so the least degree of a field of definition is two.

## Setting

The circles and their coordinates are those of [leaf_circles.py](leaf_circles.py). For the original circles $k=219$. For the reversed circles $(1,2),(3,4),(4,3)$ the base vector $e$ is the one returned by `qfsolve` in the discussion's program (PARI/GP 2.15.4 returns the same vectors), which fixes the coordinate $t$. For $t=a/b$ in lowest terms with $b>0$ put $H(t)=\max(|a|,b)$, and $H(\infty)=1$. On each circle there are $4\,866\,351$ finite parameters with $H(t)\le2000$, and with $t=\infty$ there are $15\cdot4\,866\,352=72\,995\,280$ labelled parameters.

Let $f$ be the primitive integral quartic of $z^2\det(DQ)$ and $F$ its binary form.

## 1. Rational readings give rational lines

Let $a_1,\dots,a_4$ be the anchors at a rational parameter and $G_{ij}$ their Gram matrix. Assume any three anchors are independent and the three mixed minors $G_{ac}G_{bd}-G_{ad}G_{bc}$ ($\{a,b,c,d\}=\{1,2,3,4\}$) are nonzero. If a line $\ell$ has rational squared readings with the four anchors, it is a rational line.

*Proof.* Take a $Q$-unit representative $\ell$; it is algebraic, as finitely many lines have given squared readings with three independent anchors. For $\sigma\in\operatorname{Gal}(\overline{\mathbb Q}/\mathbb Q)$, $\sigma\ell$ is a unit vector with $(\sigma\ell\cdot a_i)^2=(\ell\cdot a_i)^2$, so $\sigma\ell\cdot a_i=\epsilon_i\,\ell\cdot a_i$ with signs $\epsilon_i$. If the signs split the anchors three against one, $\sigma\ell\mp\ell$ is orthogonal to three independent anchors, so $\sigma\ell=\pm\ell$. If they split them two against two, $\{a,b\}$ against $\{c,d\}$, then $x=\sigma\ell-\ell$ is orthogonal to $a_a,a_b$ and $y=\sigma\ell+\ell$ to $a_c,a_d$, and $x\cdot y=|\sigma\ell|^2-|\ell|^2=0$. If $x,y\neq0$ they span the orthogonal complements of the planes $\langle a_a,a_b\rangle$ and $\langle a_c,a_d\rangle$, and these are orthogonal exactly when $\langle a_a\wedge a_b,a_c\wedge a_d\rangle=G_{ac}G_{bd}-G_{ad}G_{bc}$ vanishes, because the Hodge star is a similarity for a nondegenerate metric. So again $\sigma\ell=\pm\ell$, and the line $[\ell]$ is fixed by the Galois group, hence rational. $\square$

The program checks on all fifteen circles that the three triple Gram determinants containing the leaf (times $z^2$) and the three mixed minors (times $z$) are polynomials of exact degree $4$ and $2$ without rational roots, and that the triple Gram determinant of the three fixed anchors is a nonzero constant. So the hypotheses hold at every rational $t$ and at $t=\infty$, and a rational table gives a rational point of the direction curve $W_t$, in particular completing lines over every completion.

## 2. The sieve

Let $N$ be the integer computed by the program: for an original circle the product of $2\cdot3\cdot7\cdot73\cdot7884\cdot219$; for a reversed circle the product of $2$, $\det Q$, $k$ and the denominators of $Q$ (numerators and denominators of the rationals); in both cases further multiplied by the contents of $z^2\det(DQ)$ and of $z^6\operatorname{disc}(\operatorname{charpoly}(DQ))$, the leading coefficient and the discriminant of $f$, the resultants $\operatorname{Res}(f,z)$ and $\operatorname{Res}(f,J)$ with $J$ the primitive part of the latter discriminant, and the denominators of $zv$. The program checks that every prime of $\det Q$, of $k$ and of the denominators of $Q$, $D_0$ and $zv$ divides $N$. Then Section 1 of [leaf-determinant-twists.md](leaf-determinant-twists.md) applies: if $t$ is completable over every $\mathbb Q_p$, then $v_p(F(a,b))$ is even for every $p\nmid N$. Hence $|F(a,b)|$ with all primes of $N$ removed must be a square. ($N$ is not factored; the primes of $N$ are removed by repeated greatest common divisors.)

To save time the program first discards, for each auxiliary prime $\ell\le4000$ with $\ell\nmid N$, the parameters at which $\ell$ divides $F(a,b)$ exactly once: these are $a\equiv rb\pmod\ell$ for the roots $r$ of $f$ modulo $\ell$, minus $a\equiv r'b\pmod{\ell^2}$ for their Hensel lifts $r'$. This removes only parameters that fail the criterion. The remaining parameters are tested exactly.

**Result.** On the twelve original circles $t=0$ passes, and besides only $(2,3,1/106)$, $(4,2,-14/25)$ and $(4,3,57/1762)$ (leaf, centre, $t$). On the three reversed circles no finite parameter passes. The parameter $t=\infty$ passes the sieve on every circle, since $F(1,0)$ is the leading coefficient.

## 3. The parameters that pass

- *$t=0$ on the original circles* is the configuration of the four original anchors, for which no rational table exists: [direction-quartic-reciprocity.md](direction-quartic-reciprocity.md).
- *$t=\infty$.* At $v=du-e$ the residual $D$ has negative determinant on the original circles $(1,3)$ and $(2,3)$, so it is not a sum of three real squares and there is no real completion. On the other thirteen circles $D$ is invertible and the first cone $\ell^{\mathsf T}(Q-D^{-1})\ell=0$ has no point over $\mathbb Q_p$ with $p=22567,13,19,227,59,105449,23,13,443,1123$ for the original circles $(1,2),(1,4),(2,1),(2,4),(3,1),(3,2),(3,4),(4,1),(4,2),(4,3)$ and $p=55987,88219455097,241$ for the reversed circles $(1,2),(3,4),(4,3)$. The first of three completing lines lies on this cone, so there is no completion over $\mathbb Q_p$.
- *$(2,3,1/106)$.* The first cone has no point over $\mathbb Q_{13}$.
- *$(4,2,-14/25)$.* The first cone has a rational point; parametrizing it, the direction curve is $y^2=\phi(x)$ with $\phi$ the quartic $-\ell^{\mathsf T}H\operatorname{adj}(K)H\ell$, and `hyperell_locally_soluble` shows that it has no point over $\mathbb Q_5$.
- *$(4,3,57/1762)$* is treated in Section 4.

The cones are tested by diagonalizing $K$ over $\mathbb Q$ and evaluating Hilbert symbols.

## 4. The parameter $t=57/1762$

**Everywhere locally completable.** The residual $D$ is positive definite and the fibre is smooth. The first cone has the rational point $P=(-16000621,1486502,-2332849)$. Parametrizing the cone through $P$ gives $W\cong\{y^2=\phi(x)\}$, and the explicit substitution $x\mapsto(\alpha x+\beta)/(\gamma x+\delta)$ with
$$\begin{pmatrix}\alpha&\beta\\\gamma&\delta\end{pmatrix}=\begin{pmatrix}-44830462679467&25326688282729\\306301048&-173042853\end{pmatrix}$$
carries $\phi$ to a square multiple of
$$f_W=218250057565413671571337180129x^4-86698238956351071525122678720x^3-443684975173688667854552733923x^2$$
$$\qquad+38028482777705195694634536624x+452569049218394188311264277203 .$$
The quartic $f_W$ is irreducible and squarefree, $f_W(0)>0$, and $y^2=f_W(x)$ has a point over $\mathbb Q_p$ for every prime of $2\operatorname{disc}(f_W)$; at the other primes its reduction is a smooth genus one curve, with points by the Hasse bound that lift by Hensel's lemma.

**No rational point.** Let
$$d=-1942691115935524479619252133,\qquad h=68506142326812246006001851002103120416939x^2-82792208946034622423793703720326497075228x$$
$$\qquad+90734210690377796473096531148997852074640,$$
$\mathcal H=h/\operatorname{lc}(h)$ and
$$L=\frac{1390705083846973641891824273847738377562742765629080667866502\,x-183696641108052883449780233465582924536156017533372657800887}{65643575773409695347146116804986455638769117472002807897621}.$$
The program checks that $\mathcal G=(f_W-dL^2)/\mathcal H$ is a quadratic polynomial, so on $W$
$$\mathcal H(x)\,\mathcal G(x)=y^2-dL(x)^2=N_{\mathbb Q(\sqrt d)/\mathbb Q}\bigl(y+\sqrt d\,L(x)\bigr).$$
Since $v_{257}(\operatorname{lc}f_W)=1$, $W$ has no rational point at infinity. At a rational point $\mathcal H(x)\ne0$ ($h$ has negative discriminant) and $\mathcal G(x)\neq0$ ($d<0$ and $f_W$ is irreducible), and at every place $(d,\mathcal H(x))_v=(d,\mathcal G(x))_v$. We show $(d,\mathcal H(x))_v=1$ at every place except $257$, where it is $-1$, against the product formula. Let $S$ be the set of the seventeen primes of $2\operatorname{lc}(h)\,d\operatorname{disc}(f_W)$ and of the denominators of $L,\mathcal G$ (checked to be prime and to contain that support).

- *Real place.* $h$ is positive definite.
- *$p\notin S$, or $p\in S$ odd with $d$ a square in $\mathbb Q_p$.* If $d$ is a local square the symbol is $1$. Otherwise $\mathbb Q_p(\sqrt d)$ is unramified and the symbol is $(-1)^{v_p(\mathcal H(x))}$. In the disc at infinity $\mathcal H$ is a unit times $x^2$. In a finite disc where $\mathcal H$ is not a unit the identity reduces to $\bar y^2=\bar d\bar L^2$, so $\bar y=\bar L=0$; then $\bar x$ is a simple root of $f_W$, and $f_W'=2dLL'+\mathcal H'\mathcal G+\mathcal H\mathcal G'$ shows that $\mathcal G$ is a unit there, so the symbol $(d,\mathcal G)$ is $1$.
- *$p=151$ and $p=12865504079043208474299683$*, where $v_p(d)=v_p(\operatorname{disc}h)=1$ and $\operatorname{lc}(h)$ is a unit. Completing the square, $\mathcal H=(x+b/2a)^2-\operatorname{disc}(h)/4a^2$ with $a=\operatorname{lc}(h)$, $b$ the linear coefficient and $v_p(\operatorname{disc}(h)/4a^2)=1$; outside the central residue disc $\mathcal H(x)$ is a square in $\mathbb Q_p$, and on it $\mathcal H(x)$ lies in the class of $-\operatorname{disc}(h)/4a^2$, whose symbol with $d$ is $1$.
- *$p=23$*: $d$ is a non-square unit, the only residue root of $h$ is $11$ and $f_W(11)$ is a non-residue, so $W$ has no point in that disc, and elsewhere $\mathcal H$ is a unit. *$p=269,10250743,4606452957149,2693753215318175279813$*: $f_W$ and $h$ are coprime modulo $p$ and $\operatorname{lc}(h)$ is a unit, so by the identity a point of $W$ never lies in a finite disc where $h$ vanishes; $\mathcal H(x)$ has even valuation at every point of $W(\mathbb Q_p)$.
- *$p=2$*: for every primitive $(X,Z)$ modulo $8$ with $f_W(X,Z)\in\{0,1,4\}\pmod8$, the homogenized $\mathcal H(X,Z)$ is an odd unit with $(d,\mathcal H)_2=1$.
- *$p=257$*: $d$ is a non-square unit and $v_{257}(\operatorname{lc}h)=1$. The only finite residue root of $h$ is $64$, and $f_W(64)$ is a non-residue, so there is no point in that disc; in every other finite disc $v_{257}(\mathcal H)=-1$. In the disc at infinity all coefficients of $\mathcal G$ are divisible by $257$ and its leading coefficient exactly once, so $v_{257}(\mathcal G)$ is odd. In both cases the symbol is $-1$.

So $W(\mathbb Q)=\emptyset$, and with Sections 2 and 3 there is no rational table with $H(t)\le2000$.

## 5. Twenty irrational readings

Fix the four anchors at $t=57/1762$. By Section 4 no table has all readings rational.

*A rational line.* Let $\ell$ be a rational completing line. In the plane $\ell^{\perp_H}$ the form $K$ has two null lines, defined over $\mathbb Q$ or conjugate over a quadratic field. For a known line $v$ (the four anchors and $\ell$) put $T=DK$ and $w=DQv$; the squared readings of $v$ with the two null lines are equal exactly when
$$\det\bigl(\ell,\ w,\ T((\ell^{\mathsf T}H\ell)w-(\ell^{\mathsf T}Hw)\ell)\bigr)=0 .$$
On the parametrization $\ell=M(x^2,x,1)^{\mathsf T}$ of the first cone through $P$ these are polynomials in $x$; the program checks that their irreducible factors over $\mathbb Q$ have degree $6$ for each anchor and degrees $4,6$ for $v=\ell$, and that none vanishes at $x=\infty$. So at every rational $\ell$ with conjugate null lines the five pairs of conjugate readings are distinct, hence irrational: ten undirected, twenty directed irrational readings, and the other entries are rational. For $\ell=P$ the null lines are defined over $\mathbb Q(\sqrt{68365049455720090486567357})$, a real quadratic field. The program builds the complete table over it: with $Z$ the seven line vectors, $\Gamma=Z^{\mathsf T}QZ$, $N$ its diagonal and $\Pi=\frac37N^{-1}\Gamma$, the matrix $\Pi$ is idempotent of trace three with diagonal $3/7$; the state $S_0=(I+\frac7{45}(\Pi-\frac37I))/7$ satisfies the fixed-state equation with retention $97/195$, and the readings $S_{0,ij}S_{0,ji}/\operatorname{tr}S_0^2$, with a zero eighth row and column, sum to one, have diagonal $675/4753$ and row sums $1/7$, and exactly $20$ of the $64$ are irrational.

*No rational line.* Group the fifteen readings among completing lines and anchors by line: for each completing line $\ell$, its four readings with the anchors and the reading between the other two completing lines. In terms of the parameter $x$ of $\ell$ on the cone they are $N_i/A$ with $A=\ell^{\mathsf T}H\ell=\ell^{\mathsf T}Q\ell$, $N_i=(\ell^{\mathsf T}Qa_i)^2$ for the anchors and $N_5=-\ell^{\mathsf T}H\operatorname{adj}(K)H\ell/\det H$; the program checks that $N_5/A$ equals the squared reading between the two other lines on the explicit table. If two functions of a group take rational values at an irrational real parameter $x_0$, they take the same values at a conjugate $x_0'\ne x_0$, so $x_0$ is a root of the resultant in $y$ of the two numerators of $(N_i(x)A(y)-N_i(y)A(x))/(x-y)$. These ten resultants are nonzero. Apart from linear factors (rational $x_0$) their real-rooted factors on which both functions are rational are four quadratics, for the pairs of anchors $(1,2),(1,3),(2,3),(3,4)$; for each, the other two completing lines have parameters that are roots of irreducible quartics, on which all five functions are irrational, so such a table has $26$ irrational directed readings. Otherwise each group contains at least four irrational readings out of five, and the table has at least $24$. A non-constant rational function takes irrational values at a transcendental parameter.

Hence the least positive number of irrational directed readings is exactly $20$, attained over a real quadratic field, and no table is defined over $\mathbb Q$: the least degree of a field of definition is two.

## Programs

[leaf-height-sieve.py](leaf-height-sieve.py) (python-flint 0.9.0, with [leaf_circles.py](leaf_circles.py) and [seven_slot.py](seven_slot.py)) checks the forms and the integer $N$, the hypotheses of Section 1, the sieve and its result, and the local obstructions of Section 3 except the quartic at $5$. It ends with `PASS 77 checks` in one to two minutes:
```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/leaf-height-sieve.py
```
An optional argument replaces the height bound $2000$.

[leaf-height-endpoint.gp](leaf-height-endpoint.gp) (PARI/GP 2.15.4) checks the quartic at $5$ for $(4,2,-14/25)$ and Sections 4 and 5. It ends with `PASS 108 checks` in a few seconds:
```sh
gp -q leaf-height-endpoint.gp
```

Both use exact arithmetic, Hilbert symbols and local solubility tests only; no rank, Selmer group, class group or Cassels–Tate pairing is used.

First posted as discussion comments on the book repository.
