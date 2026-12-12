# Perpendicular phase estimates for the complex Gram pencil

This MODEL experiment derives an eight-dimensional real positive-semidefinite constraint for the perpendicular slices of the five-mode Gram pencil. Two exact controls compare the constraint with a fixed set of four phases and with separate coordinate tests. The strict 14.29 whole-spread bound remains open. [Chapter 39 research](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Whole-spread proof at 14.30](../full-spread-1430/proof.md)

Run the exact controls from the experiment repository root with the Python standard library.

    python3 -IBS experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/perpendicular-phase-square/replay.py

## The optimized phase estimate

Let $M$ be the marked slice and let $P=P(v)$ be its evaluation at a unit perpendicular direction $v$. Use singular coordinates $M=D=\operatorname{diag}(d_\ell)$ with $0\le d_\ell\le1$. Take $s>1$, $r=s^2-1$, and $x_\ell=d_\ell^2$. The unit complex product cap bounds $(M+z\sqrt r P)/s$ for every $|z|=1$. Its Hermitian block form is

$$
 K+zL+\overline z L^*\succeq0,\qquad
 K=\begin{pmatrix}sI&D\\D&sI\end{pmatrix},\qquad
 L=\sqrt r\begin{pmatrix}0&P\\0&0\end{pmatrix}.
$$

The lower bound $sI-D\succ0$ gives $K\succ0$. Let $X_z=K^{-1/2}(zL+\overline z L^*)K^{-1/2}$. The tests at $z$ and $-z$ give $-I\preceq X_z\preceq I$, so $X_z^2\preceq I$. Conjugating by $K^{1/2}$ and evaluating at a fixed $u$ gives

$$
 u^*(LK^{-1}L^*+L^*K^{-1}L)u+2\Re(z^2 u^*LK^{-1}Lu)\le u^*Ku.
$$

The maximizing phase gives the term $2|u^*LK^{-1}Lu|$. For $u=(e_a,-e_a)/\sqrt2$, the diagonal and lower-left blocks of $K^{-1}$ give

$$
 E_a+r|C_a|\le s-d_a,\qquad
 E_a=\frac{rs}{2}\sum_\ell
       \frac{|P_{a\ell}|^2+|P_{\ell a}|^2}{s^2-x_\ell},\qquad
 C_a=\sum_\ell \frac{d_\ell P_{a\ell}P_{\ell a}}{s^2-x_\ell}.
$$

Exact verification checks $s-d_a-E_a\ge0$ and $(s-d_a-E_a)^2\ge r^2|C_a|^2$. The same calculation applies to any unit vector in an eigenspace of $D$, using its matrix coefficients in place of the index $a$. The existing weighted four-phase formalization controls the two directed energies by testing a fixed pair of opposite phases on each of two quadratures. [Weighted phase defect](https://github.com/the-omega-institute/trureturing/pull/43812)

The scalar control uses $s=5/4$, $d=4/5$, and $P=(1+i)/2$. The four fixed phases have minimum squared-cap slack $33/800$. The optimized estimate has reserve $-7/40$, and the rational phase $(3-4i)/5$ exhibits a cap violation.

## Application of the weighted four-phase theorem

For the same marked slice and perpendicular evaluation, set $C=D/s$, $W=\sqrt r P/s$, and $G=s^2I-D^2$. In the weighted four-phase theorem take $E=G/s^2$ and $B=C^*W=(\sqrt r/s^2)DP$. The four contractivity hypotheses come from the unit complex product cap. The defect is $E-W^*W$, so $E$ dominates it, and $G\succ0$ gives the strict premise on $E$.

Multiplying the certified conclusion by $s^2$ and using $I+DG^{-1}D=s^2G^{-1}$ gives the directed phase comparison

$$
 r\bigl(DPG^{-1}P^*D+s^2P^*G^{-1}P\bigr)\preceq G.
$$

At the marked coordinate $a$ the first term has the row weight $x_a$ and the second has the column weight $s^2$. Applying the same comparison to $P^*$ interchanges those two weights. The mixed-direction comparison below uses the Hermitian linearization above and keeps its phase square.

## One matrix for all perpendicular directions

Write $P(v)=\sum_jv_jP_j$. The two terms have forms $E_a(v)=v^*Hv$ and $C_a(v)=v^TSv$ for a Hermitian $H$ and a symmetric $S$. The coefficient $S_{ij}$ is the average of $(P_iD(s^2I-D^2)^{-1}P_j)_{aa}$ and the same expression with $i$ and $j$ exchanged. Set $B=(s-d_a)I-H$ and write $B=B_R+iB_I$ and $S=S_R+iS_I$.

Global phase leaves $v^*Bv$ invariant and multiplies $v^TSv$ by the square of that phase. Thus $v^*Bv\ge r|v^TSv|$ for every $v$ is equivalent to $v^*Bv-r\Re(v^TSv)\ge0$ for every $v$. Substituting $v=x+iy$ gives one real positive-semidefinite constraint.

$$
 \begin{pmatrix}
 B_R-rS_R&-B_I+rS_I\\
 B_I+rS_I&B_R+rS_R
 \end{pmatrix}\succeq0 .
$$

The perpendicular space is four-dimensional over the complex numbers, so the displayed matrix has size eight. Its principal minors give necessary conditions on the actual slice coefficients. The marked slice's spectrum alone leaves $S$ undetermined. For example, disjoint forward and reverse supports at $a$ yield $C_a=0$.

The second control uses $D=dI_2$, $P_1=tE_{12}$, and $P_2=tE_{21}$ for $d=4/5$, $t=19/20$, and $s=5/4$. Each coordinate direction obeys the fixed-$s$ cap for every phase. The square estimate obtained by averaging the two quadratures holds across the whole perpendicular space in this control. The mixed direction $(1,1)/\sqrt2$ has optimized reserve $-73/640$. The corresponding real principal minor is $-624807/16793600$.
