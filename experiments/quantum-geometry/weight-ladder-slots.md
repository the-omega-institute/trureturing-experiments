# The ladder of criteria: the strongest criterion, and which rungs are subadditive

This note continues the passage "A ladder of criteria" in Appendix J.3 of *Geometric Intuition of Quantum Computing* (called the book below). No literature was consulted.

**Scope and evidence.** All matrices are real symmetric, and $0<c<1$. The proofs are manual derivations with two readers: the author, and a second reader who set out to find errors, rederived the proofs independently, and checked them with separately written programs. The eight coefficient certificates of Section 5.3 are verified by exact rational computation. Nothing here has been formalized.

Evidence tags: [manual derivation] is a proof written out by hand; [exact] is an exact computation with rational numbers or integers, checked by [replay/weight-ladder-slots-certificate.py](replay/weight-ladder-slots-certificate.py), and the brackets give the identifiers of the checks; [floating point] is a numerical experiment; [not checked] has not been checked.

Three statements rest on exact computations of the second reader, whose programs are not archived: in Section 4.5, the size of the relative excess of the pair at $c=\tfrac35$ for $n\ge14$ and for $G$, and the examples on six and seven slots; in Section 7, the failure of $S_3$ at four values of $c$.

**Not checked.** The second reader did not redo the following evidence.

- Section 2.3, the numerical statement about 120 orbits (at most 27 beats, largest bound 1011): it was only compared with the author's log.
- Section 2.5, the test on about four million random states: it was not rerun. Instead, the second reader tested in floating point a statement that would imply the criterion, namely that the gradient of $G$ has no eigenvalue above $1$, and found no violation beyond rounding.
- Section 7, the grid computed with seven-hundred-digit arithmetic, and the separate sympy computation for $G$ and $N_4$: they were not redone. In the limit where one slot dominates, the second reader took 897 random points instead and found no negative eigenvalue [floating point].
- Section 7, the three dead ends at its end.

Three questions remain open. Section 7 states them again, together with smaller gaps.

- Is $N_3$ subadditive on four slots for $c_2\le c<1$? The second reader did not search for a counterexample here.
- Are $N_n$ ($n\ge4$) and $G$ subadditive on three slots? Both readers searched and found no counterexample.
- Is $\rho_{ii}>G(R)$ still sufficient when the strength of the dephasing differs from pair to pair (Section 2.5)?

**Earlier notes.** [weight-ladder-subadditivity.md](weight-ladder-subadditivity.md), with [replay/weight-ladder-subadditivity-certificate.py](replay/weight-ladder-subadditivity-certificate.py), proves the squaring lemma of Section 3.1, the case of $N_3$ on two slots, and the threshold of $N_3$ in the example of Section 6. [weight-ladder-three-slot-gradient.md](weight-ladder-three-slot-gradient.md), with [replay/weight-ladder-three-slot-gradient-certificate.py](replay/weight-ladder-three-slot-gradient-certificate.py), gives the example at $c=\tfrac1{20}$ that Sections 5.1, 5.5 and 7 refer to. [weight-ladder-two-slot-gradient.md](weight-ladder-two-slot-gradient.md), with [replay/weight-ladder-two-slot-gradient-certificate.py](replay/weight-ladder-two-slot-gradient-certificate.py), states the conjecture that Theorem 6 proves. Where those notes call the subadditivity of $N_n$ or $G$ open, Theorems 2, 3, 4 and 7 below replace that statement as far as they reach.

Terms and symbols that are not defined here are those of the book. A slot is an index of the rows and columns of a state $\rho$ (positive semidefinite, trace one); one beat replaces $\rho$ by $Q(\rho)/\operatorname{Tr}Q(\rho)$; the orbit settles in slot $i$ when it converges to the matrix unit $E_{ii}$; a matrix occupies the slots whose rows are not zero; $\mu=\max_k\ell_k$.

## 0. Results

Section 1 fixes the notation. $0<c<1$ is arbitrary.

**Theorem 1 (any number of slots) [manual derivation].** Whenever $\rho_{ii}>G(R)$, the orbit settles in slot $i$. Let $r=\rho_{ii}/G(R)$ be the ratio, let $m$ be the number of slots that $R$ occupies, and put $\kappa=\bigl(c/(c+\tfrac{1-c}m)\bigr)^2<1$; then every beat multiplies $r-1$ by at least $\tfrac2{1+\kappa}$. Among the criteria that look only at $\rho_{ii}$ and $R$, this one is the best. The proof uses neither subadditivity, nor the classification of closed frames, nor the convergence theorem for orbits.

**Theorem 2 (two slots) [manual derivation].** For every $n$, $N_n$ is subadditive, and $G$ is subadditive too.

**Theorem 3 (three slots) [manual derivation, plus exact coefficient certificates].** $N_3$ is subadditive.

**Theorem 4 (four or more slots) [manual derivation, plus exact polynomial checks].** For every $0<c<1$ and every $n\ge4$, $N_n$ is not subadditive and $S_n$ is not subadditive; $G$ is not subadditive either.

**Theorem 7 (rung 3) [manual derivation, plus exact polynomial checks].** On five or more slots, $N_3$ is not subadditive for any $0<c<1$. On four slots, $N_3$ is not subadditive for any $0<c<c_2$; here $c_2=0.71071999\dots$ is the only root in $(0,1)$ of a polynomial of degree fifteen with integer coefficients (Section 4.4). Four slots with $c\ge c_2$ are undecided.

| Slots | $N_0,N_1,N_2$ | $N_3$ | $N_n$ ($n\ge4$) | $G$ |
| --- | --- | --- | --- | --- |
| 2 | holds (book) | holds (book) | holds (Theorem 2) | holds (Theorem 2) |
| 3 | holds (book) | holds (Theorem 3) | undecided | undecided |
| 4 | holds (book) | fails for $c<c_2$ (Theorem 7); undecided for $c\ge c_2$ | fails (Theorem 4) | fails (Theorem 4) |
| $\ge5$ | holds (book) | fails (Theorem 7) | fails (Theorem 4) | fails (Theorem 4) |

"Fails" means that there is a counterexample to subadditivity for every $0<c<1$.

Appendix J.3 originally had this plan: if every $N_n$ is subadditive, then the criterion can be taken all the way to $G$. On four or more slots the premise fails, but the conclusion still holds, because Theorem 1 does not use it.

## 1. Notation

All matrices are real symmetric, and $u=c^2$. $D$ multiplies the off-diagonal entries by $c$ and leaves the diagonal entries unchanged, that is, $D(M)=cM+(1-c)\operatorname{diag}(M)$. $D^{1/2}$ multiplies the off-diagonal entries by $\sqrt c$. Put $Q(M)=D(M)^2$.

$\ell_k(M)=u\operatorname{Tr}M+(1-u)M_{kk}=\operatorname{Tr}(\Delta_kM)$, where $\Delta_k$ is the diagonal matrix whose diagonal entry in position $k$ is $1$ and whose other diagonal entries are $u$.

$p_n^{(k)}=\ell_k\circ Q^n$, $N_n^{(k)}=(p_n^{(k)})^{1/2^n}$, $N_n=\max_kN_n^{(k)}$, $S_n=\lambda_{\max}(Q^n)^{1/2^n}$, $G=\lim N_n=\lim S_n=\lim(\operatorname{Tr}Q^n)^{1/2^n}$.

The inner product is $\langle X,Y\rangle=\operatorname{Tr}XY$, and the norm $\lVert X\rVert$ is the square root of the sum of the squares of the entries. $C_d$ is the cone of positive semidefinite $d\times d$ matrices.

Facts that are already in the book and are used below: $N_n$ decreases monotonically to $G$; $G(pR)=pG(R)$; $G(Q(R))=G(R)^2$; $G(R)$ is at least the largest diagonal entry; among groups of slots with no coherence between them, the group with the larger effective weight takes all the weight.

Two standard facts.

- For functions that are homogeneous of degree one, subadditivity is equivalent to convexity.
- For a matrix that occupies only a set $S$ of slots, $k\notin S$ gives $\ell_k(M)=u\operatorname{Tr}M\le\ell_j(M)$ ($j\in S$). $Q$ does not add occupied slots. So $N_n$ need only be computed on $S$. Padding with empty slots does not change $N_n$ (C3).

## 2. The strongest criterion

### 2.1 An operator inequality

For symmetric $X$ write $A=D(X)$. On the space of symmetric matrices define

$$
\mathcal L_X(Y)=D^{1/2}\left(\tfrac12(A\,\Omega+\Omega\,A)\right),\qquad \Omega=D^{1/2}(Y).
$$

This operator is self-adjoint. When $X\succeq0$, we have $A\succeq0$ and $\langle Y,\mathcal L_XY\rangle=\operatorname{Tr}(A\Omega^2)\ge0$, so $\mathcal L_X\succeq0$.

**Lemma 1 [manual derivation; B1].** For every symmetric $X$, $\mathcal L_X^2\preceq\mathcal L_{Q(X)}$.

Proof. Put $M=\tfrac12(A\Omega+\Omega A)$. Then

$$
\langle Y,\mathcal L_X^2Y\rangle=\lVert\mathcal L_XY\rVert^2=\langle M,D(M)\rangle=c\lVert M\rVert^2+(1-c)\sum_jM_{jj}^2 .
$$

There are three steps.

1. $\lVert M\rVert\le\lVert A\Omega\rVert$, and $\lVert A\Omega\rVert^2=\operatorname{Tr}(A^2\Omega^2)$.
2. $M_{jj}=\langle Ae_j,\Omega e_j\rangle$, so $M_{jj}^2\le\lvert Ae_j\rvert^2\lvert\Omega e_j\rvert^2=(A^2)_{jj}(\Omega^2)_{jj}$.
3. Together,
   $$
   \langle Y,\mathcal L_X^2Y\rangle\le c\operatorname{Tr}(A^2\Omega^2)+(1-c)\sum_j(A^2)_{jj}(\Omega^2)_{jj}=\operatorname{Tr}\bigl(D(A^2)\,\Omega^2\bigr)=\langle Y,\mathcal L_{Q(X)}Y\rangle .
   $$
   The last step uses $D(Q(X))=D(A^2)$. ∎

**Lemma 2 [manual derivation].** Let $X\succeq0$, and let $s(X)$ be the largest eigenvalue of $\mathcal L_X$. Then $s(X)\le G(X)$.

Proof. Lemma 1 gives $s(X)^2\le s(Q(X))$. Moreover $s(X)\le\lambda_{\max}(D(X))\le\operatorname{Tr}X$, because $\operatorname{Tr}(A\Omega^2)\le\lambda_{\max}(A)\lVert\Omega\rVert^2\le\lambda_{\max}(A)\lVert Y\rVert^2$. Hence $s(X)^{2^n}\le s(Q^n(X))\le\operatorname{Tr}Q^n(X)$. Take roots of order $2^n$ and pass to the limit. ∎

### 2.2 A Lipschitz bound for $G$

**Theorem 5 [manual derivation; B2, B3].** For positive semidefinite $X$ and $X'$,

$$
\lvert G(X)-G(X')\rvert\le\lVert D^{1/2}(X-X')\rVert .
$$

In particular $G$ is continuous, and $G(X+vv^{\mathsf T})\le G(X)+\lvert v\rvert^2$.

Proof. Along $X+tY$ write $X_j=Q^j(X+tY)$ and $A_j=D(X_j)$; a prime denotes the derivative with respect to $t$.

1. $X_{j+1}=A_j^2$, so $X_{j+1}'=A_jD(X_j')+D(X_j')A_j$, that is, $D^{1/2}X_{j+1}'=2\mathcal L_{X_j}\bigl(D^{1/2}X_j'\bigr)$.
2. By Lemma 2, $s(X_j)\le G(X_j)=G(X_0)^{2^j}$. Multiplying these bounds together,
   $$
   \lVert D^{1/2}X_n'\rVert\le2^n\prod_{j<n}G(X_0)^{2^j}\,\lVert D^{1/2}Y\rVert=2^nG(X_0)^{2^n-1}\lVert D^{1/2}Y\rVert .
   $$
3. Put $\Phi_n=\lVert D^{1/2}X_n\rVert^{1/2^n}$. By
   $$
   \operatorname{Tr}X_{n+1}=\lVert D(X_n)\rVert^2\le\lVert D^{1/2}X_n\rVert^2\le\lVert X_n\rVert^2\le(\operatorname{Tr}X_n)^2 ,
   $$
   $\Phi_n$ lies between $(\operatorname{Tr}X_{n+1})^{1/2^{n+1}}$ and $(\operatorname{Tr}X_n)^{1/2^n}$, so $\Phi_n\ge G$ and $\Phi_n\to G$.
4. Suppose that neither $X$ nor $X'$ is zero. Every point of the segment $X+tY$ ($Y=X'-X$, $0\le t\le1$) is a nonzero positive semidefinite matrix, so $G>0$ there, $\Phi_n$ is differentiable, and
   $$
   \left\lvert\frac{d\Phi_n}{dt}\right\rvert\le2^{-n}\Phi_n^{1-2^n}\lVert D^{1/2}X_n'\rVert\le\left(\frac{G}{\Phi_n}\right)^{2^n-1}\lVert D^{1/2}Y\rVert\le\lVert D^{1/2}Y\rVert .
   $$
5. Integrating and letting $n\to\infty$ gives the first inequality. When one of the two matrices is zero, the inequality is just $G\le\Phi_0$.
6. $\lVert D^{1/2}(vv^{\mathsf T})\rVert\le\lVert vv^{\mathsf T}\rVert=\lvert v\rvert^2$. ∎

### 2.3 The criterion

**Lemma 3 [manual derivation; B6].** When $R$ occupies $m$ slots, $G(R)\ge c_m^2\lambda_{\max}(R)$, where $c_m=c+\tfrac{1-c}m$.

Proof. Write $\lambda=\lambda_{\max}(R)$, and let $\psi$ be a corresponding unit eigenvector. $R\succeq\lambda\psi\psi^{\mathsf T}$, so $R_{kk}\ge\lambda\psi_k^2$. Hence

$$
\lambda_{\max}(D(R))\ge\psi^{\mathsf T}D(R)\psi=c\lambda+(1-c)\sum_k\psi_k^2R_{kk}\ge c\lambda+(1-c)\lambda\sum_k\psi_k^4\ge c_m\lambda .
$$

Squaring gives $\lambda_{\max}(Q(R))\ge c_m^2\lambda_{\max}(R)^2$, that is, $c_m^2\lambda_{\max}(Q(R))\ge\bigl(c_m^2\lambda_{\max}(R)\bigr)^2$. Iterate $n$ times, take roots of order $2^n$, and pass to the limit. ∎

**Proof of Theorem 1 [manual derivation; B4, B5, B7].** Write $a=\rho_{ii}$, let $v$ be the vector of coherences between slot $i$ and the other slots, let $R$ be the principal block on the other slots, and put $g=G(R)$, $r=a/g$, $x=c^2\lvert v\rvert^2$. Suppose $r>1$.

1. The unnormalized beat turns $a$ into $a^2+x$ and $R$ into $Q(R)+c^2vv^{\mathsf T}$.
2. By Theorem 5, $G(Q(R)+c^2vv^{\mathsf T})\le g^2+x$.
3. $\rho\succeq0$ gives $vv^{\mathsf T}\preceq aR$, so $\lvert v\rvert^2\le a\lambda_{\max}(R)$. By Lemma 3, $x\le\kappa ag$, where $\kappa=(c/c_m)^2<1$.
4. When $a>g$, $(a^2+x)/(g^2+x)$ decreases as $x$ increases. Normalization does not change the ratio. So the new ratio satisfies
   $$
   r'\ \ge\ \frac{a^2+\kappa ag}{g^2+\kappa ag}=\frac{r(r+\kappa)}{1+\kappa r},\qquad
   r'-1\ \ge\ \frac{r+1}{1+\kappa r}(r-1)\ \ge\ \frac2{1+\kappa}(r-1).
   $$
5. If $v_k\ne0$, then $R_{kk}>0$, so $m$ does not change from beat to beat, and neither does $\kappa$. Hence $r_n\to\infty$. (If $R=0$ at some beat, then $\rho=E_{ii}$ and the orbit has already settled.)
6. $\operatorname{Tr}R\le m\max_kR_{kk}\le mG(R)$, so $1-a_n=\operatorname{Tr}R_n\le m/r_n\to0$, and the orbit converges to $E_{ii}$. ∎

**Number of beats.** When $r\ge m$, $a\ge mG(R)\ge\operatorname{Tr}R$, and slot $i$ has at least half of the weight. So, starting from $1<r_0<m$, after at most $\log\frac{m-1}{r_0-1}\big/\log\frac2{1+\kappa}$ beats (rounded up) slot $i$ has at least half of the weight. This bound is not tight: for 120 orbits with $r_0=1+10^{-8}$, at most 27 beats were actually needed, while the largest bound was 1011 [floating point].

**It is the best one [manual derivation; B8].** Let $a>0$ and $R\ne0$ be given. Take $v=0$; the state is then the direct sum $aE_{ii}\oplus R$. The book's rule for who wins in a direct sum says that when $a<G(R)$ the weight of slot $i$ tends to zero, and that when $a=G(R)$ both groups survive. So

> (whatever the coherence $v$ is, the orbit settles in slot $i$) $\iff$ $\rho_{ii}>G(R)$.

With coherence it is not a necessary condition. The example in Section 6 shows this.

### 2.4 How to use it

$N_n(R)=\mu(Q^n(R))^{1/2^n}$, $S_n(R)=\lambda_{\max}(Q^n(R))^{1/2^n}$ and $(\operatorname{Tr}Q^n(R))^{1/2^n}$ all decrease monotonically to $G(R)$ from above. So:

- If there is an $n$ with $\rho_{ii}>N_n(R)$ (or $S_n(R)$, or the sequence with the trace), the orbit settles in slot $i$. Every rung is a proved criterion, for any number of slots.
- Conversely, when $\rho_{ii}>G(R)$, such an $n$ always exists.

In addition, the largest diagonal entry of $Q^n(R)$, raised to the power $1/2^n$, is at most $G(R)$. Bounded from both sides in this way, $G(R)$ can be computed to any accuracy.

One more immediate consequence [manual derivation]: the orbit settles in slot $i$ if and only if $\rho_{ii}>G(R)$ at some beat. One direction is Theorem 1; for the other direction, an orbit that tends to $E_{ii}$ sooner or later has $\rho_{ii}>\operatorname{Tr}R\ge G(R)$. This is not a one-step rule, because one does not know how many beats to wait.

### 2.5 Scope

- The proof holds unchanged for Hermitian matrices: in step 2, $M_{jj}$ is the real part of $\langle Ae_j,\Omega e_j\rangle$.
- The proof uses $D(M)=cM+(1-c)\operatorname{diag}(M)$, that is, the dephasing has the same strength for every pair of slots. For a general dephasing matrix $E$ (positive semidefinite, with diagonal entries $1$ and nonnegative entries, $A=E\circ X$), Lemma 1 fails. An example [exact; B9]: $E=\begin{pmatrix}1&\frac34&\frac34\\\frac34&1&\frac18\\\frac34&\frac18&1\end{pmatrix}$, $X=xx^{\mathsf T}$, $x=(3,1,1)$, $\Omega=\begin{pmatrix}0&1&1\\1&-3&-3\\1&-3&-3\end{pmatrix}$; the left side is $\tfrac{2025}{64}$ and the right side is $\tfrac{1817}{64}$.
- Whether the criterion itself holds for general $E$ is not known [not checked]. Floating-point experiments found no counterexample: for about four million random states (three to five slots, $E$ a Gram matrix of nonnegative vectors), $\rho_{ii}/G(R)$ never decreased after one beat [floating point]. For the bound $s(X)\le G(X)$ of Lemma 2, no counterexample was found for such $E$ either [floating point]; a proof of it would give the Lipschitz bound in the general case.

## 3. Two slots: every rung is subadditive

### 3.1 The squaring lemma (book)

Let $F$ be convex and homogeneous of degree one on the cone, positive and twice continuously differentiable on a neighborhood of the cone without the origin, and suppose that on the image of $Q$ we have $\nabla F\succeq0$. Then $F(Q(X))^{1/2}$ is convex on the cone.

Take $F=N_n^{(k)}$; then $F\circ Q=(N_{n+1}^{(k)})^2$. Since $p_n^{(k)}\ge u\operatorname{Tr}Q^n>0$, $\nabla N_n^{(k)}$ is a positive multiple of $\nabla p_n^{(k)}$. So it is enough to prove $\nabla p_n^{(k)}\succeq0$ (on the image of $Q$) for every $n$; then one can go up rung by rung.

### 3.2 One gradient step

$p_{n+1}=p_n\circ Q$, and the chain rule gives

$$
\nabla p_{n+1}(X)=D(A\Gamma+\Gamma A),\qquad A=D(X),\quad\Gamma=\nabla p_n(Q(X)).
$$

Flipping the sign of one slot affects nothing, so assume $X_{12}\ge0$. Write

$$
A=\begin{pmatrix}a&b\\b&d\end{pmatrix},\quad\Gamma=\begin{pmatrix}\alpha&\beta\\\beta&\gamma\end{pmatrix},\quad U=b(\alpha+\gamma)+(a+d)\beta,\quad V=(a-d)\beta-b(\alpha-\gamma).
$$

$U$ and $V$ are the entries of $A\Gamma+\Gamma A$ and $A\Gamma-\Gamma A$, respectively, in position $(1,2)$. The new gradient is

$$
\alpha'=2(a\alpha+b\beta),\qquad\gamma'=2(d\gamma+b\beta),\qquad\beta'=cU .
$$

**Identity 1 (A1).** $\det(A\Gamma+\Gamma A)=4\det A\det\Gamma-V^2$. Hence

$$
\alpha'\gamma'-(2-u)\beta'^2=4\det A\det\Gamma+(1-u)^2U^2-V^2 ,\qquad
\alpha'\gamma'-\beta'^2=4\det A\det\Gamma+(1-u)U^2-V^2 .
$$

### 3.3 The invariant

**Lemma 4 [manual derivation; A2, A3].** For every $n\ge0$ and every $X\succeq0$ ($X_{12}\ge0$), the entries of $\Gamma=\nabla p_n^{(k)}(Q(X))$ are nonnegative, and with $A=D(X)$ the resulting $U$ and $V$ satisfy $\lvert V\rvert\le(1-u)U$.

Proof. By induction on $n$.

*$n=0$.* $\Gamma=\Delta_k$, $\beta=0$, $\{\alpha,\gamma\}=\{1,u\}$. $\lvert V\rvert=(1-u)b\le(1-u)(1+u)b=(1-u)U$.

*The step.* Suppose the claim holds for $n$. Take $W\succeq0$ with $W_{12}\ge0$, and put $B=D(W)=\begin{pmatrix}a_0&b_0\\b_0&d_0\end{pmatrix}$, $X=Q(W)=B^2$, $A=D(X)$. Write $t_0=a_0+d_0$ and $t=a+d$. Then $a=a_0^2+b_0^2$, $d=d_0^2+b_0^2$, $b=c\,b_0t_0$.

$\Gamma=\nabla p_n(Q(X))$ satisfies the induction hypothesis (applied to $X$). The entries of $\Gamma'=\nabla p_{n+1}(Q(W))=D(A\Gamma+\Gamma A)$ are clearly nonnegative. Let $U'$ and $V'$ be the quantities formed from $B$ and $\Gamma'$ in the way that $U$ and $V$ are formed above. Direct expansion (A2) gives

$$
U'=c\,t_0U+2b_0(a\alpha+d\gamma+2b\beta),\qquad
V'=\frac{ct}{t_0}V-2(1-u)b_0(a\alpha-d\gamma),\qquad
t_0^2-t=2(a_0d_0-b_0^2)\ge0 .
$$

(When $t_0=0$, $W=0$ and there is nothing to prove.) Hence

$$
\lvert V'\rvert\le(1-u)\left(\frac{ct}{t_0}U+2b_0(a\alpha+d\gamma)\right)\le(1-u)\bigl(ct_0U+2b_0(a\alpha+d\gamma)\bigr)\le(1-u)U' .\qquad∎
$$

### 3.4 Conclusion

**Theorem 6 [manual derivation; A3].** On two slots, for every $n\ge0$, every $k$ and every $X\succeq0$, $\nabla p_n^{(k)}(X)\succeq0$. For $n\ge1$ a stronger statement holds: $(2-u)\beta^2\le\alpha\gamma$.

Proof. For $n=0$ the gradient is $\Delta_k$. Suppose the claim holds for $n$. Then $\nabla p_{n+1}(X)=D(A\Gamma+\Gamma A)$, $\Gamma=\nabla p_n(Q(X))\succeq0$ and $\det A\ge0$. By Identity 1 and Lemma 4, $\alpha'\gamma'-(2-u)\beta'^2\ge(1-u)^2U^2-V^2\ge0$. The diagonal entries are nonnegative, so the gradient is positive semidefinite. ∎

The constant $2-u$ apparently cannot be increased: as $n$ grows, the supremum of $(2-u)\beta^2/(\alpha\gamma)$ tends to $1$ (at $n=12$ it is already above $0.999998$) [floating point].

**Proof of Theorem 2 [manual derivation; A4].** $N_0^{(k)}=\ell_k$ is a linear function. By Theorem 6 and the squaring lemma, every $N_n^{(k)}$ is convex, rung by rung. The maximum of convex functions is convex, so $N_n$ is convex and homogeneous of degree one, hence subadditive. Letting $n\to\infty$, $G$ is subadditive. ∎

## 4. Four or more slots

Sections 4.1 to 4.3 prove Theorem 4, Section 4.4 proves Theorem 7, and Section 4.5 gives a few concrete examples.

The method for Theorem 4: let one slot hold almost all the weight, and arrange the other three slots in a very weak chain. Then look at the leading term of the second variation.

### 4.1 Expansion when one slot dominates

Number the four slots $0,1,2,3$. Let $v\in\mathbb R^3$, $\lvert v\rvert\le2$, let $R$ be a $3\times3$ positive semidefinite matrix, and put

$$
X=\begin{pmatrix}1&\varepsilon v^{\mathsf T}\\\varepsilon v&R\end{pmatrix}.
$$

Write $q=c^2/2$, $A_0=D(R)$, $A_{j+1}=D(A_j^2)$, $\Pi_0=\mathbf 1$, $\Pi_{j+1}=(\mathbf 1+A_j)\Pi_j$. The entries of $A_j$ are, in the entries of $R$, homogeneous polynomials of degree $2^j$.

**Lemma 5 [manual derivation; C7].** Fix $n\ge4$. Near $R=0$, $\varepsilon=0$,

$$
N_n(X)=\bigl(1+e_n(R)\bigr)\bigl(1+\varepsilon^2f_n(v,R)\bigr)+\varepsilon^4h_n(v,R,\varepsilon^2),\qquad e_n(R)=O(\lvert R\rvert^{2^n}),
$$

$$
f_n(v,R)=q\lvert v\rvert^2+q^2\lvert\Pi_1v\rvert^2+q^3\lvert\Pi_2v\rvert^2+q^4T_n\lvert\Pi_3v\rvert^2+O(\lvert R\rvert^8),\qquad T_n=1+q+\dots+q^{n-4}+c^2q^{n-4}.
$$

$h_n$ is analytic.

- $S_n$ has the same expansion, without the term $e_n$ and with $T_n$ replaced by $1+q+\dots+q^{n-4}+q^{n-4}$.
- When $R$ is fixed and small enough, $G(X)=1+\varepsilon^2f(v,R)+O(\varepsilon^4)$, where $f=\sum_{j\ge0}q^{j+1}\lvert\Pi_jv\rvert^2$ and the corresponding constant is $T=1/(1-q)$.

In all three cases $1<T\le2$.

Proof. Write $Q^j(X)$ as $a_j\begin{pmatrix}1&\varepsilon v_j^{\mathsf T}\\\varepsilon v_j&R_j\end{pmatrix}$, with $a_0=1$. Put $m_j=1+c^2\varepsilon^2\lvert v_j\rvert^2$; one beat is

$$
a_{j+1}=a_j^2m_j,\qquad v_{j+1}=\frac{c(\mathbf 1+D(R_j))v_j}{m_j},\qquad R_{j+1}=\frac{D(R_j)^2+c^2\varepsilon^2v_jv_j^{\mathsf T}}{m_j}.
$$

1. After finitely many beats, all these quantities are analytic functions of $(v,R,\varepsilon^2)$. $a_n^{1/2^n}=\prod_{j<n}m_j^{1/2^{j+1}}$.
2. At $\varepsilon=0$, $v_j=c^j\Pi_jv$ and $D(R_j)=A_j$. So $\log a_n^{1/2^n}=\varepsilon^2\sum_{j<n}q^{j+1}\lvert\Pi_jv\rvert^2+O(\varepsilon^4)$.
3. When $R$ is small, piece $0$ is active, and $N_n(X)=\bigl(a_n(1+c^2\operatorname{Tr}R_n)\bigr)^{1/2^n}$. We have $\operatorname{Tr}R_n=\operatorname{Tr}A_{n-1}^2+\varepsilon^2\bigl(c^2\lvert v_{n-1}\rvert^2+\cdots\bigr)+O(\varepsilon^4)$, where every omitted term carries a factor $A_{n-1}=O(\lvert R\rvert^{2^{n-1}})$, which for $n\ge4$ is $O(\lvert R\rvert^8)$. This term gives $e_n$, and to the coefficient of $\varepsilon^2$ it adds $2^{-n}c^4c^{2(n-1)}\lvert\Pi_{n-1}v\rvert^2=c^2q^n\lvert\Pi_{n-1}v\rvert^2$.
4. $S_n(X)^{2^n}=a_n\bigl(1+\varepsilon^2v_n^{\mathsf T}(\mathbf 1-R_n)^{-1}v_n+O(\varepsilon^4)\bigr)$, which adds to the coefficient of $\varepsilon^2$ the amount $2^{-n}c^{2n}\lvert\Pi_nv\rvert^2+\cdots=q^n\lvert\Pi_nv\rvert^2+O(\lvert R\rvert^8)$.
5. For $j\ge3$, $\Pi_j=\Pi_3+O(\lvert R\rvert^8)$. Collecting terms gives $T_n$.
6. When $R$ is small, $R_j$ tends to zero, $v_j$ stays bounded, and the orbit of $X$ settles in slot $0$. $\log G(X)=\sum_j2^{-(j+1)}\log m_j$ converges uniformly, and its terms are analytic in $\varepsilon^2$.
7. $q<\tfrac12$, so both sequences $T_n$ are strictly decreasing in $n$, and both have the limit $1/(1-q)>1$; at $n=4$ they equal $1+c^2$ and $2$, respectively. ∎

### 4.2 The leading term

For small $\delta>0$ take

$$
v=(1,\,-c^2\delta,\,0),\qquad R=\delta\begin{pmatrix}2&1&0\\1&2&1\\0&1&2\end{pmatrix},\qquad
\dot v=(0,\,0,\,\tfrac12c^5\delta^2),\qquad \dot R=\begin{pmatrix}0&0&r\\0&0&0\\r&0&1\end{pmatrix},\quad r=-\tfrac12c^4(4-3c)\,\delta^2 .
$$

**Lemma 6 [exact; C5, C6].** For each $f$ in Lemma 5 ($T$ is the corresponding constant),

$$
\frac{d^2}{d\tau^2}f(v+\tau\dot v,R+\tau\dot R)\Big|_{\tau=0}=-\frac{c^{13}(1-c)}{32}\bigl(2P_0(c)+Tc\,P_1(c)\bigr)\,\delta^4+O(\delta^5),
$$

$$
P_0=8+22c-18c^2-33c^3+27c^4,\qquad P_1=-12+12c+20c^2-12c^3-33c^4+27c^5 ,
$$

and for $0<c<1$, $0\le T\le2$ the expression in parentheses is positive.

Proof. The first statement is a finite polynomial expansion: in $f$, the terms $O(\lvert R\rvert^8)$ still contain at least six factors of $R$ after two differentiations, so they are $O(\delta^6)$; the remaining terms are expanded one by one, and the lower powers of $\delta$ all cancel (C5). The expression in parentheses has degree one in $T$, so only the two ends need to be looked at. For $T=0$ it is $2P_0$, and for $T=2$ it is $2(P_0+cP_1)$. The Bernstein coefficients of $P_0$ are $8,\tfrac{27}2,16,\tfrac{29}4,6$, and those of $P_0+cP_1$ are $8,\tfrac{29}3,\tfrac{164}{15},\tfrac{223}{20},\tfrac{32}3,\tfrac{16}3,8$; all are positive (C6). ∎

Where this direction comes from: give $X_{01}$ the weight $\varepsilon$, and give $X_{12}$ and $X_{23}$ the weight $\delta$ each. In the second variation, every term with $X_{33}^2$ has to walk from slot $0$ to slot $3$ and back again, so it carries at least $\varepsilon^2\delta^4$. The coefficient at this order is a quadratic form in the paths from slot $0$ to slot $3$. It has a negative direction for every $c$; the one taken above is one with simple coefficients.

### 4.3 Proof of Theorem 4 [manual derivation; C3, C5, C6, C7]

For $\sigma=0,\pm1$, use $(v+\sigma\tau\dot v,\ R+\sigma\tau\dot R)$ to build $X_\sigma$; then $X_0=\tfrac12(X_++X_-)$. Write $\Delta F=F(X_+)+F(X_-)-2F(X_0)$. For $F$ homogeneous of degree one, $\Delta F<0$ says exactly that $F(X_++X_-)>F(X_+)+F(X_-)$.

*$G$ and $S_n$.* First choose $\delta$ so that the second derivative in Lemma 6 is negative; then choose a small $\tau$ so that $\Delta f<0$ and $R\pm\tau\dot R$ is positive definite; finally let $\varepsilon\to0$. $X_\sigma$ is positive definite, and $\Delta G=\varepsilon^2\Delta f+O(\varepsilon^4)<0$. The same holds for $S_n$.

*$N_n$, $n\ge4$.* The extra term $e_n(R)$ carries no factor $\varepsilon^2$, so the small quantities have to be chosen together: $\tau=\delta^3$, $\varepsilon^2=\delta^5$, $\delta\to0$. The smallest eigenvalue of $R-\varepsilon^2vv^{\mathsf T}$ is about $(2-\sqrt2)\delta$, so $X_\sigma$ is positive definite. Term by term:

- The terms with $e_n$: at the three points $R=O(\delta)$, and $2^n\ge16$, so they are $O(\delta^{16})$.
- $\Delta f_n=-C\tau^2\delta^4+O(\tau^2\delta^5)+O(\tau^4)=-C\delta^{10}+O(\delta^{11})$, where $C=\tfrac{c^{13}(1-c)}{32}(2P_0+T_ncP_1)>0$.
- $\Delta h_n=O(\tau^2)=O(\delta^6)$.

Together, $\Delta N_n=-C\delta^{15}+O(\delta^{16})<0$.

For more slots, pad with empty slots; $N_n$, $S_n$ and $G$ do not change. ∎

**Direct check [exact; C7].** For $c=\tfrac1{10},\dots,\tfrac9{10}$, take $\delta=10^{-2m}$, $\varepsilon=10^{-5m}$, $\tau=10^{-6m}$ ($m=4,3$ or $2$), and compute in integer arithmetic the excess for $N_4,\dots,N_8$ and $S_4,S_5,S_6$. It is always positive and differs from the leading term $C\varepsilon^2\tau^2\delta^4$ by less than $0.23\%$. The excess produced in this way is extremely small (relative values between $10^{-134}$ and $10^{-62}$); it serves only to check the derivation.

### 4.4 Rung 3

Lemma 5 does not cover $n=3$: there the omitted terms start at degree four ($A_2$), and $e_3$ has degree only eight. For rung 3 we use a different limit: add one more slot to $M$, and let its weight tend to zero. The symbols $\varepsilon$, $\nu$, $f$ and $g$ in this section are new and unrelated to those of Section 4.1.

Let $M$ be a positive definite matrix on $m$ slots such that after three beats the diagonal entry of slot $0$ is strictly the largest: $Q^3(M)_{00}>Q^3(M)_{kk}$ ($k\ne0$). Put

$$
X=\begin{pmatrix}M&hw\\hw^{\mathsf T}&z\end{pmatrix}.
$$

Write $A_0=D(M)$, $A_1=D(A_0^2)$, $A_2=D(A_1^2)$, $S=\Delta_0+u\mathbf 1$, $\Gamma_2=D(A_2\Delta_0+\Delta_0A_2)$, $\Gamma_1=D(A_1\Gamma_2+\Gamma_2A_1)$, and

$$
\begin{aligned}
B_0&=c^2\Gamma_1+c^4A_0\Gamma_2A_0+c^6A_0A_1SA_1A_0,\\
B_1&=c^4(\Gamma_2A_0+A_0\Gamma_2)+c^6(A_1SA_1A_0+A_0A_1SA_1),\\
B_2&=c^4\Gamma_2+c^6\bigl(A_1SA_1+A_0(SA_1+A_1S)A_0\bigr).
\end{aligned}
$$

**Lemma 10 [manual derivation; C10, C12].**

$$
p_3^{(0)}(X)=p_3^{(0)}(M)+uz^8+h^2\,w^{\mathsf T}\bigl(B_0+zB_1+z^2B_2+O(z^3)\bigr)w+O(h^4).
$$

If there is a $(v',v)$ with $q(v',v)=v'^{\mathsf T}B_0v'+2v'^{\mathsf T}B_1v+v^{\mathsf T}B_2v<0$, then $N_3$ is not subadditive on $m+1$ slots.

Proof. First the expansion. Replacing $h$ by $-h$ only flips the sign of the new slot, so only even powers of $h$ occur. Write $M_j=Q^j(M)$, and write the three blocks of $Q^j(X)$ as $M_j+h^2E_j$, $hw_j$ and $z^{2^j}+h^2\phi_j$, dropping higher orders. One beat gives

$$
w_{j+1}=c\,(A_j+z^{2^j})\,w_j,\qquad E_{j+1}=A_jD(E_j)+D(E_j)A_j+c^2w_jw_j^{\mathsf T},\qquad \phi_{j+1}=2z^{2^j}\phi_j+c^2\lvert w_j\rvert^2 .
$$

Put $\Gamma_3=\Delta_0$; then $\operatorname{Tr}(\Gamma_{j+1}E_{j+1})=\operatorname{Tr}(\Gamma_jE_j)+c^2w_j^{\mathsf T}\Gamma_{j+1}w_j$. So the coefficient of $h^2$ is

$$
\operatorname{Tr}(\Delta_0E_3)+u\phi_3=c^2\bigl(w_0^{\mathsf T}\Gamma_1w_0+w_1^{\mathsf T}\Gamma_2w_1+w_2^{\mathsf T}Sw_2\bigr)+O(z^4).
$$

Substituting $w_0=w$, $w_1=c(A_0+z)w$, $w_2=c^2(A_1+z^2)(A_0+z)w$ and expanding in $z$ gives $B_0,B_1,B_2$ as stated.

Now the counterexample. For $\sigma=0,\pm1$ take $h=\tau$, $z=(2+\sigma)\tau$, $w=v+\sigma\tau v'$ to obtain $X_\sigma$; then $X_0=\tfrac12(X_++X_-)$. For small $\tau$, $X_\sigma$ is positive definite, because $z$ is of first order in $\tau$ and $h^2w^{\mathsf T}M^{-1}w$ is of second order. As before, write $\Delta F=F(X_+)+F(X_-)-2F(X_0)$.

- The contribution of $h^2w^{\mathsf T}(\cdots)w$ is $2\tau^4q+O(\tau^5)$, and that of $uz^8$ is $O(\tau^8)$.
- The remaining terms are $h^4$ times a polynomial; the three points are at distance $O(\tau)$ from each other, so the contribution is $O(\tau^6)$.

So $\Delta p_3^{(0)}=2\tau^4q+O(\tau^5)$. Taking the eighth root adds only $O(\tau^6)$: $p_3^{(0)}(X_\sigma)-p_3^{(0)}(M)$ is $\tau^2$ times a quantity that differs by only $O(\tau)$ between the three points, so the second difference of its square is only $O(\tau^2)$. Near $M$, piece $0$ is the largest and $N_3=(p_3^{(0)})^{1/8}$, so $\Delta N_3=\tfrac14p_3^{(0)}(M)^{-7/8}q\,\tau^4+O(\tau^5)<0$. ∎

**Lemma 11 (four slots) [exact; C8, C9].** Take $m=3$ and

$$
M=\begin{pmatrix}1&\varepsilon&\mu\\\varepsilon&2\varepsilon^2&\varepsilon^2\\\mu&\varepsilon^2&2\varepsilon^2\end{pmatrix},\qquad \mu=-c\,\varepsilon^3+\nu\,\varepsilon^5 .
$$

In the matrix of $q$, which is $6\times6$, multiply the rows and columns in turn by $1,\varepsilon^{-1},\varepsilon^{-3},1,\varepsilon^{-1},\varepsilon^{-3}$. The determinant then equals $\varepsilon^4(l_2\nu^2+l_1\nu+l_0)+O(\varepsilon^5)$, where

$$
l_2=-4c^{42}(1-c)^6(1+c)(1+c^2)\,P_2(c),\qquad
l_1^2-4l_2l_0=4c^{88}(1-c)^{12}(1+c)^2(c^2-1)(9c^2+7)(4-c^2)^2\,P_3(c)\,P_4(c),
$$

$$
\begin{aligned}
P_2={}&56+32c+28c^2-520c^3-548c^4-1390c^5-944c^6-1395c^7\\
&-609c^8-693c^9-103c^{10}-145c^{11}+53c^{12}+3c^{13}+19c^{14}+12c^{15},\\
P_3={}&-8+48c+172c^2+712c^3+794c^4+1612c^5+1241c^6+1750c^7\\
&+950c^8+1062c^9+376c^{10}+378c^{11}+56c^{12}+70c^{13}+3c^{14},\\
P_4={}&-168-240c-740c^2+200c^3-262c^4+1172c^5+833c^6+1814c^7\\
&+1270c^8+1690c^9+776c^{10}+1070c^{11}+280c^{12}+378c^{13}+59c^{14}+60c^{15}.
\end{aligned}
$$

$P_4$ has only one root in $(0,1)$, namely $c_2=0.71071999481\dots$, and the polynomial is negative to the left of this root. For $0<c<c_2$ there is a $\nu$ with $l_2\nu^2+l_1\nu+l_0<0$:

- For $c\le\tfrac25$, $P_2>0$, so $l_2<0$; take $\lvert\nu\rvert$ large enough.
- For $\tfrac15\le c<c_2$, $P_3>0>P_4$, and $c^2-1<0$, so the discriminant is positive; the quadratic polynomial (when $l_2=0$, a nonconstant polynomial of degree one) takes negative values.

Hence for small $\varepsilon$ the determinant is negative and $q$ has a negative direction. $M$ is positive definite: after its rows and columns are multiplied by $1,\varepsilon^{-1},\varepsilon^{-1}$, it tends to $\left(\begin{smallmatrix}1&1&0\\1&2&1\\0&1&2\end{smallmatrix}\right)$. $Q^3(M)_{00}\to1$, and the other diagonal entries tend to zero.

**Lemma 12 (five slots) [manual derivation; determinant exact, C11].** Take $m=4$, $f=(1,s,s)$, $g=(-2s,1,1)$, so that $g$ is orthogonal to $f$, and

$$
M=\begin{pmatrix}ff^{\mathsf T}+\varepsilon\mathbf 1&\varepsilon g\\\varepsilon g^{\mathsf T}&10\,\varepsilon\end{pmatrix}.
$$

For every $\tfrac7{10}\le c<1$, when $s<1$ is close enough to $1$ and $\varepsilon$ is small enough, $M$ satisfies the conditions of Lemma 10, and $q$ has a negative direction.

Proof.

1. $M$ is positive definite. In the direction of $f$ it is about $\lvert f\rvert^2$; in the directions orthogonal to $f$ it is $\varepsilon$ times $\left(\begin{smallmatrix}\mathbf 1&g\\g^{\mathsf T}&10\end{smallmatrix}\right)$, and $\lvert g\rvert^2=4s^2+2\le6<10$.
2. $q$ has a negative direction. For $v$ and $v'$ take vectors that are symmetric in slots $1$ and $2$, and write their coordinate on the fourth slot as a multiple of $\varepsilon^{-1}$. As $\varepsilon\to0$, $q$ has a limit, a quadratic form in six variables whose coefficients are polynomials in $c$ and $s$. At $s=1$ its determinant is $c^{33}(1-c)^9R(c)$, where $R$ is a polynomial of degree $48$ with integer coefficients; on $[\tfrac7{10},1]$ its $49$ Bernstein coefficients are all negative (C11). So at $s=1$ the limiting quadratic form has a negative direction, and by continuity the same is true when $s$ is close to $1$ and $\varepsilon$ is small.
3. Slot $0$ is the largest. As $\varepsilon\to0$, only the orbit of $ff^{\mathsf T}$ matters. It is invariant under exchanging slots $1$ and $2$; write $x=X_{00}$, $y=X_{11}$, $a=X_{01}$, $b=X_{12}$. At the start $x>y$, $a\ge b\ge0$ and $x-y\ge a-b$ (that is, $1-s^2\ge s-s^2$). Every beat preserves these three:
   $$
   x'-y'=(x-y)(x+y)+c^2(a-b)(a+b)>0,\qquad a'-b'=ca(x-y)+c(2y-ca)(a-b)\ge c(a-b)\bigl((1-c)a+2y\bigr)\ge0 ;
   $$
   then, with $2a\le x+y$ (positive semidefinite) and $2y\le x+y$,
   $$
   (x'-y')-(a'-b')=(x-y)(x+y-ca)+(a-b)\bigl(c^2(2a+b)-2cy\bigr)\ge(a-b)\,a\,(2-3c+2c^2)\ge0 .
   $$
   So after three beats $x>y$, while the diagonal entry of the fourth slot tends to zero. ∎

**Proof of Theorem 7 [manual derivation].** Four slots, $c<c_2$: Lemma 10 and Lemma 11. Five or more slots: for $c<c_2$, pad the counterexample on four slots with empty slots; for $c\ge\tfrac7{10}$, use Lemma 10 and Lemma 12, and pad with empty slots again. Since $\tfrac7{10}<c_2$, the two ranges cover $(0,1)$. ∎

**Direct check [exact; C10, C12].** Pairs of integer matrices were built by these two constructions, and $N_3(X_1+X_2)>N_3(X_1)+N_3(X_2)$ was checked for them in integer arithmetic: on four slots at $c=\tfrac1{20},\tfrac1{10},\tfrac15,\tfrac3{10},\tfrac25,\tfrac12,\tfrac35,\tfrac7{10}$, and on five slots at $c=\tfrac34,\tfrac45,\tfrac9{10},\tfrac{19}{20},\tfrac{99}{100}$. The excess is tiny (relative values between $10^{-137}$ and $10^{-48}$). Four of these pairs (four slots at $c=\tfrac12,\tfrac7{10}$, five slots at $c=\tfrac9{10},\tfrac{99}{100}$) and the pair on five slots in Section 4.5 were also recomputed by a floating-point program with four hundred and twenty digits, and the relative excesses agree (the matrices come from the checking program; the evaluation was written separately).

**Four slots, $c\ge c_2$ [floating point].** Only the limit of Lemma 10 was examined: $542$ matrices $M$ were taken, and for each one the minimum was taken over the coupling direction of the third slot. At $c=0.5,0.6,0.7,0.71$ there were $92,72,44,9$ matrices $M$, respectively, for which $q$ has a negative direction; at $c=0.75$ and $c=0.9$ there was none. Perhaps $c_2$ is exactly the boundary for four slots. This is not proved; the states in which all four slots carry weight have not been sorted out.

### 4.5 Concrete examples

The excesses constructed above are too small. The following examples have shorter numbers.

Take $c=\tfrac17$ and

$$
X_1=\begin{pmatrix}3000000000&200000000&-500000000&50001\\200000000&100000000&0&-3503550\\-500000000&0&100000000&2001420\\50001&-3503550&2001420&12000000\end{pmatrix},
$$

$$
X_2=\begin{pmatrix}3000000000&200000000&-500000000&49999\\200000000&100000000&0&-3496450\\-500000000&0&100000000&1998580\\49999&-3496450&1998580&4000000\end{pmatrix}.
$$

For every $n\ge3$ this pair refutes the subadditivity of $N_n$, and it also refutes that of $G$ [exact; C1]:

1. Both matrices are positive definite (all pivots are positive).
2. For $n=3,\dots,12$, $N_n(X_1+X_2)>N_n(X_1)+N_n(X_2)$. $b^{2\cdot2^n}p_n$ ($c=a/b$) is an integer, and the inequality is checked with upper and lower bounds from integer roots. The relative excess is, at $n=3$, $1.457\times10^{-23}$; at $n=4$, $1.558\times10^{-22}$; and for $n\ge5$, $1.559\times10^{-22}$.
3. All $n\ge12$ are covered at once: $N_n(X_1)+N_n(X_2)\le N_{12}(X_1)+N_{12}(X_2)<\bigl(\max_k Q^{12}(X_1+X_2)_{kk}\bigr)^{1/4096}\le G(X_1+X_2)\le N_n(X_1+X_2)$. The strict inequality in the middle is checked exactly.

An example with a somewhat larger relative excess, at $c=\tfrac35$ (C2):

$$
\begin{pmatrix}10&4&4&-8\\4&11&-5&1\\4&-5&11&1\\-8&1&1&20\end{pmatrix},\qquad
\begin{pmatrix}10&4&4&-8\\4&5&5&1\\4&5&5&1\\-8&1&1&20\end{pmatrix}.
$$

It is a counterexample for every $n\ge5$ and for $G$; the relative excess at $n=5$ is about $1.9\times10^{-8}$, and for $n\ge7$ and for $G$ it is about $2.3\times10^{-8}$ (exact rational computation); for $n\le4$ it is not a counterexample.

A pair on five slots that refutes the subadditivity of $N_3$, at $c=\tfrac34$ (C13). The two matrices differ only in the last row and the last column, and the relative excess is $4.141\times10^{-23}$. The first one is

$$
\begin{pmatrix}79953774609&78816297408&78816297408&-164952496&345495\\78816297408&78319296391&78019024646&83441187&-174122\\78816297408&78019024646&78319296391&83441187&-174122\\-164952496&83441187&83441187&370833805&135062680\\345495&-174122&-174122&135062680&270242473\end{pmatrix},
$$

and the last row of the second one is $(345438,\,-174092,\,-174092,\,134562223,\,91735258)$.

**Why this was not found before.** The relative excess is always small: the largest found on four slots is about $3\times10^{-8}$ [floating point], and on six and seven slots there are examples with about $4\times10^{-8}$ and $6\times10^{-8}$. The thirty thousand pairs of random matrices and the sixty hill-climbing searches in the book do not reach effects this small. The same goes for the book's random test with forty thousand pairs for $n=3,4,5$.

## 5. $N_3$ on three slots

### 5.1 Reduction to the nonnegativity of a quadratic form

**Lemma 7 [manual derivation].** Let $p>0$ be a twice differentiable function that is homogeneous of degree $m$, with $m>1$. Then at every point, $\nabla^2(p^{1/m})\succeq0$ is equivalent to $\nabla^2p\succeq0$.

Proof. Write $N=p^{1/m}$. $\nabla^2p=mN^{m-1}\nabla^2N+m(m-1)N^{m-2}\nabla N\nabla N^{\mathsf T}$, so the left condition implies the right one. Conversely, let $H=\nabla^2p\succeq0$. Euler's identity gives $HX=(m-1)\nabla p$ and $X^{\mathsf T}HX=m(m-1)p$. The Cauchy–Schwarz inequality gives $(\nabla p\cdot Y)^2\le\frac{m}{m-1}\,p\,Y^{\mathsf T}HY$. Substituting,

$$
Y^{\mathsf T}\nabla^2(p^{1/m})Y=\tfrac1m p^{1/m-2}\left(p\,Y^{\mathsf T}HY-\tfrac{m-1}m(\nabla p\cdot Y)^2\right)\ge0 .\qquad∎
$$

So it is enough to prove that the second variation of $p_3^{(k)}$ is nonnegative in the interior of $C_3$. After reordering the slots, let $k=1$ and $\Delta=\operatorname{diag}(1,u,u)=\operatorname{diag}(d_1,d_2,d_3)$.

Along $X+tX'$ write $T=D(X')$, which can be any symmetric matrix. Write

$$
A=D(X),\quad g=A^2,\quad B=D(g),\quad B'=D(AT+TA),\quad R'=D(BB'+B'B),
$$

$$
G_1=K\circ B^2,\quad K_{jj}=2d_j,\ K_{jl}=u(d_j+d_l),\qquad G_2=D(G_1B+BG_1).
$$

**Lemma 8 [manual derivation; D1].** $\tfrac12\dfrac{d^2}{dt^2}p_3=F(T):=\operatorname{Tr}(G_2T^2)+\operatorname{Tr}(G_1B'^2)+\operatorname{Tr}(\Delta R'^2)$.

Proof. $X_1=A^2$, $X_1'=AT+TA$, $X_1''=2T^2$. $X_2=B^2$, $X_2'=BB'+B'B$, $X_2''=2B'^2+BB''+B''B$, $B''=2D(T^2)$. Write $R=D(X_2)$; then $p_3=\operatorname{Tr}(\Delta R^2)$, $p_3''=2\operatorname{Tr}(\Delta R'^2)+\operatorname{Tr}((\Delta R+R\Delta)R'')$, $R''=D(X_2'')$. $D(\Delta R+R\Delta)=K\circ B^2=G_1$. So the second term is $2\operatorname{Tr}(G_1B'^2)+\operatorname{Tr}((G_1B+BG_1)B'')=2\operatorname{Tr}(G_1B'^2)+2\operatorname{Tr}(G_2T^2)$. ∎

$K$ is positive definite (book; D2): $\sum K_{jl}x_jx_l=2u(1-u)\lvert x\rvert^2+\alpha^2+\beta^2+(\alpha+\beta)^2$, where $\alpha=(1-u)x_1$ and $\beta=u\sum x_j$. By the Schur product theorem, $G_1\succeq0$. So the last two terms of $F$ are nonnegative.

- If $G_2\succeq0$, then $F\ge0$, and we are done.
- $G_2$ is the value of $\nabla p_2$ at $Q(X)$. It is known that on three slots it can fail to be positive semidefinite (the example at $c=\tfrac1{20}$ in the book). The second term then has to make up for it.

$G_2$ depends only on the positive definite matrix $g$ and on $c$, and it is a cubic polynomial in the entries of $g$. Below, all $g$ are divided into several classes. In every class except the last, $G_2\succ0$; in the last class the corrected matrix satisfies $\hat G_2\succ0$.

### 5.2 The classification [manual derivation; D3]

Write $p_i=g_{ii}$. We may flip the signs of slots, exchange slots 2 and 3, and multiply $g$ by a positive number; none of this affects whether $G_2$ is positive semidefinite. $F$ is continuous, so it is enough to consider the matrices with $g_{12}g_{13}g_{23}\ne0$ for which none of the strict inequalities below becomes an equality; these $g$ are dense, because $X\mapsto D(X)^2$ is a local diffeomorphism at positive definite points.

**(i) $g_{12}g_{13}g_{23}>0$.** After flipping signs, all $g_{ij}>0$. Put $c_i=g_{jk}p_i-g_{ij}g_{ik}$. At most one $c_i<0$: if $c_i,c_j<0$, multiplying gives $p_ip_j<g_{ij}^2$, which contradicts positive definiteness.

- `star`: all $c_i\ge0$. Put $r_i^2=g_{ij}g_{ik}/g_{jk}\le p_i$; then $r_ir_j=g_{ij}$. $g=rr^{\mathsf T}+\operatorname{diag}(e)$ with $e\ge0$. Normalize so that $r_1=1$.
- `chain1`, `chain2`: some $c_S<0$. Order the three slots as $(P,S,T)$, normalize so that $p_P=1$, and take the Cholesky factorization $g=LL^{\mathsf T}$,
  $$
  L=\begin{pmatrix}1&0&0\\y_1(a+w)&y_1&0\\y_2a&y_2&z\end{pmatrix}.
  $$
  Then $c_P=y_1y_2>0$ and $c_S=-y_1^2y_2w$, so the parameters $y_1,y_2,z,a,w>0$ describe exactly those with $c_S<0$ among the matrices $g$. $P$ and $T$ play symmetric roles. If slot 1 is $S$, take $P=2$ (`chain2`); if slot 1 is not $S$, use the exchange of 2 and 3 to assume $S=2$, and take $P=1$ (`chain1`).

**(ii) $g_{12}g_{13}g_{23}<0$, $c\ge\tfrac15$.** After flipping signs, all off-diagonal entries are negative. $g$ is positive definite with negative off-diagonal entries, so the entries of $g^{-1}$ are positive. Take $r=g^{-1}e_1$ and normalize so that $r_1=1$; then $gr=\varepsilon e_1$ with $\varepsilon>0$, and

$$
g=\sum_k\mu_k(r_je_i-r_ie_j)(r_je_i-r_ie_j)^{\mathsf T}+\varepsilon E_{11},\qquad\mu_k=-\frac{g_{ij}}{r_ir_j}>0
$$

($\{i,j,k\}=\{1,2,3\}$). Using the exchange of 2 and 3, assume $\mu_2\le\mu_3$. The position of $\mu_1$ gives three classes: `o123` ($\mu_1\le\mu_2\le\mu_3$), `o213` ($\mu_2\le\mu_1\le\mu_3$), `o231` ($\mu_2\le\mu_3\le\mu_1$). The differences between neighboring $\mu$ are taken as parameters.

**(iii) $g_{12}g_{13}g_{23}<0$, $c\le\tfrac15$.** Normalize so that $p_1=1$, flip signs so that $g_{12},g_{13}>0>g_{23}$, and write $\lvert g_{ij}\rvert=x_{ij}\sqrt{p_ip_j}$ with $0<x_{ij}<1$.

- `regB`: $\max(p_2,p_3)\ge2c$. Using the exchange, assume $p_2=2c+x_1$ with $x_1\ge0$.
- `regA`: $p_2,p_3\le2c$.

### 5.3 Determinant certificates [exact; D4]

In every class the parameters are positive numbers or numbers in $(0,1)$, and the parameter domain is a connected open set. $c$ is parametrized as well: (i) $c=v/(1+v)$; (ii) $c=(\tfrac15+v)/(1+v)$; (iii) $c=w/5$.

**Inertia.** After a diagonal scaling, the entries of $G_2$ are polynomials in the parameters. If $\det G_2>0$ holds on the whole domain, the number of negative eigenvalues is constant on the domain. So it is enough to check positive definiteness at one point; the matrix is then positive definite on the whole domain.

**Coefficient certificates.** Write $\det G_2$ (multiplied by a power of $1+v$, with the common monomial factor canceled) as a polynomial $f$. A monomial $x^\beta$ with a negative coefficient is covered by two monomials with positive coefficients:

$$
s_if_i\,x^{\alpha_i}+s_jf_j\,x^{\alpha_j}\ \ge\ 2\sqrt{s_is_jf_if_j}\;x^{(\alpha_i+\alpha_j)/2}\ \ge\ 2\sqrt{s_is_jf_if_j}\;x^\beta .
$$

The second step requires, for positive parameters, $\alpha_i+\alpha_j=2\beta$ and, for parameters in $(0,1)$, $\alpha_i+\alpha_j\le2\beta$. The shares $s$ are rational numbers, and the total share of each positive monomial is at most $1$. If all negative terms are covered and at least one positive monomial has something left over, then $f>0$.

The shares were found by linear programming and are stored in the data file [replay/weight-ladder-slots-certificate.json](replay/weight-ladder-slots-certificate.json). The checking program rebuilds the polynomials itself, checks every inequality in integer arithmetic, and then, at random rational points, compares the polynomials with the determinants of the directly computed matrices.

| Class | Terms | Negative terms | Pairs |
| --- | --- | --- | --- |
| `star` | 9374 | 51 | 97 |
| `chain1` | 34211 | 40 | 123 |
| `chain2` | 35488 | 58 | 94 |
| `o123` | 95838 | 159 | 222 |
| `o213` | 98489 | 645 | 980 |
| `o231` | 104998 | 275 | 400 |
| `regB` (after division by $p_2$) | 4409 | 2316 | 2337 |
| `regA` ($\hat G_2$, multiplied by 10) | 2580 | 1306 | 1320 |

All eight classes pass. In the first seven classes $G_2\succ0$, so $F\ge0$.

### 5.4 Region A [manual derivation; D5, D6]

Here $c\le\tfrac15$, $p_1=1$, $p_2,p_3\le2c\le\tfrac25$, $g_{12},g_{13}>0>g_{23}$. Put

$$
\hat G_2=G_2-2u^2k_2E_{11}+u^2k_3g_{12}g_{13}(e_2e_3^{\mathsf T}+e_3e_2^{\mathsf T}),\qquad k_2=3,\quad k_3=\tfrac7{10}.
$$

**Lemma 9.** $F(T)\ge\operatorname{Tr}(\hat G_2T^2)$.

So the certificate for `regA` ($\hat G_2\succ0$) gives $F\ge0$. We now prove Lemma 9. Write $a_j$ and $t_j$ for the columns of $A$ and $T$ with index $j$, and $(t_j)_1$ for the first component of $t_j$.

*First step: a lower bound for the second term.* $K-\kappa E_{11}\succeq0$ holds for $\kappa=2-u-u^2$ (Schur complement: $2-\kappa=u^2(1+u)^2\cdot\frac{2}{2u+2u^2}=u(1+u)$). By the Schur product theorem, $G_1\succeq\kappa(B^2)_{11}E_{11}$, and $(B^2)_{11}\ge g_{11}^2=1$. Write $L=AT+TA$; then $\lvert B'e_1\rvert^2\ge u\lvert Le_1\rvert^2$. So

$$
\operatorname{Tr}(G_1B'^2)\ge\kappa u\lvert Le_1\rvert^2,\qquad(Le_1)_j=a_1\cdot t_j+a_j\cdot t_1 .
$$

*Second step: splitting.* For $0\le\eta<1$, $(x+y)^2\ge\eta x^2-\frac\eta{1-\eta}y^2$. For column $j$ take $\eta_j=u$ or $0$, to be decided below. $\sum_j(a_j\cdot t_1)^2=t_1^{\mathsf T}gt_1\le P\lvert t_1\rvert^2$ with $P=\operatorname{Tr}g\le1+4c\le\tfrac95$, and $\lvert t_1\rvert^2=\sum_j(t_j)_1^2$. So

$$
\lvert Le_1\rvert^2\ge\sum_j\left(\eta_j(a_1\cdot t_j)^2-\frac{uP}{1-u}(t_j)_1^2\right).
$$

*Third step: a sign lemma.* If $A\succ0$, $g=A^2$ and $g_{12},g_{13}>0>g_{23}$, then $A_{12},A_{13}>0>A_{23}$, and moreover $A_{12}\ge\dfrac{g_{12}}{A_{11}+A_{22}}$ and $A_{13}\ge\dfrac{g_{13}}{A_{11}+A_{33}}$.

Proof. Write $s_1=A_{22}+A_{33}$, $s_2=A_{11}+A_{33}$, $s_3=A_{11}+A_{22}$. Then $g_{12}=s_3A_{12}+A_{13}A_{23}$, $g_{13}=s_2A_{13}+A_{12}A_{23}$, $g_{23}=s_1A_{23}+A_{12}A_{13}$.

- If $A_{12},A_{13}\le0$: $g_{12}>0$ gives $A_{13}A_{23}>s_3\lvert A_{12}\rvert$, and $g_{13}>0$ gives $A_{12}A_{23}>s_2\lvert A_{13}\rvert$. So neither of the two is zero, and multiplying gives $A_{23}^2>s_2s_3\ge A_{22}A_{33}$, which contradicts positive definiteness.
- If $A_{12}>0\ge A_{13}$: $g_{13}>0$ gives $A_{23}>0$ and $A_{12}A_{23}>s_2\lvert A_{13}\rvert$; $g_{23}<0$ gives $s_1A_{23}<A_{12}\lvert A_{13}\rvert$. Together, $A_{12}^2>s_1s_2\ge A_{11}A_{22}$, a contradiction. The case $A_{13}>0\ge A_{12}$ is the same.
- So $A_{12},A_{13}>0$. $g_{23}<0$ gives $A_{23}<0$. Hence $s_3A_{12}=g_{12}-A_{13}A_{23}>g_{12}$ and $s_2A_{13}>g_{13}$.

*Fourth step: comparison column by column.* Fix a column $t=(t_1,t_2,t_3)$ and write $Y=g_{12}t_2$, $Z=g_{13}t_3$. We have to prove

$$
\tfrac12\kappa u\left(\eta(a_1\cdot t)^2-\frac{uP}{1-u}t_1^2\right)\ \ge\ -u^2k_2t_1^2+u^2k_3YZ .
$$

Sum over the columns and multiply by $2$: the left side is then at most $\operatorname{Tr}(G_1B'^2)$ and the right side is $\operatorname{Tr}((\hat G_2-G_2)T^2)$, which proves Lemma 9.

- When $YZ<0$, take $\eta=0$. The right side is at most $-u^2k_2t_1^2$, and $\tfrac12\kappa\frac P{1-u}\le\frac{1.8}{0.96}<3$.
- When $YZ\ge0$, take $\eta=u$. $a_1\cdot t=A_{11}t_1+\sigma$ with $\sigma=A_{12}t_2+A_{13}t_3$. $(a_1\cdot t)^2\ge\tfrac12\sigma^2-A_{11}^2t_1^2$, and $A_{11}^2\le g_{11}=1$. $t_2t_3\ge0$, so $\sigma^2\ge4A_{12}A_{13}t_2t_3\ge\dfrac{4YZ}{s_2s_3}$. Moreover $A_{11}\le1$, $A_{22}\le\sqrt{g_{22}}\le\sqrt{2/5}$, and the same holds for $A_{33}$, so $s_2s_3\le(1+\sqrt{2/5})^2\le2.665$. $\kappa\ge2-\tfrac1{25}-\tfrac1{625}=1.9584$. Hence the left side divided by $u^2$ is at least
  $$
  \frac{\kappa}{2.665}YZ-\tfrac12\kappa\left(1+\frac P{1-u}\right)t_1^2\ \ge\ 0.7YZ-3t_1^2 ,
  $$
  because $1.9584/2.665>0.734$ and $1+\frac{1.8}{0.96}=2.875$. ∎

Without the correction ($k_2=k_3=0$), the polynomial of `regA` has negative terms that admit no pair at all (F2). This agrees with the fact that $G_2$ can fail there.

### 5.5 Conclusion

**Proof of Theorem 3.** By Sections 5.2 to 5.4, $F(T)\ge0$ holds for a dense set of $X\succ0$, for every $T$ and, on the part of $(0,1)$ where $c\ne\tfrac15$, for every $c$; by continuity it also holds for every $X\succeq0$ and for $c=\tfrac15$. By Lemma 7, $N_3^{(1)}$ is convex in the interior of $C_3$, and by continuity it is convex on $C_3$. Reordering the slots, every $N_3^{(k)}$ is convex. $N_3$ is their maximum; it is convex and homogeneous of degree one, hence subadditive. ∎

Supporting evidence [exact]: at the failure point at $c=\tfrac1{20}$ in the book and near it, at random points of region A, and at general random points, 297 rational points in all, the matrix of $F$, which is $6\times6$, is positive semidefinite (D7, D8); 300 random pairs of integer matrices gave no violation of the subadditivity of $N_3$ (D9).

## 6. The example in the book

Take $\rho=\tfrac1{23}\begin{pmatrix}9&6&3\\6&4&2\\3&2&10\end{pmatrix}$ and look at the third slot: $\rho_{33}=\tfrac{10}{23}$, $R=\tfrac1{23}\begin{pmatrix}9&6\\6&4\end{pmatrix}$.

The values of $c$ covered by the criterion of each rung [exact; E2, E3] (the coefficients of $p_n$ in powers of $c^2$ are all positive, so each rung has exactly one threshold):

| Rung | Threshold |
| --- | --- |
| $N_1$ | between $0.5497$ and $0.5498$ |
| $N_2$ | between $0.5885$ and $0.5886$ |
| $N_3$ | between $0.6021$ and $0.6022$ |
| $N_4$ | between $0.6052$ and $0.6053$ |
| $N_5$ | between $0.6058$ and $0.6059$ |
| $N_6$, $G$ | between $0.6059$ and $0.6060$ |

The threshold of $G$ is about $0.605938$ [floating point].

The actual winner [exact; E4, E5]: at $c=0.6426$ the third slot holds more than half of the weight after beat 11, and the orbit settles in the third slot; at $c=0.6427$ the first slot holds more than half after beat 10, and the orbit settles in the first slot. The switch is at about $0.642621$ [floating point]. At $c=0.6426$ we have $\rho_{33}<G(R)$ (E5), and yet the third slot wins, thanks to its coherence with the other slots. So $\rho_{ii}>G(R)$ is not a necessary condition.

## 7. What is not settled

- On three slots, whether $N_n$ ($n\ge4$) and $G$ are subadditive. No counterexample was found [floating point]: for each value $n=4,5,6,8$, a total of $12$ million random points (a matrix and $c$) was taken, followed by $100$ rounds of hill climbing from the points closest to failure; and in the limit where the weight of one slot tends to zero, for each value $n=2,\dots,8$, a total of $1.5$ million points was taken. The Hessian of the active piece $p_n^{(k)}$ never had a negative eigenvalue. During the climbs $c$ was varied as well, and every climb ran to one of the two ends of the range: for $n=4,5$ all stopped at $c<0.1$; for $n=6$, 68 climbs and for $n=8$, 288 climbs stopped at the upper limit $c=0.99$ (out of 300 each). The smallest value found is about $3\times10^{-8}$, at the lower limit $c=0.003$. When the weight of one slot tends to zero, the $M$ of Lemma 10 has only two parameters; seven-hundred-digit arithmetic on a grid that is logarithmic in both of them was used for $n=3,4,5,6,8$ and fourteen values from $c=0.01$ to $0.99$. After $v'$ is eliminated, a $2\times2$ matrix remains; the ratio of its determinant to the product of its diagonal entries is, for $c\le0.2$, at least $c$ and, for $c\ge0.3$, at least $0.33$, far from zero. In the kind of limit used in Section 4.1 (one slot dominates and the others form a weak chain), the leading term on three slots is positive definite for both $G$ and $N_4$ (computed separately with sympy and not included in the checking program), so that construction cannot refute subadditivity on three slots.
- On four slots with $c_2\le c<1$, whether $N_3$ is subadditive (Section 4.4).
- For every $c$, $S_n$ has been decided only on four or more slots with $n\ge4$ (Theorem 4). $S_1$ and $S_2$ are norms (book); $S_3$ is not subadditive on four slots at $c=\tfrac12,\tfrac45,\tfrac{19}{20},\tfrac{99}{100}$ [exact, by the second reader; the program is not archived]; the other values of $c$, and $S_n$ ($n\ge3$) on three or fewer slots, were not considered.
- With coherence, which states have $\rho_{ii}\le G(R)$ although slot $i$ still wins.
- For a general dephasing matrix, whether $\rho_{ii}>G(R)$ is still a sufficient condition (see Section 2.5).

Dead ends, written down so that nobody has to walk them again.

- Adding weights to Lemma 1: $\operatorname{Tr}\bigl(D(A)^s\,D(M)^2\bigr)\le\operatorname{Tr}\bigl(D(A^2)^{1+s/2}\,\Omega^2\bigr)$ has counterexamples when $s\ge1$ [floating point].
- Using the operator norm in place of $s(X)$: the product $\prod_j\lambda_{\max}(D(X_j))$ is compared with $G^{2^n-1}$ and exceeds it when $n\ge7$ [floating point].
- Proving $\nabla p_n\succeq0$ rung by rung on three slots: it already fails at $n=2$ (the example at $c=\tfrac1{20}$ in the book).

## 8. Replay

[replay/weight-ladder-slots-certificate.py](replay/weight-ladder-slots-certificate.py) uses only the Python standard library and reads the `.json` file of the same name in the same directory (if the names change, change both together; the program itself needs no edit). From the repository root:

~~~sh
python3 -B experiments/quantum-geometry/replay/weight-ladder-slots-certificate.py
python3 -B experiments/quantum-geometry/replay/weight-ladder-slots-certificate.py D
~~~

The first command runs everything, 72 checks, in one to three minutes. The second runs only one part (A two slots, B the criterion, C four or more slots, D three slots, E the example, F break tests). Each check prints one line. The last line is `all checks passed`; if a check fails, the program stops, and the exit status is 1.
