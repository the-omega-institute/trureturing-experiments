# Subadditivity of the weight ladder $N_n$

**Later results.** [weight-ladder-slots.md](weight-ladder-slots.md) proves a criterion that does not need subadditivity and decides several of the cases that this note calls open.

Appendix J.3 of *Geometric Intuition of Quantum Computing*, in the passage "A ladder of criteria", proves that $\rho_{ii}>N(R)$ forces the orbit into slot $i$ whenever $N$ is homogeneous, subadditive and satisfies two further conditions, and it leaves open whether the rungs $N_n$ with $n\ge3$ are subadditive. This note proves the first open case, $N_3$ on matrices that occupy two slots, records exact examples that stop the same argument in higher dimension, and states what remains open.

Evidence tags used below:

- **[derivation]**: a complete written argument is given in this note.
- **[exact]**: exact rational or integer arithmetic, done by `weight-ladder-subadditivity-certificate.py` (standard library only).
- **[float]**: floating-point evidence only (double precision or `mpmath` with the stated number of digits). It proves nothing. The exploratory scripts behind these items are not archived.
- **[sampled]**: an exact test at finitely many rational points, done by the program with `--samples`. It is evidence for the general statement, not a proof of it.
- **[unchecked]**: not checked.

No literature was consulted. The tools used are standard facts: the Cauchy–Schwarz inequality for the trace inner product, the Schur product theorem, Euler's identity for homogeneous functions, and the nonnegativity of Bernstein basis polynomials on $[0,1]$.

## 1. Setting and questions

Fix $0<\eta<1$ and put $c=1-\eta$. $D(M)$ multiplies the off-diagonal entries of a real symmetric matrix $M$ by $c$. It is self-adjoint for the pairing $\langle X,Y\rangle=\operatorname{Tr}(XY)$. Put $Q(M)=D(M)^2$.

For a slot $k$ let $d_j=c^2+(1-c^2)\delta_{jk}$, $\Delta_k=\operatorname{diag}(d)$ and

$$
\ell_k(M)=\operatorname{Tr}(\Delta_k M)=c^2\operatorname{Tr}M+(1-c^2)M_{kk}.
$$

On positive semidefinite (PSD) matrices $\mu=\max_k\ell_k$. Define the pieces

$$
p^{(k)}_n=\ell_k\circ Q^n,\qquad N^{(k)}_n=\bigl(p^{(k)}_n\bigr)^{1/2^n},\qquad N_n=\max_k N^{(k)}_n=\mu(Q^n(\cdot))^{1/2^n}.
$$

$C$ denotes the cone of real symmetric PSD $d\times d$ matrices. $N_n$ is positively 1-homogeneous, so on $C$ subadditivity, convexity and midpoint convexity are equivalent. A function $F$ on $C$ is called *monotone* on a set $S$ if its gradient is PSD at every point of $S$. For a smooth $F$ this is the same as $F(X)\le F(X+E)$ for all small PSD $E$.

Zero padding changes nothing: $Q(X\oplus0)=Q(X)\oplus0$ and $\mu(X\oplus0)=\mu(X)$. A statement about $d\times d$ matrices therefore also covers larger matrices supported on $d$ fixed slots, and a counterexample in dimension $d$ is a counterexample in every larger dimension.

- **Q1.** For $n\ge3$, $d\le7$ and every $\eta\in(0,1)$, is $N_n$ subadditive on $C$?
- **Q2.** Is $G=\lim_n N_n$ subadditive? If every $N_n$ is subadditive, then so is $G$, because a pointwise limit of convex functions is convex. A counterexample to Q1 for a single $n$ would not settle Q2.

## 2. Results

| | Statement | Evidence |
|---|---|---|
| L | Squaring lemma (Section 3) | [derivation] |
| T1 | For every $d$, $c\in(0,1)$ and slot $k$: $N^{(k)}_1$ and $N^{(k)}_2$ are convex on $C$, and $\nabla p^{(k)}_1(X)=K\circ X\succeq0$ for $X\succeq0$ with an explicit positive definite $K$. This reproves the subadditivity of $N_1$ and $N_2$ and shows that $N_1$ is monotone on $C$. | [derivation]; [exact] sanity check of $K\succ0$ |
| T2 | $d=2$, every $c$, both slots: $\nabla p^{(k)}_2(X)\succeq0$ for every $2\times2$ PSD $X$. | [exact] polynomial certificate, Part 1 |
| C1 | **$d=2$, every $\eta\in(0,1)$: $N_3$ is subadditive on $2\times2$ PSD matrices.** Each piece $N^{(k)}_3$ is convex. Hence $N_3$ is subadditive on matrices supported on two fixed slots, in every dimension. | [derivation] from L, T1, T2 |
| C2 | The appendix's three-slot example (slot 3, $a=\tfrac{10}{23}$, $R=\tfrac1{23}\bigl(\begin{smallmatrix}9&6\\6&4\end{smallmatrix}\bigr)$) satisfies $\rho_{33}>N_3(R)$ exactly for $c<c_3$, with $0.6021<c_3<0.6022$. Since $\rho$ occupies three slots, the ladder theorem applies with $N=N_3$, and slot 3 provably wins for $c<0.6021$. Previously this was proved only up to $c<0.5885$ (via $N_2$). | [derivation] + [exact], Part 5 |
| O1 | $d=4$, $c=\tfrac15$: $N_2$ is **not** monotone at an explicit point of $Q(C)$. By zero padding the same holds for every $d\ge4$. | [exact], Part 3, W1 |
| O2 | $d=3$, $c=\tfrac{21}{50}$: $N_3$ is **not** monotone at an explicit point of $Q(C)$. By zero padding the same holds for every $d\ge3$. | [exact], Part 3, W2 |
| E1 | $d=3$: $\nabla p^{(k)}_2\succeq0$ on $C$ for every $k$. **False**: at $c=\tfrac1{20}$ it fails at an explicit point of $Q(C)$, so L cannot give $N_3$ for $d=3$. The floating-point scans and the 3000 exact random points did not reach the failure region. | [exact], [supplement](weight-ladder-three-slot-gradient.md) |
| E2 | $d=2$: $\nabla p^{(k)}_n\succeq0$ on $C$ for $n=2,\dots,12$. If true for all $n$, $N_n$ would be subadditive for all $n$, and so would $G$, for $d=2$. | [float], 40 digits; [sampled] for $n=3,\dots,6$ |
| E3 | No counterexample was found to the convexity of $N_3$ ($d=2,3,4,5,7$), $N_4$ or $N_6$ ($d=2$), or $G$ near the centre. | [float] |

O1, O2 and the witness against E1 say only that the hypothesis of the squaring lemma fails. They are not counterexamples to subadditivity. Subadditivity of $N_3$ for $d\ge3$, of $N_n$ for $n\ge4$, and of $G$ remain open.

## 3. The squaring lemma [derivation]

**Lemma.** Let $U\supset C\setminus\{0\}$ be open and let $F:U\to(0,\infty)$ be $C^2$ and positively 1-homogeneous. Suppose that at every $Y\in Q(C)\setminus\{0\}$

1. $D^2F(Y)[L,L]\ge0$ for every symmetric $L$, and
2. $\Omega=\nabla F(Y)\succeq0$.

Then $R\mapsto F(Q(R))^{1/2}$ is convex on $C$.

*Proof.* $Q$ maps $C\setminus\{0\}$ into $C\setminus\{0\}$, because $D$ keeps the diagonal, so $A=D(R)\ne0$ and $A^2\ne0$.

Take $R,R+H\in C$. If the segment between them contains $0$, then one endpoint is $0$, because $C\cap(-C)=\{0\}$. The function is 1-homogeneous and vanishes at $0$, so it is linear along such a segment.

Otherwise put $A=D(R)$, $H'=D(H)$ and $g(t)=F(Q(R+tH))>0$. Since $Q(R+tH)=(A+tH')^2$, at the point $Y=A^2$ we have

$$
g'=\operatorname{Tr}\bigl(\Omega(AH'+H'A)\bigr)=2\operatorname{Tr}(\Omega AH'),\qquad
g''=D^2F(Y)[AH'+H'A,\,AH'+H'A]+2\operatorname{Tr}(\Omega H'^2)\ \ge\ 2\operatorname{Tr}(\Omega H'^2)\ \ge0 .
$$

Write $\operatorname{Tr}(\Omega AH')=\langle A\Omega^{1/2},H'\Omega^{1/2}\rangle_F$. Cauchy–Schwarz gives $\operatorname{Tr}(\Omega AH')^2\le\operatorname{Tr}(\Omega A^2)\operatorname{Tr}(\Omega H'^2)$. Euler's identity gives $\operatorname{Tr}(\Omega A^2)=F(A^2)=g$. Hence

$$
g'^2\le4g\operatorname{Tr}(\Omega H'^2)\le2gg'' ,
$$

so $(\sqrt g)''=(2gg''-g'^2)/(4g^{3/2})\ge0$. $\square$

**How it is used.** $N^{(k)}_{n+1}=\bigl(N^{(k)}_n\circ Q\bigr)^{1/2}$. The function $p^{(k)}_n$ is a polynomial, positive on $C\setminus\{0\}$ because $\ell_k(M)\ge c^2\operatorname{Tr}M$. So $F=N^{(k)}_n$ is $C^2$ and 1-homogeneous on an open set containing $C\setminus\{0\}$.

If $F$ is convex on $C$, then $D^2F\succeq0$ in the interior of $C$, and by continuity on $C\setminus\{0\}$ (approach a boundary point $Y$ by $Y+\varepsilon I$). Its gradient is $2^{-n}(p^{(k)}_n)^{2^{-n}-1}\nabla p^{(k)}_n$. Therefore:

> If $N^{(k)}_n$ is convex on $C$ and $\nabla p^{(k)}_n\succeq0$ on $Q(C)$ for every $k$, then every $N^{(k)}_{n+1}$ is convex. Hence $N_{n+1}=\max_kN^{(k)}_{n+1}$ is convex and subadditive.

## 4. Theorem 1: all dimensions, $n=1,2$ [derivation]

**Gradient of $p^{(k)}_1$.** With $A=D(X)$,

$$
\tfrac{d}{dt}\ell_k\bigl((A+tD(H))^2\bigr)\big|_{0}=\operatorname{Tr}\bigl((\Delta_kA+A\Delta_k)D(H)\bigr)=\operatorname{Tr}\bigl(D(\Delta_kA+A\Delta_k)H\bigr).
$$

Entrywise, $D(\Delta_kA+A\Delta_k)_{jl}$ equals $2d_jX_{jj}$ on the diagonal and $c^2(d_j+d_l)X_{jl}$ off it. So $\nabla p^{(k)}_1(X)=K\circ X$ with

$$
K=2(1-c^2)\operatorname{diag}(d)+c^2(d\mathbf 1^{\!\top}+\mathbf 1d^{\!\top}).
$$

For $x\in\mathbb R^d$ put $\alpha=(1-c^2)x_k$ and $\beta=c^2\sum_jx_j$. Then

$$
x^{\!\top}Kx=2c^2(1-c^2)\lvert x\rvert^2+\alpha^2+\beta^2+(\alpha+\beta)^2 ,
$$

so $K\succ0$ for $0<c<1$. By the Schur product theorem, $K\circ X\succeq0$ whenever $X\succeq0$.

**Proof of T1.** $F=\ell_k$ is linear and positive on $C\setminus\{0\}$, with $D^2F=0$ and $\nabla F=\Delta_k\succeq0$. The lemma gives $N^{(k)}_1$ convex. Next take $F=N^{(k)}_1$. It is convex, and its gradient is proportional to $K\circ X\succeq0$ on all of $C$. The lemma gives $N^{(k)}_2$ convex. Taking the maximum over $k$ gives $N_1$ and $N_2$ convex, hence subadditive. This route differs from the appendix's quadratic-form proof for $N_1$ and Schatten-4 proof for $N_2$. It also shows that $N_1$ is monotone on $C$ in every dimension. $\square$

## 5. Theorem 2 and the case $d=2$, $n=3$

Write $X=\bigl(\begin{smallmatrix}p&b\\b&q\end{smallmatrix}\bigr)$ with $p,q\ge0$ and $b^2\le pq$. Put $u=c^2$, $s=c^2b^2$ and $\lambda=u(1+u)$. For slot $k=1$, the gradient $\Gamma=\nabla p^{(1)}_2(X)$ is the $2\times2$ matrix with

$$
\begin{aligned}
\Gamma_{11}&=2\bigl(2p^3+2ps+\lambda s(p+q)\bigr),\\
\Gamma_{22}&=2\bigl(2uq^3+2uqs+\lambda s(p+q)\bigr),\\
\Gamma_{12}&=c^2b\bigl(2p^2+2uq^2+2(1+u)s+\lambda(p+q)^2\bigr).
\end{aligned}
$$

The program computes $\Gamma$ by differentiating the polynomial $p^{(1)}_2$. It checks the result against the chain-rule formula $D(\Omega A+A\Omega)$, where $\Omega=D(\Delta_1B+B\Delta_1)$, $B=D(A^2)$ and $A=D(X)$.

The diagonal entries have only positive coefficients and even powers of $b$ and $c$, so they are nonnegative. Substitute $b^2=\theta pq$ with $\theta\in[0,1]$. Then exactly

$$
\det\Gamma=u\,p\,q\;g(p,q,\theta,u),
$$

$$
\begin{aligned}
g={}&16p^2q^2-\theta u\,P_4+8\theta^2u^2p^2q^2(u^2+2u+3)-4\theta^3u^3p^2q^2(1+u)^2,\\
P_4={}&u^4(p+q)^4+2u^3(p^4+4p^3q+8p^2q^2+8pq^3+3q^4)+u^2(5p^4+12p^3q+14p^2q^2+4pq^3+q^4)\\
&+u(-4p^4+12p^2q^2-8pq^3-8q^4)-4p^4-24p^3q-16pq^3 .
\end{aligned}
$$

$g$ is homogeneous of degree 4 in $(p,q)$, of degree 3 in $\theta$ and of degree 5 in $u$. Expand it in the tensor Bernstein basis in $x=p/(p+q)\in[0,1]$, $\theta\in[0,1]$ and $u\in[0,1]$. All $5\cdot4\cdot6=120$ coefficients are nonnegative (the minimum is $0$), so $g\ge0$ on the whole box [exact]. Hence $\Gamma\succeq0$ for every $2\times2$ PSD $X$ and every $c$ with $c^2\le1$.

Slot $k=2$ follows by conjugating with the swap permutation, which commutes with $D$ and $Q$. This proves **T2**.

**C1** now follows from Section 3 with $F=N^{(k)}_2$: it is convex by T1 and monotone on $C$ by T2. Every $N^{(k)}_3$ is convex, so $N_3$ is convex and subadditive on $2\times2$ PSD matrices, for every $\eta\in(0,1)$.

**Use in the ladder theorem.** In the appendix's proof, subadditivity is applied only to $Q(R)+c^2vv^{\!\top}$, where $v$ is the coherence vector of slot $i$. If $\rho$ occupies only slot $i$ and two other slots, every iterate keeps this support, and all matrices in the proof are supported on those two slots. So for such $\rho$, $\rho_{ii}>N_3(R)$ implies that the orbit settles in slot $i$.

**C2** [exact, Part 5]. With $M=\bigl(\begin{smallmatrix}9&6\\6&4\end{smallmatrix}\bigr)$,

$$
23^8N_3(R)^8=43046721+76593040c^2+131442408c^4+148430340c^6+213693588c^8+170985168c^{10}+31539456c^{12}.
$$

Slot 1 of $R$ carries the maximum in $\mu$ for $0\le c\le1$: the difference of the two diagonal entries of $Q^3(M)$ is a polynomial in $c^2$ with positive coefficients. The criterion $\rho_{33}>N_3(R)$ reads $23^8N_3(R)^8<10^8$. All coefficients are positive, so it holds exactly for $c<c_3$. The value $10^8-23^8N_3(R)^8$ is positive at $c=0.6021$ and negative at $c=0.6022$. The program also reproduces the appendix's $N_1$ and $N_2$ polynomials.

## 6. Where the lemma stops [exact]

The program computes $X=Q(X_0)\in Q(C)$ exactly, with $X_0\succeq0$ rational, and a rational vector $v$. It checks:

- that piece $k$ is the strict maximum of $\mu(Q^n(X))$;
- that the derivative of $p^{(k)}_n$ along $vv^{\!\top}$ is negative;
- that for an explicit $\varepsilon=2^{-j}$, $\mu(Q^n(X+\varepsilon vv^{\!\top}))<\mu(Q^n(X))$, although $X\preceq X+\varepsilon vv^{\!\top}$.

| | $d$ | $n$ | $c$ | $X_0$ | $v$ | slot | $\varepsilon$ |
|---|---|---|---|---|---|---|---|
| W1 | 4 | 2 | $1/5$ | $ww^{\!\top}$, $w=(4,-1,-1,-1)$ | $(1,300,300,300)$ | 1 | $2^{-16}$ |
| W2 | 3 | 3 | $21/50$ | $LL^{\!\top}$, $L$ the 15-digit decimal matrix in the program | the 15-digit decimal vector in the program | 2 | $2^{-18}$ |

Both relative effects are small: about $8\cdot10^{-9}$ and $6\cdot10^{-8}$ in $\mu(Q^n)$.

W1 shows that the lemma cannot give $N_3$ for $d\ge4$; the [supplement](weight-ladder-three-slot-gradient.md) gives a witness with $d=3$, $n=2$ and $c=\tfrac1{20}$, so the lemma cannot give $N_3$ for $d=3$ either. W2 shows that it cannot give $N_4$ for $d\ge3$. The obstruction depends on the number of slots competing with the dominant one.

- Among rank-one starts $w=(1,-\beta,\dots,-\beta)$ with $m$ equal minor slots, $N_2$ fails to be monotone for $m=3,4,5,6$ but not for $m=2$ [float].
- Over random samples, the worst relative eigenvalue of $\nabla p_2$ is about $-1.8\cdot10^{-7}$ for $d=4$ and about $-4.8\cdot10^{-6}$, $-1.6\cdot10^{-5}$, $-2.1\cdot10^{-5}$ and $-2.7\cdot10^{-5}$ for $d=5$, 6, 7 and 8 [float].

## 7. Floating-point evidence [float]

- **E1 ($d=3$, $\nabla p^{(k)}_2\succeq0$).** 40000 random PSD $X$ for every slot: the worst relative minimum eigenvalue is $-2.1\cdot10^{-16}$. Sixty Nelder–Mead minimizations: the best is $-1.1\cdot10^{-16}$. Both are at rounding level. $d=2$ agrees with T2, and $d=4$ fails as in W1. These searches missed the failure region: the statement is false ([supplement](weight-ladder-three-slot-gradient.md)).
- **E2 ($d=2$, monotonicity of $N_n$).** Use the Lorentz form $X=s(I+t\sigma_z+b\sigma_x)$. The normalized gradient direction obeys $\omega_{n+1}(x)=D_c(D_cx+\omega)/(1+\omega\cdot D_cx)$, where $\omega=\omega_n\bigl(2D_cx/(1+\lvert D_cx\rvert^2)\bigr)$, $\omega_0=\bigl((1-c^2)/(1+c^2),0\bigr)$ and $D_c=\operatorname{diag}(1,c)$. The gradient is PSD if and only if $\lvert\omega_n\rvert\le1$. With 40-digit arithmetic, $1500$ to $3000$ random $(c,x)$ for each $n=2,\dots,12$ give a minimum margin $1-\lvert\omega_n\rvert$ between $4\cdot10^{-13}$ and $1.2\cdot10^{-8}$, always positive. The recursion agrees with directly computed gradients.
- **E3 (convexity).** The following found no negative Hessian direction (apart from rounding noise near flat directions):
  - $d=2$, $n=3$: polar-grid Hessian scans of $h_3$ over the disk for $c\in[0.05,0.99]$;
  - $d=3$, $n=3$: 20000 random Hessian samples and 60 Nelder–Mead runs;
  - $d=4,5,7$, $n=3$: 3000 samples each;
  - the dominant-slot regime $R=\bigl(\begin{smallmatrix}1&\varepsilon u^{\!\top}\\\varepsilon u&\varepsilon S\end{smallmatrix}\bigr)$;
  - $G$ and $N_3$ near the centre $I/d$ for $d=3,4,6,8$;
  - a 50-digit Hessian of $G$ for $d=2$, $c=0.6$.

  At the W1 point, the Hessian of the active piece of $N_3$, compressed to the complement of the radial direction, is positive definite (50 digits, minimum eigenvalue $2.2\cdot10^{-7}$ of a matrix of norm about $1$). These checks add to the appendix's own floating-point checks.

**Sampling at rational points [sampled].** With `--samples` the program computes the gradient of $p^{(k)}_n$ exactly by the chain rule at random rational positive semidefinite matrices $LL^{\!\top}$ ($L$ with integer entries between $-9$ and $9$ and a random number of columns, $c$ a multiple of $1/100$) and tests all principal minors:

- $d=3$, $n=2$: 3000 points, every slot, no failure, although the statement E1 is false (the failure region found in the supplement is very thin and these points miss it);
- $d=2$, $n=3,4,5,6$: 1500, 800, 400 and 200 points, every slot, no failure (E2).

As a control, the same test reports a gradient that is not positive semidefinite at the point W1. Random integer points are a weak search: at W1 and W2 the relative effects are below $10^{-7}$, and they were found by minimization, not by sampling.

## 8. Q2

If every $N_n$ is subadditive, then $G$ is subadditive. This note proves it for no $d$.

- For $d=2$, Q2 would follow from $\nabla p^{(k)}_n\succeq0$ on $C$ for every $n$ (E2: true in floating point for $n\le12$). A propagating invariant was not found. The obvious cones are not invariant:
  - the cone spanned by $\operatorname{diag}(1,c^2)$, $E_{11}$ and the state itself;
  - "the gradient coherence is at most the state coherence", which holds for $n=1$ but fails for $n\ge2$;
  - the abstract transfer from a PSD gradient to a PSD gradient, which fails on about $2\%$ of sampled inputs of the form $\operatorname{diag}(a_1,a_2)+\mu Y\succeq0$ with $a_1\ge a_2$ and $\mu\ge0$.

  At a diagonal point, $\nabla G=E_{11}$ lies on the boundary of the PSD cone, so any invariant must become tight in the limit.
- For $d\ge3$, Q2 is open. W2 shows that the lemma cannot be iterated past $N_3$. No counterexample was found [float].

## 9. Where the work stops

- **$d=3$, $n=3$.** The condition $\nabla p^{(k)}_2\succeq0$ fails on $Q(C)$ for $3\times3$ matrices ([supplement](weight-ladder-three-slot-gradient.md)), so the lemma cannot settle this case. Whether $N_3$ is subadditive on three slots is open: at every exact failure point found, the Hessian of the active piece of $N_3$ is still positive semidefinite. A proof would have to use the Hessian term that the lemma discards.
- **$d\ge4$, $n=3$, and $d\ge3$, $n\ge4$.** The lemma's hypothesis is false (W1, W2), so a different argument is needed here too. Whether $N_n$ is subadditive there is open. No counterexample was found [float].
- **$d=2$, $n\ge4$.** This needs $\nabla p^{(k)}_{n-1}\succeq0$ for $2\times2$ matrices (E2), which is not proved. A [second supplement](weight-ladder-two-slot-gradient.md) proves it in the limit where one slot empties, with the sharp constant $1/(2-c^2)$ for the squared correlation of the gradient, records the stronger conjecture $(2-c^2)\beta^2\le\alpha\gamma$ that exact samples support, and shows why three natural induction hypotheses fail.

## 10. Replay

From the repository root, run the [replay](replay/weight-ladder-subadditivity-certificate.py) with Python 3.10 or later (Python 3.13 was used). It needs the standard library only.

~~~sh
python3 -B experiments/quantum-geometry/replay/weight-ladder-subadditivity-certificate.py
~~~

It runs in about a second, prints 15 checks and ends with `all checks passed` and exit status 0. With `--samples` it adds Part 6 (7 further checks, about five seconds).

- Part 1: T2.
- Part 2: break test. The first dephasing is removed, giving $\tilde p(X)=\ell_1(Q(X^2))$. The checker then reports 19 negative Bernstein coefficients out of 140. At the PSD point $p=1$, $q=\tfrac1{10}$, $b=\tfrac3{10}$, $c=\tfrac1{10}$, the corrupted determinant is $-0.4228$, while the true one is $+0.000218$.
- Part 3: W1 and W2.
- Part 4: sanity check of $K\succ0$.
- Part 5: C2.
- Part 6 (`--samples`): the sampling of Section 7.

## 11. Review

A second reader rederived the squaring lemma, Theorem 1 with the identity for $x^{\!\top}Kx$, and the use of C1 in the ladder theorem. A separately written sympy program recomputed the three entries of $\Gamma$, the factorization $\det\Gamma=u\,p\,q\,g$ with the closed form of $g$, the 120 Bernstein coefficients (minimum $0$, none negative), the polynomial of C2 with its sign change between $0.6021$ and $0.6022$, and the two examples W1 and W2. The floating-point items of Sections 6 and 7 were not rerun. The statement E1 was first recorded as supported by floating-point and sampled evidence; the supplement disproves it, and the table and Section 9 were corrected accordingly.
