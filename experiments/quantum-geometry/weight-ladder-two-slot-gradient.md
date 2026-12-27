# Two slots, every rung: the gradient condition (supplement to `weight-ladder-subadditivity.md`)

**Later results.** [weight-ladder-slots.md](weight-ladder-slots.md) proves a criterion that does not need subadditivity and decides several of the cases that this note calls open.

This note treats item 1 of the question in the main note's section 6. Notation is as in the main note: $0<c<1$, $D$ multiplies the off-diagonal entry by $c$, $Q(M)=D(M)^2$, $\ell_k(M)=c^2\operatorname{Tr}M+(1-c^2)M_{kk}$, $p_n=\ell_k\circ Q^n$.

Evidence tags:

- **[derivation]**: a written argument.
- **[exact]**: exact rational arithmetic in `weight-ladder-two-slot-gradient-certificate.py`. The program uses only the standard library, runs in about 7 s by default and ends with `all checks passed`.
- **[sampled]**: exact checks at sampled points.
- **[float]**: floating-point evidence only.

No literature was consulted.

**Result.** The statement "$\nabla p_n(X)\succeq0$ for all $n\ge3$, all $2\times2$ PSD $X$ and all $0<c<1$" is neither proved nor refuted here. Section 2 proves it in the limit where the second slot empties and shows that the sharp constant there is $1/(2-c^2)$. The evidence supports a stronger conjecture (section 3). Section 4 explains why three natural induction hypotheses fail.

## 1. Recursion

Write $X=\begin{pmatrix}p&b\\ b&q\end{pmatrix}$ and $\nabla p_n(X)=\begin{pmatrix}\alpha&\beta\\ \beta&\gamma\end{pmatrix}$ for the trace pairing. The chain rule $\nabla(F\circ Q)(X)=D(\Gamma A+A\Gamma)$, with $A=D(X)$ and $\Gamma=\nabla F(Q(X))$, gives

$$
\alpha'=2p\alpha+2cb\beta,\qquad \gamma'=2q\gamma+2cb\beta,\qquad \beta'=c^2b(\alpha+\gamma)+c(p+q)\beta .
$$

Here $(\alpha,\beta,\gamma)$ is the gradient of $p_{n-1}$ at $Q(X)$, and the base case is $\nabla p_0=\Delta_k$. The program checks this recursion against exact first-order Taylor coefficients [exact, check 1].

[derivation] For $b\ge0$ the matrix of this linear map has nonnegative entries. The off-diagonal entry of $Q(X)$ is $cb(p+q)\ge0$, so the whole orbit keeps $b\ge0$, and $\Delta_k$ has nonnegative entries. By induction $\alpha,\gamma\ge0$ and $\beta b\ge0$ for every $n$. The only open point is therefore $\beta^2\le\alpha\gamma$.

## 2. The emptying-slot limit [derivation, checked exactly]

Let $S=\operatorname{diag}(1,h)$ and $M=\begin{pmatrix}1&t\\ t&m\end{pmatrix}\succeq0$.

- $Q(SMS)=S\,M_1(h)\,S$ with $M_1(h)=D(M)\operatorname{diag}(1,h^2)D(M)$.
- $\nabla p_1(SMS)=S\,(K\circ M)\,S$, where $K=\begin{pmatrix}2&c^2(1+c^2)\\ c^2(1+c^2)&2c^2\end{pmatrix}$ for slot 1.

By induction, $\nabla p_n(SMS)=S\,H_n(M,h)\,S$ with $H_n$ polynomial in $h^2$ for $n\ge1$, and

$$
H_n(M,0)=D\bigl(H_{n-1}(M_1,0)P_1D(M)+D(M)P_1H_{n-1}(M_1,0)\bigr),\qquad M_1=D(M)P_1D(M),\ P_1=\operatorname{diag}(1,0).
$$

Here $M_1$ has rank 1. Solving the recursion gives, for $n\ge2$,

$$
H_n(M,0)=\begin{pmatrix}2a_{n-1}&c^2t(a_{n-1}+b_{n-1})\\ c^2t(a_{n-1}+b_{n-1})&2c^2t^2b_{n-1}\end{pmatrix},
$$

with $a_1=2$, $b_1=c^2(1+c^2)$, $a_n=2a_{n-1}$ and $b_n=c^2(a_{n-1}+b_{n-1})$. The result does not depend on $m$.

Its squared correlation is $f(r_{n-1})$, where $f(r)=c^2(1+r)^2/(4r)$ and $r_n=b_n/a_n$. The ratio satisfies $r_1=c^2(1+c^2)/2$ and $r_n=c^2(1+r_{n-1})/2$, so $r_n$ decreases to $r^*=c^2/(2-c^2)$. Since $f$ decreases on $(0,1)$, $f(r_{n-1})$ increases to $f(r^*)=1/(2-c^2)<1$.

Two consequences:

- For every $n$ the gradient is positive definite in this limit ($t\ne0$, $h\to0$).
- Every uniform bound $\beta^2\le\kappa\,\alpha\gamma$ must have $\kappa\ge1/(2-c^2)$.

The program checks three things for $n\le8$ at three $c$ and three $M$ [exact, check 2]:

- the closed form against the $h=0$ recursion;
- the actual gradient at $h=10^{-30}$ against the limit, to relative accuracy $10^{-50}$;
- the monotone approach of the limit to $1/(2-c^2)$, for $n\le61$.

## 3. Evidence for the sharper conjecture

**Conjecture.** For every $n\ge0$, every $2\times2$ PSD $X$ and every $0<c<1$: $(2-c^2)\beta^2\le\alpha\gamma$. This implies $\nabla p_n\succeq0$ for every $n$. In turn this gives subadditivity of every $N_n$ and of $G$ on two slots.

- [sampled] The default run checks 3000 exact gradients and `--samples 3000` checks 30000, for $n=3,\dots,7$, both slots, seven fixed values of $c$ up to $99/100$ and random $c\in[\tfrac1{1000},\tfrac{999}{1000}]$. About half the points are near a pure slot, with the small diagonal entry down to $10^{-24}$. All satisfy the strict inequality, and the largest ratio $(2-c^2)\beta^2/(\alpha\gamma)$ is $1.000000$ to six digits.
- [float] On a grid with $c\in\{0.1,\dots,0.99\}$ and $n\le12$ the supremum of $\beta^2/(\alpha\gamma)$ agrees with $1/(2-c^2)$ to four digits and is approached next to a pure slot. Twenty-five local maximisations for each $c\in\{0.3,0.7,0.95\}$ and each $n\in\{3,6,10\}$ reach $1/(2-c^2)$ from below and never exceed it.

## 4. Why three induction hypotheses fail [exact, check 4; float]

All examples use $c=\tfrac12$.

1. **"$\Gamma$ PSD at $Q(X)$" alone.** Take $X=\operatorname{diag}(1,\tfrac1{100})$ and $\Gamma=\begin{pmatrix}1&1\\1&1\end{pmatrix}$. The image is not PSD. Any invariant has to force $\beta$ to vanish where $b=0$, and more quantitatively to be proportional to $b$.
2. **Kernel form $\nabla p_n(X)=K_n\circ X$ with $K_n\succeq0$**, equivalently $\beta^2\le\theta\,\alpha\gamma$ with $\theta=b^2/(pq)$. This holds for $n=0,1$. It fails for the actual $\nabla p_2$ at $X=SMS$ with $h=\tfrac1{1000}$, $t=\tfrac1{10}$, $m=1$. The reason is that in the limit of section 2 the correlation does not tend to $0$ with $\theta$.
3. **A five-inequality cone.** At the point $Q(X)$, require $\beta\ge0$, $(2-c^2)\beta^2\le\alpha\gamma$, $b\beta\le p\gamma/c^2$, $b\beta\le q\alpha/c^2$ and $\beta\ge\tfrac{c^2}{2-c^2}\,b(\alpha+\gamma)$. For $n\ge1$ the actual gradients satisfy all five numerically on the grid. The cone is still not mapped into itself: at $X=\begin{pmatrix}10^{-5}&b\\ b&1-10^{-5}\end{pmatrix}$ with $b=\tfrac{6666604}{666663733327}$ there is an exact $\Gamma$ in the cone at $Q(X)$ whose image is not PSD.

[float] One-step tests of three such cones at $4\cdot10^5$ random pairs (point, $\Gamma$) each found many violations for $c=0.1,0.5,0.9$.

**Where the work stops.** For fixed $X$, the gradients $\nabla p_n(X)$ converge in direction as $n\to\infty$. An inductive invariant therefore has to be a thin tube around a limit direction that is not explicit. Next to a pure slot the tube must reproduce the window $r\in[c^2/(2-c^2),\,c^2(1+c^2)/2]$ of section 2. A proof needs two-sided control of the gradient direction along the orbit. One candidate is a contraction of the nonnegative matrices of section 1 in Hilbert's projective metric. This contraction degenerates where $b\to0$. That step was not carried out.

Item 2 of the same question (three slots, $N_3$) was not worked on in this round.

## 5. Reproduction

From the root of the experiments repository:

~~~sh
python3 -B experiments/quantum-geometry/replay/weight-ladder-two-slot-gradient-certificate.py
python3 -B experiments/quantum-geometry/replay/weight-ladder-two-slot-gradient-certificate.py --samples 3000
~~~

## 6. Review

A second reader checked the following with separate code (sympy and exact fractions).

- The recursion of section 1 agrees with the symbolic gradient of $\ell_k\circ Q^n$ for $n=1,2,3$, both slots, at 18 rational points; the sign statements follow from it as written.
- The conjectured inequality $(2-c^2)\beta^2\le\alpha\gamma$ holds at 24000 further exact points ($n=3,5,8$, both slots, $c$ a random multiple of $1/1000$, the second diagonal entry down to $10^{-20}$); the largest ratio is below $1$ and equals $1$ to double precision.
- The program was rerun in its default mode: exit 0 in 4 s, last line `all checks passed`.

The closed form of section 2 and the three counterexamples of section 4 were read but not recomputed independently. The statement for every $n\ge3$ remains open.

