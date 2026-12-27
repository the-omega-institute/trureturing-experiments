# The reader constant for large condition number

This note supports the paragraph "In deeper parent cells the singular-value ratio $K$ can be large" in section 30.8.3 of *Geometric Intuition for Quantum Computing*. It is a written proof, not a Lean verification.

## Statement

Use the definitions of [the depth-three note](depth-three-reader-constant.md): the four readings $G$, the half angle $h$, $t=\tan(h/2)$, the function $g(q,x)$, the expressions $A(t,v)$ and $B(t,v)$, and the metric factor $M$. Let $C(K)$ be the least constant with $d\le C(K)\lVert\Delta G\rVert_\infty$ for a parent pair of condition number $K$, all pairs of lines and all detector angles.

**Theorem.** As $K\to\infty$,

$$
C(K)=\frac{462722}{119625}K+\frac{1468626526080}{17075404030399}\frac1K+O(K^{-3}).
$$

For large $K$ the maximum is attained for one value of $t$, with $K^2t\to16594200/111284641$. The normalized offset of the detector zero from the bisector tends to $71775/231361$.

The proof gives no explicit $K$ from which the statement about the maximizer holds.

## The least normalized reading difference

For an arc with parameter $t$ let $S(t)$ be the minimum of $\lVert\Delta G\rVert_\infty/(2\sin h)$ over all detector angles. The parent can be turned against the detector freely, so the metric factor and $S$ are optimized independently:

$$
C(K)=\sup_{0 < t\le1}\frac{\mu(t)}{S(t)},
$$

where $\mu(t)$ is the largest value of $d/(2\sin h)$. By the first note $\mu(t)=K(1+t^2)/(1+K^2t^2)$ for $t\le1/K$, and $\mu(t)\le(1+t^2)/(2t)$ always, because $d\le2$ and $2\sin h=4t/(1+t^2)$. The sharp four-reading inequality of the book gives $S(t)\ge\sigma:=70/\sqrt{4581161}$ for all $t$.

**Lemma.** Put $B_0=g(7/25,1)=119625/462722$. For small $t\ge0$ there is an analytic function $f$ with $f(0)=6B_0/5=71775/231361$ and $S(t)=B(t,f(t))$ for $t>0$.

*Proof.* For small $t$ at most one setting has a zero of the sine between its endpoints. If none has, some setting has $q\ge3/5$ and the normalized difference is at least $g(3/5,x)$, which tends to $g(3/5,1)>B_0$. Suppose one has. As $t\to0$, uniformly for $0\le v\le1$,

$$
A(t,v)\to\frac{15v\cdot18}{18^2}=\frac{5v}6,\qquad A_v\to\frac56,\qquad B(t,v)\to B_0,\qquad\frac{q_v}t\to-\frac{48}{25},
$$

the last from $q=(7c-24y)/25$ and $y=2tv/(1+t^2v^2)$. Since $g_q>0$, $B$ decreases strictly in $v$ for small $t>0$, and $A$ increases. $A-B$ is negative at $v=0$ and positive at $v=1$. So $\max(A,B)$ has its minimum at the unique crossing $v=f(t)$. The implicit function theorem at $t=0$ gives $f$ analytic with $5f(0)/6=B_0$. The other detector side has a larger $q$ and hence a larger $B$. At the crossing the remaining two normalized differences tend to $3f(0)/10$ and $15(16-34\cdot\frac7{25})/(900+256(\frac{49}{625}+1)-1088\cdot\frac7{25})$. Both are below $B_0$, so they do not matter for small $t$. $\square$

## Which $t$ matter

Fix a small $\delta$ such that the lemma holds on $[0,\delta]$ and $S\ge\frac34B_0$ there.

- For $t\ge\delta$: $\mu/S\le1/(\delta\sigma)$, which is bounded in $K$.
- For $1/K\le t\le\delta$: $(1+t^2)/(2t)$ decreases, so $\mu/S\le\frac K2(1+K^{-2})/(\frac34B_0)$, about $\frac23K/B_0$.
- For $t\le1/K$: $\mu/S=K\,U(t)/(1+K^2t^2)$ with $U(t)=(1+t^2)/S(t)$, analytic at 0 and $U(0)=a:=1/B_0$.

The third range reaches at least the limit value $aK$ as $t\to0$, so for large $K$ it contains the supremum.

## Expansion

Since $B(0,v)=B_0$ for all $v$, the derivative $B_v$ vanishes at $t=0$, and

$$
S'(0)=B_t(0,f(0))=-\frac{48}{25}f(0)\,g_q(\tfrac7{25},1),\qquad U'(0)=-\frac{S'(0)}{B_0^2}=\frac{885024}{767195}>0 .
$$

($x=1-O(t^2)$ contributes nothing at first order.) Let $L$ be a bound with $U(t)\le a+Lt$ on $[0,\delta]$. If $U(t)/(1+K^2t^2)\ge a$, then $aK^2t^2\le Lt$, so $t\le L/(aK^2)$. Write $w=K^{-2}$ and $t=wu$, with $0\le u\le L/a$. Then

$$
\frac{U(wu)}{1+wu^2}=a+w\bigl(U'(0)u-au^2\bigr)+O(w^2)
$$

uniformly in $u$, together with its $u$-derivatives. The bracket is a strictly concave parabola with maximum $U'(0)^2/(4a)$ at $u_0=U'(0)/(2a)$. The stationary equation divided by $w$ has at $w=0$ only the simple root $u_0$. By the implicit function theorem there is one stationary point for small $w$, it tends to $u_0$, and the maximum value is $a+wU'(0)^2/(4a)+O(w^2)$. Multiplying by $K$ gives the theorem, with

$$
a=\frac{462722}{119625},\qquad u_0=\frac{16594200}{111284641},\qquad\frac{U'(0)^2}{4a}=\frac{1468626526080}{17075404030399}.
$$

## Replay

~~~sh
python3 -B experiments/quantum-geometry/ch30-s08-notes/reader-constant-large-condition-number.py
~~~

Python standard library, a few seconds, 8 checks. Seven are exact. The last one compares the two terms with the numerical maximum at $K=10^2,10^3,10^4$ in 60-digit decimals. $K^3$ times the remainder is $0.11739533$, $0.11737513$, $0.11737493$. This is a numerical test, not part of the proof.

First posted as a discussion comment on the book repository.
