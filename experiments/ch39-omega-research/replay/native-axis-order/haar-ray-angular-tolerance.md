# Angular tolerance for a word applied twice to a Haar ray

Independently sample a Haar starting ray in real projective quaternion space and the six Haar gate phases of the [depth-two bilateral experiment](arbitrary-starting-ray-counts.md). Draw the two-step word once. Write its action as $F(x)=Lx\bar R$ and reuse it for the second application. For unit lifts, define $S(t)=\Pr(|\langle x,Fx\rangle|\le t)$ and let $T(t)$ denote the probability that *all three* pairs among $x,Fx,F^2x$ satisfy the same tolerance. These probabilities average over both the word and the starting ray. Absolute values make the choice of unit lifts immaterial.

Let $a,b$ be the absolute real parts of $L,R$. Choose signs so the two real parts are nonnegative. This can change the sign of the first inner product but preserves both absolute tests. For a Haar starting ray, quaternion conjugation rotates the imaginary part of $L$ by a Haar rotation. Its scalar product with the fixed imaginary part of $R$ is uniform on $[-h,h]$, where $h=\sqrt{(1-a^2)(1-b^2)}$. Indeed a spherical strip of width $dz$ at height $z$ on the unit sphere has area $2\pi\,dz$. Thus $A=\langle x,Fx\rangle$ is uniform on $[ab-h,ab+h]$; if $h=0$ it equals $ab$. Squaring both rotors gives
$$
B=\langle x,F^2x\rangle=4abA+1-2(a^2+b^2).
$$
Since $F$ is orthogonal, $\langle Fx,F^2x\rangle=A$. For any fixed bilateral rotation, the triple probability is therefore the share of the interval for $A$ where both $|A|\le t$ and $|4abA+1-2(a^2+b^2)|\le t$ hold. For a point interval use its unit point mass. This reduction includes isoclinic rotations.

Each side of the native word is the product of two rotors $(1+s_1i+s_2j+s_3k)/2$. Independent uniform signs $s,s'$ give real part $(1-s\cdot s')/4$. Its absolute value takes $0,1/2,1$ with probabilities $3/8,1/2,1/8$. The two sides are independent. The unordered pairs and their probabilities give the following contributions before multiplying by the indicated weights. All thresholds are inclusive. Write $u(t)=\min(2t/\sqrt3,1)$ and $v(t)=(\min(t,1/2)+t)/(3/2)$ for $0\le t\le1$.

| Absolute real parts | Weight | First pair | Three pairs |
| --- | ---: | ---: | ---: |
| $0,0$ | $9/64$ | $t$ | $\mathbf 1_{t=1}$ |
| $0,1/2$ | $3/8$ | $u(t)$ | $\mathbf 1_{t\ge1/2}u(t)$ |
| $0,1$ | $3/32$ | $1$ | $\mathbf 1_{t=1}$ |
| $1/2,1/2$ | $1/4$ | $v(t)$ | $v(t)$ |
| $1/2,1$ | $1/8$ | $\mathbf 1_{t\ge1/2}$ | $\mathbf 1_{t\ge1/2}$ |
| $1,1$ | $1/64$ | $\mathbf 1_{t=1}$ | $\mathbf 1_{t=1}$ |

In particular for $0\le t<1/2$,
$$
S(t)=\frac3{32}+\left(\frac9{64}+\frac{\sqrt3}{4}+\frac13\right)t,
\qquad T(t)=\frac{t}{3}.
$$
The one-step atom $3/32$ consists of the words with absolute real parts $0,1$. For each such word $A=0$ and $B=-1$, so two applications return to the original ray. In the $1/2,1/2$ class, $B=A$ and the one-step and triple tests agree at every tolerance. At the boundary $t=1/2$, the jump of $T$ is $1/8+\sqrt3/8$ and that of $S$ is $1/8$. The remaining jumps occur at $1$, of sizes $1/4$ and $1/64$ for $T$ and $S$ respectively. The threshold $\sqrt3/2$ saturates the continuous $u(t)$ term.

The [address replay](haar-ray-angular-tolerance.py) enumerates all 4,096 ordered pairs of side words and checks the six weights and the inner-product identity on four rational rays. The interval law for a Haar ray and the resulting tolerance curves follow from the spherical-area calculation.
