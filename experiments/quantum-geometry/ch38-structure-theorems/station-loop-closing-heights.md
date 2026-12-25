# Which station loops close under repetition

Take $N\ge3$ points at equal distances on a circle of latitude of the unit sphere, at height $t$, and read them as states of a qubit. Going once around the $N$ stations multiplies the state by a phase. When is some power of this phase equal to $1$? This happens for a countable dense set of heights: $t$ must be a quotient $\tan(r\pi)/\tan(\pi/N)$ with $r$ rational. Rational heights are almost never of this form. The only ones are $t=0$ and, for $N=3$, $t=\pm\frac13$, the heights of a regular tetrahedron. For the smooth latitude circle the answer is the opposite: it closes exactly at the rational heights. At the height $\theta^\ast=\cos\theta^\ast\approx0.739$ used in the book neither the 12-station loop, nor any other station loop, nor the smooth loop ever closes.

## 1. The question

[Section 38.8](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch39-s16-red-chamber-awakening-and-heaven-human-unity.md) of *Geometric Intuition for Quantum Computing* follows twelve qubit states around a latitude circle of the Bloch sphere. The height of the circle is the fixed point $\theta^\ast$ of the cosine. The section computes the phase of the closed chain, $45.57887321^\circ$ in absolute value. For three stations it finds $23.98753304^\circ$ and for the smooth circle $46.96467602^\circ$. It also shows that the phase grows with the number of stations towards the smooth value, and that among all choices of twelve points on the circle equal spacing comes closest to it.

One round does not bring the phase back to $1$. Can several rounds do it? For a numerical value such as $45.5788\ldots^\circ$ a computation cannot decide this, because every angle is close to rational multiples of a full turn. The question is arithmetic. This note answers it for every number of stations and every height.

## 2. Definitions and results

Throughout, $N\ge3$ is an integer, $-1<t<1$ is real, $\zeta_n=e^{2\pi\mathrm i/n}$, $\omega=\zeta_N$, and $\varphi$ is Euler's function. A complex number has *finite order* if one of its powers with positive exponent is $1$. Its *order* is the least such exponent.

**The loop.** For $k$ modulo $N$ let

$$
\chi_k=\Bigl(\sqrt{\tfrac{1+t}2},\ \sqrt{\tfrac{1-t}2}\,\omega^k\Bigr)\in\mathbb C^2 .
$$

This is a unit vector. Its point on the Bloch sphere has height $t$ and azimuth $2\pi k/N$. With $\langle a,b\rangle=\overline{a_1}b_1+\overline{a_2}b_2$ put

$$
P_N(t)=\prod_{k=0}^{N-1}\langle\chi_k,\chi_{k+1}\rangle,\qquad U_N(t)=\frac{P_N(t)}{\lvert P_N(t)\rvert}.
$$

The indices are taken modulo $N$, so the last factor is $\langle\chi_{N-1},\chi_0\rangle$. If $\Pi_k$ is the orthogonal projection onto the line of $\chi_k$, then $P_N(t)=\mathrm{Tr}(\Pi_0\Pi_1\cdots\Pi_{N-1})$. So $P_N$ depends only on the points on the sphere. The loop is run through $m$ times by taking the $m$-th power. The loop *closes* if $U_N(t)$ has finite order, and $t$ is then called a *closing height* for $N$. Running through the loop in the other direction replaces $U_N$ by its complex conjugate and has the same order.

Let

$$
w=\frac{1+t}2+\frac{1-t}2\,\omega,\qquad \tau_N=\frac{\cos(\pi/N)}{1+\cos(\pi/N)}=\frac{\tan(\pi/2N)}{\tan(\pi/N)} .
$$

The two expressions for $\tau_N$ agree because $\tan x/\tan2x=(1-\tan^2x)/2=\cos2x/(1+\cos2x)$. Let $K_N=\mathbb Q(\zeta_N)\cap\mathbb R$, and let $\mathbb Q^{\mathrm{ab}}$ be the union of all fields $\mathbb Q(\zeta_n)$.

**Lemma 1.** $P_N(t)=w^N$, $\mathrm{Im} w>0$ and $0<\lvert w\rvert<1$. In particular $U_N(t)$ is defined, and $P_N(t)^m\ne1$ for all $m\ge1$. Only the phase can close.

**Theorem 2.** $U_N(t)=e^{\mathrm iA_N(t)}$ with

$$
A_N(t)=\pi-N\arctan\Bigl(t\tan\frac\pi N\Bigr)\in(0,2\pi).
$$

**Theorem 3.** The map $r\mapsto\tan(r\pi)/\tan(\pi/N)$ is a bijection from the rational numbers with $\lvert r\rvert<1/N$ onto the closing heights for $N$. At such a height $U_N=e^{\mathrm i\pi(1-Nr)}$, and the order of $U_N$ is the denominator of $(1-Nr)/2$ in lowest terms. The closing heights are countable and dense in $(-1,1)$. For every $q\ge2$ there are exactly $\varphi(q)$ heights with order $q$. No height has order $1$.

**Theorem 4.** Let $t=\tan(r\pi)/\tan(\pi/N)$ with $r=a/b$ in lowest terms, $b\ge1$ and $\lvert r\rvert<1/N$, and let $L=\mathrm{lcm}(b,N)$. Then

$$
\mathbb Q(\zeta_N,t)=\mathbb Q(\zeta_L),\qquad[\mathbb Q(\zeta_N,t):\mathbb Q(\zeta_N)]=\frac{\varphi(L)}{\varphi(N)} .
$$

So every closing height lies in $\mathbb Q^{\mathrm{ab}}$ and in particular is algebraic. For each $N$ a given number field contains only finitely many closing heights.

**Theorem 5.** Let $t\in K_N$ with $-1<t<1$. If $N$ is even, the loop closes if and only if $t=0$. If $N$ is odd, it closes if and only if $t\in\lbrace0,\tau_N,-\tau_N\rbrace$, and these three numbers lie in $K_N$. For every $N$ the values are $U_N(0)=-1$, $U_N(\tau_N)=\mathrm i$ and $U_N(-\tau_N)=-\mathrm i$.

**Corollary 6.** Let $t$ be rational with $-1<t<1$. The loop closes if and only if $t=0$, or $N=3$ and $t=\pm\frac13$. At $t=0$ it closes after two rounds, at $t=\pm\frac13$ after four. For $N\ge4$ no rational height other than $0$ closes.

**Proposition 7.** The phase of the smooth latitude circle is $e^{-\mathrm i\pi(1-t)}$. Its angle is half the area $2\pi(1-t)$ of the cap around the pole of height $1$, with the sign used in the book.

(a) It has finite order if and only if $t$ is rational, and then the order is the denominator of $(1-t)/2$ in lowest terms.

(b) $A_N(t)\to\pi(1-t)$ as $N\to\infty$, and more precisely $N^2\bigl(\pi(1-t)-A_N(t)\bigr)\to\frac{\pi^3}3t(1-t^2)$. As a function of $N\ge3$, $A_N(t)$ is strictly increasing for $t>0$, strictly decreasing for $t<0$ and constant for $t=0$.

**Theorem 8.** If $t\in(-1,1)$ does not lie in $\mathbb Q^{\mathrm{ab}}$, then $U_N(t)^m\ne1$ for all $N\ge3$ and $m\ge1$, and $e^{-\mathrm i\pi(1-t)m}\ne1$ for all $m\ge1$. This holds for every transcendental $t$, in particular for $t=\theta^\ast$, the real solution of $\cos x=x$, and for $t=2\theta^{\ast2}-1=\cos2\theta^\ast$. It also holds for some algebraic heights, for example $t=2^{-1/3}$.

The hypotheses $\lvert t\rvert<1$ and $N\ge3$ are needed. At $t=\pm1$ all stations coincide and $P_N=1$. For $N=2$ we have $w=t$ and $P_2=t^2$, so $U_2=1$ for every $t\ne0$, and $U_2$ is not defined at $t=0$.

**The two answers next to each other.** Nonzero rational heights close the smooth loop and, apart from $N=3$, $t=\pm\frac13$, close no station loop. For $t=\frac12$ the smooth loop closes after four rounds. The station loops at $t=\frac12$ never close, although by Proposition 7(b) their phases converge to $e^{\mathrm i\pi(1-t)}$, the smooth phase for the other orientation. This is no contradiction, since a limit of numbers of infinite order can have finite order.

## 3. The phase

*Proof of Lemma 1.* For every $k$, also for $k=N-1$, $\overline{\omega^k}\omega^{k+1}=\omega$. So $\langle\chi_k,\chi_{k+1}\rangle=w$ and $P_N=w^N$. Next $\mathrm{Im} w=\frac{1-t}2\sin\frac{2\pi}N>0$, and

$$
\lvert w\rvert^2=1-\frac{1-t^2}2\Bigl(1-\cos\frac{2\pi}N\Bigr)<1 .
$$

∎

*Proof of Theorem 2.* Let $c=\cos\frac\pi N$ and $s=\sin\frac\pi N$. Both are positive because $N\ge3$. Then

$$
e^{-\mathrm i\pi/N}w=\frac{1+t}2e^{-\mathrm i\pi/N}+\frac{1-t}2e^{\mathrm i\pi/N}=c-\mathrm i\,ts .
$$

Let $\alpha=\arctan(t\tan\frac\pi N)$. Since $\lvert t\rvert<1$, we have $\lvert\alpha\rvert<\frac\pi N$. Also $c-\mathrm its=c(1-\mathrm i\tan\alpha)=\frac c{\cos\alpha}e^{-\mathrm i\alpha}$ with $\frac c{\cos\alpha}>0$. So $w$ is a positive number times $e^{\mathrm i(\pi/N-\alpha)}$, and $U_N=e^{\mathrm i(\pi-N\alpha)}$. The angle lies in $(0,2\pi)$ because $\lvert N\alpha\rvert<\pi$. ∎

*Remark (area).* $A_N(t)$ is half the area of the regular spherical $N$-gon with the stations as vertices, taken on the side of the pole of height $1$. For $0<t<1$ join the pole to a vertex and to the midpoint of a neighbouring side. This gives a triangle with a right angle, with angle $\pi/N$ at the pole, angle $\gamma$ at the vertex and hypotenuse $\arccos t$. The formula $t=\cot\frac\pi N\cot\gamma$ gives $\gamma=\frac\pi2-\arctan(t\tan\frac\pi N)$. The area of the polygon is $2N\gamma-(N-2)\pi=2\pi-2N\arctan(t\tan\frac\pi N)$. For $t=0$ the region is a half sphere of area $2\pi$. For $t<0$ it is the complement of a polygon at height $\lvert t\rvert$, and $4\pi-\bigl(2\pi-2N\arctan(\lvert t\rvert\tan\frac\pi N)\bigr)$ is again the same expression. So Theorem 3 also says at which heights the area of this polygon is a rational multiple of $\pi$.

*Proof of Theorem 3.* For real $x$ the number $e^{\mathrm ix}$ has finite order if and only if $x/\pi$ is rational. By Theorem 2 the loop closes if and only if $r=\frac1\pi\arctan(t\tan\frac\pi N)$ is rational. The function $g(x)=\tan(\pi x)/\tan(\pi/N)$ is a strictly increasing homeomorphism from $(-\frac1N,\frac1N)$ onto $(-1,1)$, and its inverse is $t\mapsto r$. This gives the bijection and density. At $t=g(r)$ we have $U_N=e^{\mathrm i\pi(1-Nr)}=e^{2\pi\mathrm i(1-Nr)/2}$, and its order is the denominator of $(1-Nr)/2$. When $r$ runs through the rational numbers with $\lvert r\rvert<1/N$, the number $(1-Nr)/2$ runs through all rational numbers in $(0,1)$, each once. Exactly $\varphi(q)$ of them have denominator $q$ if $q\ge2$, and none has denominator $1$. ∎

Explicitly, $U_N=e^{2\pi\mathrm ip/q}$ with $0<p<q$ holds exactly at $r=\frac{q-2p}{qN}$.

## 4. The field of a closing height

We use the classical fact that $[\mathbb Q(\zeta_n):\mathbb Q]=\varphi(n)$ for all $n\ge1$.

*Proof of Theorem 4.* Put $\zeta=e^{2\pi\mathrm ir}=\zeta_b^{ a}$. Because $\gcd(a,b)=1$, $\zeta$ is a primitive $b$-th root of unity. Put

$$
y=\frac{\zeta-1}{\zeta+1}=\mathrm i\tan(r\pi),\qquad\kappa=\frac{\omega-1}{\omega+1}=\mathrm i\tan\frac\pi N .
$$

The denominators are not $0$, because $\lvert r\rvert<\frac12$ and $N\ge3$. Also $\kappa\ne0$. Hence $t=y/\kappa$ lies in $\mathbb Q(\zeta_b,\zeta_N)=\mathbb Q(\zeta_L)$. Conversely $y=\kappa t$ lies in $\mathbb Q(\zeta_N,t)$. Since $y\ne1$, $\zeta=(1+y)/(1-y)$ lies there too. So $\mathbb Q(\zeta_N,t)$ contains $\zeta_N$ and $\zeta_b$ and is equal to $\mathbb Q(\zeta_L)$. The degree follows from the classical fact.

If $t$ lies in a number field $F$, then $\varphi(L)=[\mathbb Q(\zeta_N,t):\mathbb Q]\le[F:\mathbb Q]\varphi(N)$. Only finitely many $L$ satisfy this, since $\varphi(L)\to\infty$ as $L\to\infty$. So there are finitely many $b\le L$ and finitely many $r=a/b$ with $\lvert r\rvert<1/N$. ∎

**Lemma A.** Let $N\mid L$ and $\varphi(L)=\varphi(N)$. Then $L=N$, or $N$ is odd and $L=2N$. Consequently every root of unity $\xi\in\mathbb Q(\zeta_N)$ satisfies $\xi^{2N}=1$, and $\xi^N=1$ if $N$ is even.

*Proof.* Let $L=Nk$. From $\varphi(n)=n\prod_{p\mid n}(1-\frac1p)$ we get $\varphi(Nk)\ge\varphi(N)\varphi(k)$, because a prime that divides both $N$ and $k$ contributes its factor $1-\frac1p<1$ once on the left and twice on the right. So $\varphi(k)=1$ and $k\in\lbrace1,2\rbrace$. If $N$ is even, $2N$ has the same prime divisors as $N$, and $\varphi(2N)=2\varphi(N)$. So $k=2$ is possible only for odd $N$.

Let $\xi\in\mathbb Q(\zeta_N)$ have order $m$ and let $L=\mathrm{lcm}(m,N)$. The group generated by $\xi$ and $\zeta_N$ is a finite subgroup of the multiplicative group of $\mathbb C$. So it is cyclic, and its order is a multiple of $L$. Hence $\zeta_L\in\mathbb Q(\zeta_N)$ and $\varphi(L)\le\varphi(N)$. Since $\varphi(L)\ge\varphi(N)$ by the inequality above, equality holds, and $m$ divides $L\in\lbrace N,2N\rbrace$. ∎

*Proof of Theorem 5.* Let $t\in K_N$ be a closing height, with $r=a/b$ and $L$ as in Theorem 4. Then $\mathbb Q(\zeta_N,t)=\mathbb Q(\zeta_N)$, so $\varphi(L)=\varphi(N)$. By Lemma A there are two cases. Either $b\mid N$; then $\lvert a\rvert<b/N\le1$ and $a=0$. Or $N$ is odd, $b\mid2N$ and $b\nmid N$; then $\lvert a\rvert<b/N\le2$, so $a=0$, or $\lvert a\rvert=1$ and $b>N$, which means $b=2N$. So $r=0$, or $N$ is odd and $r=\pm\frac1{2N}$. These are the heights $0$ and $\pm\tau_N$.

By Theorem 3 the values at $r=0,\frac1{2N},-\frac1{2N}$ are $e^{\mathrm i\pi}$, $e^{\mathrm i\pi/2}$ and $e^{3\mathrm i\pi/2}$. If $N$ is odd, $\cos\frac\pi N=-\cos\frac{(N-1)\pi}N=-\frac12\bigl(\zeta_N^{(N-1)/2}+\zeta_N^{-(N-1)/2}\bigr)$ lies in $K_N$, and so does $\tau_N$. ∎

*Remark (degree of $\tau_N$).* Since $\cos\frac\pi N=\tau_N/(1-\tau_N)$, the numbers $\tau_N$ and $\cos\frac\pi N$ generate the same field, the real part of $\mathbb Q(\zeta_{2N})$. So $\tau_N$ has degree $\varphi(2N)/2$ over $\mathbb Q$. This is $\varphi(N)/2$ for odd $N$ and $\varphi(N)$ for even $N$. For even $N$ the heights $\pm\tau_N$ also close after four rounds, but they do not lie in $K_N$.

*Proof of Corollary 6.* $\mathbb Q\subseteq K_N$, so Theorem 5 leaves $t=0$ and, for odd $N$, $t=\pm\tau_N$. The number $\tau_N$ is rational if and only if $\varphi(2N)=2$, that is, $2N\in\lbrace3,4,6\rbrace$, and so $N=3$. Indeed $\tau_3=\frac{1/2}{3/2}=\frac13$. The orders of $-1$ and $\pm\mathrm i$ are two and four. ∎

*Remark (tetrahedron).* Take $N=3$ and $t=-\frac13$. Two stations have dot product $\frac89\cos\frac{2\pi}3+\frac19=-\frac13$. A station and the pole of height $1$ also have dot product $-\frac13$. So the three stations and this pole are the vertices of a regular tetrahedron. For $t=\frac13$ the same holds with the other pole. The stations are then the corners of one of its four faces. Projected to the sphere, a face has area $4\pi/4=\pi$, and half of it is the phase angle $\pi/2$.

*Remark (a statement about tangents).* Corollary 6 can be read without any loop. If $N\ge3$ and $r$ is rational with $0<r<\frac1N$, then $\tan(r\pi)/\tan\frac\pi N$ is rational only for $N=3$ and $r=\frac16$. Since $\frac{\sin(x-y)}{\sin(x+y)}=\frac{\tan x-\tan y}{\tan x+\tan y}$, the same holds for the ratio $\sin(r\pi-\frac\pi N)/\sin(r\pi+\frac\pi N)$.

## 5. The smooth loop and the height $\theta^\ast$

*Proof of Proposition 7.* (a) $e^{-\mathrm i\pi(1-t)m}=1$ if and only if $m(1-t)/2$ is an integer. Some $m\ge1$ has this property if and only if $t$ is rational, and the least one is the denominator.

(b) Let $h(x)=\arctan(t\tan x)$ for $0\le x<\frac\pi2$. Then $h(0)=0$ and

$$
h'(x)=\frac t{1-(1-t^2)\sin^2x}=t+t(1-t^2)x^2+O(x^4)\qquad(x\to0).
$$

With $x=\frac\pi N$ we have $A_N(t)=\pi-\pi h(x)/x$. The expansion gives $h(x)/x=t+\frac13t(1-t^2)x^2+O(x^4)$, hence both limits. For $t>0$ the function $h'$ is strictly increasing on $[0,\frac\pi2)$, so its mean value $h(x)/x$ over $[0,x]$ is strictly increasing in $x$, and $A_N(t)$ is strictly increasing in $N$. For $t<0$ the sign of $h$ changes, and for $t=0$ we have $h=0$. ∎

*Proof of Theorem 8.* By Theorem 4 every closing height of a station loop lies in $\mathbb Q^{\mathrm{ab}}$. By Proposition 7(a) every height at which the smooth loop closes is rational. This proves the first sentence. All elements of $\mathbb Q^{\mathrm{ab}}$ are algebraic, so transcendental heights are covered.

*The height $\theta^\ast$.* The function $\cos x-x$ has the derivative $-\sin x-1\le0$ with isolated zeros, so it is strictly decreasing. It is $1$ at $x=0$ and negative at $x=1$. So there is exactly one real solution $\theta^\ast$, and $0<\theta^\ast<1$. Suppose $\theta^\ast$ were algebraic. Then $\mathrm i\theta^\ast$ is a nonzero algebraic number, and $e^{\mathrm i\theta^\ast}$ is transcendental by the theorem of Hermite and Lindemann. But $e^{\mathrm i\theta^\ast}=\theta^\ast+\mathrm i\sqrt{1-\theta^{\ast2}}$ would be algebraic, a contradiction. If $2\theta^{\ast2}-1$ were algebraic, $\theta^\ast$ would be algebraic too.

*The height $2^{-1/3}$.* The field $\mathbb Q(\zeta_n)$ is a Galois extension of $\mathbb Q$ with an abelian group, so all its subfields are Galois over $\mathbb Q$. The field $\mathbb Q(2^{-1/3})$ is real and has degree 3, and the other two roots of $2x^3-1$ are not real. So it is not Galois over $\mathbb Q$ and lies in no $\mathbb Q(\zeta_n)$. ∎

*Remark (no gap around $\theta^\ast$).* Closing heights are dense, so some of them are as close to $\theta^\ast$ as one likes. For $N=12$ and denominators of $r$ below 400 the nearest one has $r=\frac{15}{241}$, at distance $1.06\cdot10^{-4}$ from $\theta^\ast$. No numerical value of $\theta^\ast$, however precise, can prove Theorem 8. It is also not enough to know that $\theta^\ast$ is irrational: $\tau_5=\cos36^\circ/(1+\cos36^\circ)=1/\sqrt5$ is irrational and closes the loop of five stations.

## 6. Literature and what is new

- The product $P_N$ goes back to V. Bargmann, *Note on Wigner's theorem on symmetry operations*, Journal of Mathematical Physics 5 (1964), 862–868, [doi:10.1063/1.1704188](https://doi.org/10.1063/1.1704188). That its phase is half of a spherical area is due to S. Pancharatnam, *Generalized theory of interference, and its applications*, Proceedings of the Indian Academy of Sciences, Section A 44 (1956), 247–262, [doi:10.1007/BF03046050](https://doi.org/10.1007/BF03046050). For the smooth loop see M. V. Berry, *Quantal phase factors accompanying adiabatic changes*, Proceedings of the Royal Society of London A 392 (1984), 45–57, [doi:10.1098/rspa.1984.0023](https://doi.org/10.1098/rspa.1984.0023). The link between products of this kind and the smooth phase is treated by N. Mukunda and R. Simon, *Quantum kinematic approach to the geometric phase, I*, Annals of Physics 228 (1993), 205–268, [doi:10.1006/aphy.1993.1093](https://doi.org/10.1006/aphy.1993.1093).
- By the remark in section 3, the formula of Theorem 2 is the classical area of a regular spherical polygon.
- That $\cos\frac\pi N$ is rational only for $N=3$ (if $N\ge3$) is a case of a theorem of I. Niven, *Irrational Numbers*, Carus Mathematical Monographs 11, 1956. The degrees of $2\cos(2\pi k/n)$ are in D. H. Lehmer, *A note on trigonometric algebraic numbers*, American Mathematical Monthly 40 (1933), 165–166, [doi:10.2307/2301023](https://doi.org/10.2307/2301023). The degree of $\mathbb Q(\zeta_n)$ and Lemma A are textbook facts, see L. C. Washington, *Introduction to Cyclotomic Fields*, chapter 2.
- Rational ratios of sines of rational angles belong to a larger subject. G. Myerson, *Rational products of sines of rational angles*, Aequationes Mathematicae 45 (1993), 70–82, [doi:10.1007/BF01844426](https://doi.org/10.1007/BF01844426), classifies the rational products of three and of four such sines.
- Section 38.8 of the book contains the numerical values for $N=3$, $N=12$ and the smooth loop, and a derivation of the monotone growth in Proposition 7(b), also for real $N\ge2$, together with error terms and the optimality of equal spacing. [Section 24.4](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch24-s04-cosine-and-spherical-fixed-points.md) states that $\theta^\ast$ is transcendental. In the book the letter $t$ stands for the weight of the second coordinate, which is $\frac{1-t}2$ in the notation of this note. Here $t$ is the height on the sphere.
- Two facts used above are checked in Lean: [`latitude_dot`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Information/BargmannImaginaryMaximizers.lean#L318), the value of the overlap $w$, and [`bargmann_path_product`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Information/BargmannImaginaryMaximizers.lean#L750), the product formula for the trace.

Added here are the classification of closing heights (Theorems 3 and 5), the field generated by a closing height (Theorem 4), the list of rational heights (Corollary 6), the contrast with the smooth loop, and the answer for $\theta^\ast$ (Theorem 8). The arguments are short and use only standard facts. A short search found no source that states these results, and no claim of priority is made. The theorems are written proofs and have not been checked by a proof assistant, apart from the two facts just named. Two classical theorems are quoted without proof: $[\mathbb Q(\zeta_n):\mathbb Q]=\varphi(n)$, and the theorem of Hermite and Lindemann, which is needed only for $\theta^\ast$.

## 7. Finite checks

The program [station-loop-closing-heights.py](station-loop-closing-heights.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/station-loop-closing-heights.py
```

It prints one line per check and ends with `21 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time.

| Statement | Range checked | Arithmetic |
| --- | --- | --- |
| Lemma 1, excluded cases | trace of the product of projections, $N=3,\dots,24$, all 35 heights with denominator at most 7; $t=\pm1$ and $N=2$ | exact in $\mathbb Q(\zeta_N)$ |
| Lemma 1, Theorem 2 | $N=3,\dots,30$, 39 heights | 60 decimal digits |
| Theorem 3 | the 3222 heights with order $q=2,\dots,24$ for $N=3,\dots,20$ | 60 decimal digits |
| Theorem 4 | 375 heights with $N\le13$, $b\le60$, $\varphi(L)\le24$: the elements $\zeta_N^it^j$ that should form a basis are independent | exact, coefficients modulo $2^{31}-1$ |
| Theorem 5 | the heights of the previous line; all $r=a/b$ with $b\le13N$, $N=3,\dots,40$; the values at $0,\pm\tau_N$ for $N\le200$; the degree of $\tau_N$ for $N\le25$ | exact, except for the values |
| Theorem 5 | random sample of 1592 heights in $K_N$, $N=5,\dots,25$ | orders in prime fields |
| Corollary 6 | all rational $t$ at once: the equation $(w/\overline w)^{2N}=1$ is solved in $\mathbb Q$ for $N=3,\dots,40$, and without Lemma A for all possible orders when $N\le12$ | exact |
| Corollary 6 | all rational heights with denominator at most 30, $N=3,\dots,40$; the tetrahedron | orders in prime fields; fractions |
| Proposition 7 | all heights with denominator at most 30; $N\le300$ for four heights | exact; 60 decimal digits |
| Theorem 8 | sign change of $\cos x-x$ at $\theta^\ast$, the numbers printed in section 38.8, the approximation $r=\frac{15}{241}$; $t=2^{-1/3}$ for $N=3,\dots,30$ | 60 decimal digits; orders in prime fields |

The check with prime fields works as follows. If $w/\overline w$ is a root of unity, its images in fields $\mathbb F_P$ of large prime order $P$ all have the same order. Two different orders show that it is not a root of unity. Independence modulo a prime implies independence over $\mathbb Q$. Ordinary floating point numbers are used only to search for the nearest height $r=\frac{15}{241}$ and to select and label the random sample.

The computations cover finite ranges of $N$ and of denominators only. That no other rational height closes for any $N$ rests on the proof of Corollary 6. The transcendence of $\theta^\ast$ cannot be tested numerically and rests on the theorem of Hermite and Lindemann.
