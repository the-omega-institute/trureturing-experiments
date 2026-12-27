# The optical error limits when only zeta zeros may occur as heights

This note supports four paragraphs near the end of [section 38.18.4](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing*: the counts and limits for the catalogue of the zeta zeros in $[T,2T]$, their rate, the catalogue across a sorting boundary, and two exposures including the critical error budget. The continuous results are those of the [note on prime queries and sorted decoding](prime-queries-and-sorted-decoding.md), cited below as [Q]. The results are written proofs that use the published theorems named in section 1. The program `zeta-zero-catalogues.py` checks the constants and expansions numerically.

## 0. Notation

$\theta(t)=2\arctan\frac1{2t}$, so $\theta(t)=\frac1t+O(t^{-3})$ and $\theta'(t)=O(t^{-2})$. An ordinate $\gamma>0$ of a zeta zero has the gate name whose bit at $p\in\lbrace2,3,5,7,11,13\rbrace$ is the sign of $\cos(\gamma\log p)$. Zeros are counted with multiplicity. One of the four shortest prime queries of [Q] with a fixed number $r$ of admissible wrong answers is used. The estimate of the height may be any real number, and $E_T$ is the smallest possible worst-case absolute error for the ordinates in $[T,2T]$. The gate name and the height of an ordinate are tied together. So the bounds of [Q] for independent names and heights are upper bounds here, and the question is whether zeros attain them.

## 1. Zeros with prescribed names

**Theorems used.** (Z1), (Z2), (Z4) and (Z5) are results from the literature. They are neither proved in this note nor verified in Lean. (Z3) is verified in Lean. [Ti] stands for E. C. Titchmarsh, *The Theory of the Riemann Zeta-Function*, 2nd ed., revised by D. R. Heath-Brown, Oxford 1986.

(Z1) *Riemann–von Mangoldt formula*: $N(t)=\frac t{2\pi}\log\frac t{2\pi}-\frac t{2\pi}+O(\log t)$ ([Ti], chapter IX). (Z2) *Landau's formula*: for every fixed real $x>1$, $\sum_{0<\gamma\le T}x^\rho=-\frac T{2\pi}\Lambda(x)+O_x(\log T)$, where $\Lambda(x)=0$ if $x$ is not a prime power (E. Landau, "Über die Nullstellen der Zetafunktion", Math. Ann. 71, 1911). (Z3) All non-trivial zeros have real part $\frac12$. This is the frozen Lean declaration `D5/S3/Zeros/GRH.riemannHypothesis` of the formalization repository. (Z4) *Littlewood's bound*: since (Z3) holds, $N(t)=\frac t{2\pi}\log\frac t{2\pi}-\frac t{2\pi}+O\bigl(\frac{\log t}{\log\log t}\bigr)$ ([Ti], section 14.13). (Z5) *Van der Corput's second derivative test*: there is an absolute constant $c$ such that for every real, twice continuously differentiable $g$ on an interval $J$ with $g''\ge\lambda>0$ on $J$ or $g''\le-\lambda<0$ on $J$, $\bigl|\int_Je^{ig(s)}ds\bigr|\le c\,\lambda^{-1/2}$ ([Ti], chapter IV, lemmas on exponential integrals). Lemma 1 also uses *Weyl's criterion* for equidistribution (H. Weyl, "Über die Gleichverteilung von Zahlen mod. Eins", Math. Ann. 77, 1916). None of these statements from the literature was checked against the originals.

**Phases.** For $k\in\mathbb Z^6$, $k\ne0$, the frequency $\nu_k=\sum k_p\log p$ is not $0$, by unique factorisation. By (Z2) and (Z3), $\sum_{0<\gamma\le T}e^{i\nu_k\gamma}=O_k(T)$. For $\nu_k>0$ take $x=e^{\nu_k}$, for $\nu_k<0$ the complex conjugate.

**Minorants.** Let $\Omega$ be a non-empty open set in a torus $(\mathbb R/2\pi\mathbb Z)^n$. There is a real trigonometric polynomial $P$ with positive mean $c_0$ and $P\le\mathbf 1_\Omega$. To see this, take a continuous $f$, $0\le f\le\mathbf 1_\Omega$, $f\ne0$, with support in $\Omega$. By Weierstrass' theorem there is a trigonometric polynomial $g$ with $|f-g|\le\varepsilon$ everywhere. Put $P=g-\varepsilon$. Its mean is at least that of $f$ minus $2\varepsilon$.

**Lemma 1.** For fixed $1\le a<b\le2$ each gate name occurs for $(b-a+o(1))\,\frac{T\log T}{128\pi}$ zeros with ordinates in $(aT,bT]$.

*Proof.* The set of phases with a given name is a box of relative volume $\frac1{64}$ with a boundary of measure zero. The exponential sums are $O_k(T)=o(N(T))$. By Weyl's criterion the number up to $aT$ is $(\frac1{64}+o(1))N(aT)$. Subtract at both ends and use (Z1). $\square$

**Lemma 2.** There is a constant $C$ such that for all large $T$ each interval $[V,V+CT/\log T]\subset[T,2T]$ contains a zero of every gate name.

*Proof.* Let $P$ be a minorant for the open box of the name. The number of zeros in the interval with this name is at least $\sum P=c_0\,n+O_P(T)$, where $n$ is the number of all zeros in the interval. By (Z1) $n=\frac{CT}{2\pi}+o(T)$. So the sum is positive for large $C$. $\square$

**Lemma 3.** For each gate name and each closed box $\Omega'$ in the open box of the name there is a constant $C$ such that for all large $T$ each closed interval of length $C$ in $[T,2T]$ contains a zero with phases in the open box of the name and at distance $O(1/\log\log T)$ from a point with phases in $\Omega'$.

*Proof.* Let $P$ be a minorant for the interior of $\Omega'$. The integral of $P$ along $s\mapsto(s\log p)_p$ over an interval of length $C_0$ is $c_0C_0+O_P(1)$, since every non-zero mode has a non-zero frequency. Fix $C_0$ so large that this is positive, and let $C=C_0+2$. For a given interval $[V,V+C]\subset[T,2T]$ integrate only over $[V+1,V+1+C_0]$. So some $s$ in this inner interval has its phases in $\Omega'$. By (Z4) the closed interval of length $A/\log\log T$ centred at $s$ contains a zero if $A$ is large, because the main term grows by about $\frac A{2\pi}\cdot\frac{\log T}{\log\log T}$. For large $T$ its length is at most $2$. So it lies in $[V,V+C]$, and the zero is in $[T,2T]$. The phases change by $O(1/\log\log T)$. $\square$

## 2. One exposure in one sorting sector

**Theorem 1.** (a) Without a shift of the phase, the sharp optical error radius that still guarantees the gate name is $\frac{1+o(1)}{2\sqrt2\,T}$. (b) After the best common shift of the phase it is

$$
\frac1{\sqrt{10}}-\frac3{5\sqrt{10}\,T}+O\Bigl(\frac1{T\log T}\Bigr).
$$

(c) For an optical error bound $\kappa/T$ with fixed $\kappa\ge0$ and a phase band in one sorting sector,

$$
\frac{E_T}T=\min\Bigl\lbrace\frac12,\frac{4\kappa}{1+4\kappa}\Bigr\rbrace+O_\kappa\Bigl(\frac1{\log T}\Bigr).
$$

*Proof.* By Proposition 2 of [Q] the radius for all heights in $[T,2T]$ is $\frac1{\sqrt2}\min(\sin\ell,\cos u-\sin u)$ with the ends $\ell,u$ of the phase window. It is attained by two compatible gates, both at the height $2T$ for the first term. By Lemma 2 there are zeros with these names within $O(T/\log T)$ of $2T$. The phases change by $O(1/(T\log T))$, and so does the distance of the readings. For (a), $\ell=\theta(2T)=\frac1{2T}+O(T^{-3})$ is small, and the first term is the minimum. So the radius is $\frac1{2\sqrt2T}+O(\frac1{T\log T})$. For (b) the width is $\Delta=\theta(T)-\theta(2T)=\frac1{2T}+O(T^{-3})$, and the best position has $\tan\ell=\frac{\cos\Delta-\sin\Delta}{1+\cos\Delta+\sin\Delta}=\frac12-\frac34\Delta+O(\Delta^2)$. So $\ell=\arctan\frac12-\frac35\Delta+O(\Delta^2)$ and $\sin\ell=\frac1{\sqrt5}(1-\frac65\Delta)+O(\Delta^2)$. Divide by $\sqrt2$ and insert $\Delta$. No other position of the window is better. By section 1 of [Q] two compatible gates at one phase $\phi$ are confused by the error $f(\phi)=\frac1{\sqrt2}\min(|\cos\phi|,|\sin\phi|,||\cos\phi|-|\sin\phi||)$, which is $0$ at the multiples of $\frac\pi4$. The function $f$ does not change under $\phi\mapsto-\phi$, $\phi\mapsto\frac\pi2-\phi$ and $\phi\mapsto\phi+\frac\pi2$. If the window contains a multiple of $\frac\pi4$, the bound is $0$. Otherwise these symmetries move the window into $(0,\frac\pi4)$, and there the least value of $f$ on $[\ell,u]$ is $\frac1{\sqrt2}\min(\sin\ell,\cos u-\sin u)$, the value just maximised. By Lemma 2 there are zeros with the two names within $O(T/\log T)$ of every height in $[T,2T]$, and $f$ is Lipschitz continuous. So the bound holds for the zeros up to $O(\frac1{T\log T})$, uniformly in the shift.

(c) By Proposition 3 of [Q] the upper bound is half the largest $|t-t'|$ with $|\theta(t)-\theta(t')|\le2\arcsin\frac\kappa T$. With $t=Tx,t'=Tx'$ this is $|\frac1x-\frac1{x'}|\le2\kappa+O(T^{-2})$ for $x,x'\in[1,2]$. The largest difference has one end at $2$: $2-\frac2{1+4\kappa}=\frac{8\kappa}{1+4\kappa}$, or $1$ if this is larger than $1$. For the lower bound let $\kappa>0$. Take the heights that are extremal for $\kappa-\frac{C'}{\log T}$ and replace them by zeros of one and the same gate name within $O(T/\log T)$. For large $C'$ the readings are at distance at most $2\kappa/T$, the answer words are equal, and the difference of the heights changes by $O(T/\log T)$. $\square$

In (c) the gate name may be ambiguous, since the lower bound uses equal names and the upper bound the sorted reading.

## 3. A band across a sorting boundary

**Theorem 2.** Fix $x_0\in(1,2)$ and $\kappa>0$. Shift the phase so that the sorting boundary is at the height $t_0=Tx_0$, and let the optical error bound be $\kappa/T$. No branch bits are used. Then $E_T/T$ is the value of the formula of Proposition 4 of [Q] with

$$
A=1-\tfrac1{x_0},\quad B=\tfrac1{x_0}-\tfrac12,\quad L(u)=\bigl(\tfrac1{x_0}+u\bigr)^{-1},\quad R(v)=\bigl(\tfrac1{x_0}-v\bigr)^{-1},\quad\delta=2\kappa,
$$

up to $O_{\kappa,x_0}(1/\log T)$.

*Proof.* We have $T(\theta(Tx)-\theta(Tx_0))=\frac1x-\frac1{x_0}+O(T^{-2})$ uniformly for $x\in[1,2]$, and $T\cdot2\arcsin\frac\kappa T=2\kappa+O(T^{-2})$. The formula is Lipschitz continuous in its parameters, since $L$ and $R$ have bounded derivatives. This gives the upper bound. For the lower bound take the two heights and the two compatible gates that are extremal for $\kappa-\frac{C'}{\log T}$, and replace the heights by zeros with the two required names, by Lemma 2. The phases change by $O(1/(T\log T))$, which is covered by the margin. The common answer word depends only on the names. $\square$

For a finite set of heights and no optical error, sorting recovers the height unless two different heights have deviations with sum $0$. Each pair excludes at most one value of the shift. So all but finitely many shifts work.

## 4. Two exposures

The same gate is exposed at the phases $\phi\mp\frac\sigma T$, $\sigma>0$ fixed, in a known order, without weights, and the joint error is at most $\kappa/T$. The boundary $\frac\pi4$ is at the height $Tx_0$. By Proposition 8 of [Q] with $\lambda=1$ and $a=\sigma/T$, two heights with the deviations $z,z'$ can share an observation if and only if

$$
1-\cos(z-z')\le\frac{\kappa^2}{T^2}\qquad\text{or}\qquad1-\cos\tfrac{2\sigma}T\cos(z+z')\le\frac{\kappa^2}{T^2}.
$$

**Theorem 3.** Let $\kappa\ge0$ and $\kappa\ne\sqrt2\,\sigma$. Up to $O_{\kappa,\sigma,x_0}(1/\log T)$, $E_T/T$ is half the largest $|x-x'|$, $x,x'\in[1,2]$, with $|\frac1x-\frac1{x'}|\le\sqrt2\,\kappa$ or, if $\kappa>\sqrt2\,\sigma$, $|\frac1x+\frac1{x'}-\frac2{x_0}|\le\sqrt{2\kappa^2-4\sigma^2}$.

*Proof.* The first condition is $T|z-z'|\le\sqrt2\kappa+O(T^{-2})$. In the second one the left side is $\frac{2\sigma^2}{T^2}+\frac{(z+z')^2}2+O(T^{-4})$ for $z+z'=O(1/T)$. So it is impossible for $\kappa<\sqrt2\sigma$ and large $T$, and for $\kappa>\sqrt2\sigma$ it is $T|z+z'|\le\sqrt{2\kappa^2-4\sigma^2}+O(T^{-2})$. The rest is as in Theorem 2, with zeros of one gate name for the first condition and with two compatible names with exchanged axes for the second. For $\kappa=0$ the error is $0$. $\square$

**Theorem 4 (critical budget).** Let $\kappa=\sqrt2\,\sigma$. Put $q=\frac1{x_0}$, $M=\min(1-q,q-\frac12)$ and $D(b)=2-\bigl(\frac12+\min(b,\frac12)\bigr)^{-1}$. For all sufficiently large real $T$,

$$
\frac{E_T}T=\frac12\max\Bigl\lbrace D(2\sigma),\;\frac1{q-M}-\frac1{q+M}\Bigr\rbrace+O_{\sigma,x_0}(T^{-1/2}).
$$

*Proof.* Put $a=\sigma/T$. The second condition is now $\cos(z+z')\ge\frac{1-2a^2}{\cos2a}=1-\frac23a^4+O(a^6)$, that is

$$
|z+z'|\le\frac{2\sigma^2}{\sqrt3\,T^2}+O(T^{-4}).\tag{1}
$$

*Upper bound.* The first condition gives $|\frac1x-\frac1{x'}|\le2\sigma+O(T^{-2})$, and the largest difference is $D(2\sigma)+O(T^{-2})$. In the second one $\frac1x+\frac1{x'}=2q+O(T^{-1})$. With $\frac1x=q+m$, $\frac1{x'}=q-m+O(T^{-1})$ the difference is $\frac1{q-m}-\frac1{q+m}+O(T^{-1})$. It increases with $m\le M+O(T^{-1})$.

*Lower bound, first term.* By Lemma 3 there are zeros of one fixed gate name within $O(1)$ of any two prescribed heights in $[T,2T]$, and these zeros lie in $[T,2T]$. Prescribe heights that are extremal for $2\sigma-\frac{C'}T$.

*Lower bound, second term.* Let $\mathcal Q(s)=\theta^{-1}(2\theta(Tx_0)-\theta(s))$ be the exact mirror height of $s$. It is an involution, and $\mathcal Q'(s)=-\frac{\mathcal Q(s)^2+1/4}{s^2+1/4}$. For $s\le Tx_0$ we have $\mathcal Q(s)\ge Tx_0\ge s$ and so $\mathcal Q'(s)\le-1$. The mirror pairs in the band are given by $s\in[s_\ast,Tx_0]$ with $s_\ast=\max(T,\mathcal Q(2T))$, and the pair $(s_\ast,\mathcal Q(s_\ast))$ has the largest difference. It is $\bigl(\frac T{q+M},\frac T{q-M}\bigr)$ up to $O(T^{-1})$. Scan the interval $J=[s_\ast+1,s_\ast+1+\mathcal K\sqrt T]$. For large $T$ it lies in $[T+1,Tx_0]$, since $M>0$, and $\mathcal Q(J)\subset[Tx_0,2T-1]$, since $\mathcal Q(s)\le\mathcal Q(s_\ast)-1\le2T-1$ on $J$. Choose two compatible gates with exchanged axes, by (F3) of [Q], and a closed box inside the open box of each name. The product of the interiors is an open set in the torus with 12 coordinates $(s\log p,\mathcal Q(s)\log p)_p$. Let $P$ be a minorant for it. A mode with frequencies $\nu_k$ for $s$ and $\nu_{k'}$ for $\mathcal Q(s)$ has the phase $g(s)=\nu_ks+\nu_{k'}\mathcal Q(s)$. With $\theta(s)=\frac1s+O(s^{-3})$, and correspondingly for derivatives, $\mathcal Q$ is up to lower order the function $(\frac2{Tx_0}-\frac1s)^{-1}$. Its derivative is $-\mathcal Q^2/s^2$ and its second derivative $\frac{2\mathcal Q^3}{s^4}+\frac{2\mathcal Q^2}{s^3}$, which is positive and of the exact order $1/T$. If $k'\ne0$, then $|g''|=|\nu_{k'}|\mathcal Q''$, and (Z5) gives $\int_Je^{ig}ds=O(\sqrt T)$. If $k'=0\ne k$, the integral is $O(1)$. So $\int_JP\,ds\ge c_0\mathcal K\sqrt T-O_P(\sqrt T)>0$ for a large constant $\mathcal K$. Hence there is an $s\in J$ such that $s$ and $\mathcal Q(s)$ have their phases in the two closed boxes. As in Lemma 3, (Z4) gives zeros within $O(1/\log\log T)$ of $s$ and of $\mathcal Q(s)$ with the two names. The distances are less than $1$ for large $T$, so both zeros lie in $[T,2T]$. The sum $z+z'$ of their deviations differs from $0$ by $O(T^{-2}/\log\log T)$, and (1) holds for large $T$. So the two zeros can share an observation. Since $\mathcal Q'$ is bounded on $J$, their heights differ from the extremal pair by $O(\sqrt T)$. $\square$

First posted as discussion comments on the book repository.
