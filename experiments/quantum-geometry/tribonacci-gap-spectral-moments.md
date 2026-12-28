# Exact spectral moments of the first-order Tribonacci gap widths

This supplements [the fixed-word near-uniform theorem](tribonacci-periodic-limit-gaps.md) (Theorem 1(iv), Sections 1 and 2.2, archived at [fbe3b6bb](https://github.com/the-omega-institute/trureturing-experiments/blob/fbe3b6bb9edde4b40f90001464642b159397b957/experiments/quantum-geometry/tribonacci-periodic-limit-gaps.md)) and [the direct Bessel bound](tribonacci-gap-slope-budget.md), merged at [8160ef50](https://github.com/the-omega-institute/trureturing-experiments/blob/8160ef50cc7ebe456c79644f99c06611e09a33f3/experiments/quantum-geometry/tribonacci-gap-slope-budget.md). The purpose is to close the symbolic spectral-completeness step that the latter explicitly leaves open. We use established results about the literal substitution dynamical system, not diffraction at physical tiling positions.

## 1. Statement

Keep the substitution $\sigma(A)=AB,\ \sigma(B)=AC,\ \sigma(C)=A$, its fixed word $W$, the actual hopping weights $k(A)=2,k(B)=1,k(C)=0$, and $t=\beta^{-1}$, where $t+t^2+t^3=1$. The set of distinct nonzero labels modulo one is $G\setminus\{0\}$, where $G=\mathbb Zt+\mathbb Zt^2\bmod 1$. Write
$$
\widehat c(\nu)=\lim_{N\to\infty}N^{-1}\sum_{j<N} k(W_j)e^{2\pi i\nu j},\qquad s_\nu=4|\widehat c(\nu)|.
$$
The pinned theorem identifies $s_\nu$ with the fixed-label limit of gap width divided by $1-\rho$ (zero width when the gap is absent). Define the finite, nonnegative, mirror-symmetric measure on the circle
$$
\mathcal M=\sum_{\nu\in G\setminus\{0\}}s_\nu^2\,\delta_\nu.
$$
Its finiteness already follows from the Bessel proof. The stronger result is
$$
\int \cos(2\pi h\nu)\,d\mathcal M(\nu)
=16\left(\mathbb E[k(W_0)k(W_h)]-(2t+t^2)^2\right)\qquad(h\ge0).
$$
Here the expectation is with respect to the unique invariant probability of the symbolic shift, equivalently the fixed-word limit of the corresponding local observable. In particular the first three moments, divided by 16, are
$$
6t+t^2-3,\qquad10t+4t^2-7,\qquad5t+2t^2-3.
$$
Thus the earlier Bessel inequality is an exact equality. All cosine moments are computable exactly in $\mathbb Z[t]$ by the integer supertile formula in Section 4, without estimating individual Fourier coefficients or any transcendental constant. They determine the measure $\mathcal M$ uniquely.

## 2. The eigenfrequency set and the actual fixed word

The primitive substitution above has pure point measure spectrum by Rauzy's measurable torus representation for this precise substitution (Rauzy, 1982; Durand–Petite, 2023, Section 1). We also use Host's theorem that the measurable substitution eigenfunctions have continuous representatives here (Host, 1986, Theorem 1.4(i); Durand–Petite, Section 2.6). Its hypotheses hold: the three images are distinct, the substitution is primitive and aperiodic (its irrational letter frequencies already preclude periodicity), and primitive aperiodic substitutions are recognizable. The incidence matrix has determinant one and its characteristic polynomial is $x^3-x^2-x-1$; thus Durand–Petite Proposition 2.3 supplies continuous eigenvalues with frequencies equal to the letter frequencies. In particular $t,t^2$ are eigenfrequencies, hence so is their integer group modulo one. We give a direct converse to avoid any ambiguity about the coordinates of the torus representation.

Let $\nu$ be a measurable eigenfrequency and choose a continuous representative of its eigenfunction, normalized to modulus one by minimality. The word contains $AA$ (for example in $ABACABAAB$), so it contains $\sigma^n(A)\sigma^n(A)$ for every $n$. Corresponding middle positions of the two blocks agree on centered windows whose radii tend to infinity. Their separation is $T_n=|\sigma^n(A)|$. Continuity of the eigenfunction and the eigen-equation imply $e^{2\pi i\nu T_n}\to1$. This argument can be carried out in the two-sided language: the finite words occur in points of the two-sided minimal subshift, and the comparison uses only their agreeing central windows.

Choose integers $p_n$ with $\nu T_n-p_n\to0$. The sequence $T_n$ starts at $1,2,4$ and satisfies the Tribonacci recurrence. The integer residual $p_{n+3}-p_{n+2}-p_{n+1}-p_n$ tends to zero and is eventually zero. Thus
$$
\sum_{n\ge0}p_nz^n=\frac{P(z)}{1-z-z^2-z^3},\quad P\in\mathbb Z[z],\qquad
\sum_{n\ge0}T_nz^n=\frac{1+z+z^2}{1-z-z^2-z^3}.
$$
The difference series with coefficients $\nu T_n-p_n$ is analytic for $|z|<1$, since the coefficients are bounded. Multiplying by the denominator gives an analytic equality there (it holds first in a smaller disk), and evaluating at $z=t$ yields $\nu(1+t+t^2)=P(t)$. As $1+t+t^2=1/t$, we have $\nu=tP(t)\in\mathbb Z[t]$. Reduction modulo the monic cubic shows that the eigenfrequency lies in $G$. This is the same residue principle as Rauzy's Section 7.1, applied directly to the lengths $1,2,4,\ldots$.

For the fixed-word coefficients, take a two-sided point $x$ with future $W$; such an extension exists by recurrence and compactness of the subshift. Denote the shift by $S$ and the observable $K(x)=k(x_0)$. For each $\nu\in G$, choose a modulus-one continuous eigenfunction $\psi_\nu$ with $\psi_\nu\circ S=e^{-2\pi i\nu}\psi_\nu$. Unique ergodicity applied to the continuous function $K\overline{\psi_\nu}$ gives
$$
\langle K,\psi_\nu\rangle=\overline{\psi_\nu(x)}\,\widehat c(\nu)
$$
with the convention that the inner product is linear in its first argument. In particular their absolute values agree. This step uses continuity, not a claim that a specified fixed word is generic for arbitrary measurable functions. Ergodicity gives one-dimensional eigenspaces, and pure point spectrum gives the complete orthonormal eigenbasis.

## 3. Parseval and the cosine moments

The coefficient of the constant function is $\mu=2t+t^2$. Expanding $K-\mu$ in the complete eigenbasis yields
$$
\langle (K-\mu)\circ S^h,K-\mu\rangle
=\sum_{\nu\ne0}|\widehat c(\nu)|^2 e^{-2\pi i h\nu}.
$$
The sum is absolutely convergent by the Bessel bound; reality and mirror symmetry give the cosine version. The frequency-zero moment is $\mathbb E[K^2]-\mu^2=4t+t^2-(3-2t)=6t+t^2-3$, using $t^4=2t-1$.

The allowed bigrams are $AA,AB,BA,AC,CA$. Each $B$ and $C$ is flanked by $A$: this follows from the substitution images and the fact that every image starts with $A$. Every other bigram is consequently excluded, and all five occur in the fixed word. Their limiting frequencies are $f_{AB}=f_{BA}=t^2,\ f_{AC}=f_{CA}=t^3,\ f_{AA}=1-2t^2-2t^3=2t-1$. Therefore $\mathbb E[K(K\circ S)]=4(2t-1)+4t^2$, giving the moment at lag one.

For lag two the exact allowed triple frequencies, obtained by counting starts within each substituted letter block (and dividing by the mean substituted length $\beta$), are
$$
f_{ABA}=t^2,\ f_{ACA}=t^3,\ f_{BAB}=t^5,\ 
f_{BAC}=f_{CAB}=t^3,\ f_{BAA}=f_{AAB}=t^4.
$$
Indeed starts at the first position of $\sigma(A),\sigma(B),\sigma(C)$ give $ABA,ACA,AAB$, respectively; the $C$ case uses that the next source letter is $A$. Starts at the second position of $\sigma(A),\sigma(B)$ use the source pairs $AA,AB,AC,BA$ and yield $BAB,BAC,BAA,CAB$, respectively. These exhaust starts. Thus $\mathbb E[K(K\circ S^2)]=4t^2+4t^3+t^5+4t^4=3t+2t^2$, giving the claimed lag-two moment.

## 4. An exact finite formula for every lag

For an integer $h\ge0$, choose $n$ such that each block $U_a=\sigma^n(a)$ has length greater than $h$. For each letter and allowed pair, take integer counts weighted by $k$:
$$
P_a(h)=\sum_{0\le j<|U_a|-h} k(U_a[j])\,k(U_a[j+h]),\qquad
Q_{ab}(h)=\sum_{|U_a|-h\le j<|U_a|} k(U_a[j])\,k(U_b[j+h-|U_a|]).
$$
For $h=0$ the second sum is empty. Since all block lengths exceed $h$, an interval of lag $h$ crosses at most one boundary. The fixed word is its own substitution by $\sigma^n$. Each start in a full source block contributes either its internal term in $P_a$ or one term in the boundary sum $Q_{ab}$ for the next letter $b$. The density of source letters $a$ is $f_a=(t,t^2,t^3)_a$; the density of source pairs is the bigram distribution above. In a prefix of $m$ source letters, total substituted length divided by $m$ tends to $\sum_a f_a|U_a|=\beta^n$, by the frequency eigenvector of the incidence matrix. The terminal incomplete contribution is bounded independently of $m$ for this fixed $n,h$, hence vanishes on dividing by the length. This proves
$$
\mathbb E[K(K\circ S^h)] = t^n\left(\sum_a f_a P_a(h)+\sum_{ab} f_{ab}Q_{ab}(h)\right).
$$
All arithmetic on the right is in $\mathbb Z[t]$, with the cubic relation providing exact reduction to degree at most two. The formula uses three finite supertiles and five boundary types, rather than enumerating the spectrum. It is independent of the admissible level $n$. [Exact replay](replay/tribonacci-gap-spectral-moments.py) checks 65 finite-word partitions, 130 level identities and 11 explicit polynomial moments; this is a finite control on the combinatorial formula, not a proof of spectral purity.

Since $\mathcal M$ is symmetric, its sine moments vanish and the cosine moments specify all its Fourier coefficients. Trigonometric polynomials are dense in the continuous functions on the circle, so they determine the finite measure uniquely. More explicitly, with $M_h=\int e^{2\pi i h\nu}\,d\mathcal M(\nu)$, for any fixed label $\nu_0$ one has
$$
s_{\nu_0}^2=\lim_{L\to\infty}\frac{1}{L}\sum_{h=0}^{L-1} M_h e^{-2\pi i h\nu_0}.
$$
To see this, integrate the finite geometric average against $\mathcal M$: it is bounded by one, tends to one on the target singleton, and tends to zero elsewhere. This reconstructs the atomic masses as limits; it does not supply a uniform convergence rate or nonzero lower bound.

## Scope and references

This is a written analytical derivation with independent mathematical review and exact combinatorial controls. The spectral inputs are established theorems cited below. It answers the exact fixed-word Parseval question and gives the entire moment sequence of squared first-order slopes. It does not prove that all labels have nonzero amplitudes, a uniform gap-opening threshold, or any interchange of summation with the finite-$\rho$ width limit. Nothing here is a Lean formalization or a claim of priority for the underlying spectral theory.

- G. Rauzy, *Nombres algébriques et substitutions*, Bull. Soc. Math. France 110 (1982), 147–178. [Primary paper](https://www.numdam.org/article/BSMF_1982__110__147_0.pdf), especially Sections 1 and 7.1.
- B. Host, *Valeurs propres des systèmes dynamiques définis par des substitutions de longueur variable*, Ergodic Theory and Dynamical Systems 6 (1986), 529–540, Theorem 1.4(i). [DOI](https://doi.org/10.1017/S0143385700003679).
- F. Durand and S. Petite, *Conjugacy of unimodular Pisot substitution subshifts to domain exchanges*, Annales Henri Lebesgue 6 (2023), 1259–1289, [DOI](https://doi.org/10.5802/ahl.188), Section 1 (the particular Tribonacci pure point result), Section 2.6 and Proposition 2.3 (continuous eigenvalues and frequencies). The more general finite-extension theorem alone is not the pure point input.
