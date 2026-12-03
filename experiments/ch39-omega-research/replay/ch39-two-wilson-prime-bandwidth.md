# The first prime-power bands of two native Wilson loops

For the original Wilson loops $F_{12},F_{15}$ and the carriers $m=16,17,18$, the exact compact-band arithmetic response has rank one for $0<B\le B_1$ and rank two for $B_1<B\le 1/512$. Here $B$ is the **half-bandwidth in angular frequency**, and
$$
B_1=2(b-a)-\log(19/17)\in[0.000127578090,0.000127578091].
$$
At $B=B_1$ the edge of the band reaches $\log 19$ in column 17. The chosen cubic spline gives zero weight at the edge. Immediately above $B_1$ the $16,17$ minor is positive. The first change in rank therefore occurs at the same threshold as the first contact, with rank one at the threshold itself. The result is a written derivation with exact rational and Arb certificates for the finite calculation.

## Original loops and explicit-formula normalization

Use the nineteen-point shell of squared radius $867$ and the original steps $(U,V,U^{-1},V^{-1},[U,V]^{-1})$. Set
$$
\theta_d=\arccos(1-d/1734),\qquad
a=\theta_{724}-\theta_{244},\quad b=\theta_{804}-\theta_{244},\quad
s=\frac{3822025}{12563572}.
$$
With $A(t)=\sin^2(at)$, $D(t)=\sin^2(bt)$ and $E(t)=sA(t)D(t)$, the original two Wilson actions are $F_{12}=2E$ and $F_{15}=8E(A-E)$. They are the unit-stiffness half-trace deficits of $[U,V]$ and $[U,[U,V]^{-1}]$. Write $F_j(t)=\sum_{u,v}c^{(j)}_{uv}e^{2it(ua+vb)}$, with rows in order $12,15$. For $h_r(u)=(-1)^u4^{-r}\binom{2r}{r+u}$ on $|u|\le r$ and zero elsewhere, the coefficient vectors and the Haar vector are
$$
c_{uv}=\binom{2s\,h_1(u)h_1(v)}
                    {8s\,h_2(u)(h_1(v)-s\,h_2(v))},\qquad
c=c_{00}=\binom{s/2}{3s/2-9s^2/8}.
$$
The second entry is nonzero on all 25 modes with $|u|,|v|\le2$. These are the original coefficients at the pinned source, with a carrier applied to each row. [Original rank calculation and loop words at 56267a6](https://github.com/the-omega-institute/trureturing-experiments/blob/56267a6cfc30d583398329e3e0e51466668602b1/experiments/ch39-omega-research/replay/ch39-prime-weighted-spectral-rank.md)

Take the transform $\widehat H(\xi)=\int_{\mathbb R}H(t)e^{-it\xi}\,dt$ and inverse with factor $1/(2\pi)$. Put $\operatorname{sinc}z=\sin z/z$, with value $1$ at zero, and take
$$
h_B(t)=\frac{3B}{8\pi}\operatorname{sinc}^4(Bt/4).
$$
Its transform $W_B$ is the convolution of four uniform probability densities on $[-B/4,B/4]$, divided by its value $4/(3B)$ at zero. Thus $W_B(0)=1$ and, for $r=|\xi|/B$,
$$
W_B(\xi)=\begin{cases}
1-6r^2+6r^3,&0\le r\le 1/2,\\
2(1-r)^3,&1/2\le r\le 1,\\
0,&r\ge1 .
\end{cases}
$$
It is even, $C^2$, and positive in the open band. The test for each entry is the even real function $H_{jm}(t)=h_B(t)F_j(t)\cos(t\log m)$. This amounts to taking the even part of the original complex carrier against the even loop. For $\lambda_{muv}=\log m+2(ua+vb)$ we get
$$
\widehat H_{jm}(\xi)=\frac12\sum_{u,v}c^{(j)}_{uv}
            \big[W_B(\xi-\lambda_{muv})+W_B(\xi+\lambda_{muv})\big].
$$
All logs are natural. The frequency variable multiplies the zeta ordinate directly in the exponent. In the convention $e^{-2\pi i t x}$ the half-bandwidth and every contact distance are divided by $2\pi$. The factor $3B/(8\pi)$ fixes the weight's integral at one.

For this $H=H_{jm}$ the Guinand–Weil formula reads
$$
\begin{aligned}
Z(H)&=\sum_{\rho}H((\rho-\tfrac12)/i)=P(H)+\mathcal A(H)-\frac{1}{2\pi}\sum_{q\ge2}
   \frac{\Lambda(q)}{\sqrt q}\big[\widehat H(\log q)+\widehat H(-\log q)\big],\\
P(H)&=H(i/2)+H(-i/2),\\
\mathcal A(H)&=\frac{1}{2\pi}\int_{\mathbb R}H(t)
  \left(\Re\frac{\Gamma'}{\Gamma}(\tfrac14+it/2)-\log\pi\right)\,dt .
\end{aligned}
$$
The test is entire and has $O((1+|\Re t|)^{-4})$ decay in each fixed horizontal strip. The zero sum covers all nontrivial zeros with multiplicity and converges absolutely, by the zero-counting bound $N(T)=O(T\log T)$. Under classical RH it equals $2\sum_{\gamma>0}H(\gamma)$ over actual positive ordinates with multiplicity. Guinand–Weil in its complex-point form applies unconditionally, as does the finite arithmetic evaluation. [Guinand–Weil normalization on RH, Lemma 5](https://arxiv.org/abs/1309.1526) · [Archived finite critical-line convention](素数二单窗整壳判定只需有限临界线认证.md)

The matrix computed here is $M_{jm}=2\pi\sqrt m\,\big[P(H)+\mathcal A(H)-Z(H)\big]$. The subtraction and sign give
$$
M_{\bullet m}=\sqrt m\sum_{u,v} c_{uv}\sum_{q=p^k}
 \frac{\log p}{\sqrt q}
 \big[W_B(\log q-\lambda_{muv})+W_B(\log q+\lambda_{muv})\big].
\tag{1}
$$
In particular a central $16=2^4$ contributes $\log 2$, a central $17$ contributes $\log17$, and $18$ contributes zero at its carrier. The all-zero readout before correction is $Z(H)$, with both analytic terms included as in the formula. The spectral window, carriers and subtraction prescribe a mathematical comparison of the loops.

## Exhaustive contacts, rank and boundary behavior

The two replays bound $|\lambda_{muv}|+1/512<\log 1024$ and $|\lambda_{muv}|>1/512$ on all 75 packets. They enumerate all 198 prime powers from $2$ to $1024$ inclusive and all 29,700 signed packet–atom pairs. The rational path encloses arcs with the binomial series for $\arcsin$, and logs with the $\operatorname{atanh}$ series on $[1,2]$ after extracting a power of two. The Arb path uses $\arccos$ and $\log$ directly and builds the prime powers from a sieve. The only negative centers are the modes $(-2,-2)$ in each column. For a positive atom $\log q$, at most one of the two mirror distances in (1) can be within the band, since $B<\log 2$. The exact central matches are $m=q=16,17$. Every other match through $1/512$ is in this table, ordered by contact distance. Intervals have been multiplied by $10^{12}$.

| Column | Mode $(u,v)$ | Prime power | $10^{12}$ times contact distance | Coefficient |
| ---: | :---: | ---: | :---: | :--- |
| 17 | $(-1,1)$ | 19 | $[127578090,127578091]$ | $v=(s/8,s(1-s)/2)^\mathsf T$ |
| 18 | $(1,0)$ | 41 | $[1015676139,1015676140]$ | $w=(-s/4,-s+3s^2/4)^\mathsf T$ |
| 16 | $(2,2)$ | 541 | $[1260190412,1260190413]$ | $k=(0,-s^2/32)^\mathsf T$ |
| 18 | $(2,2)$ | 607 | $[1413333030,1413333031]$ | $k$ |

Every entry in the table has positive signed center. Let $B_i$ denote its contact distance, and for its column $m$ and atom $q$ put $\eta_i(B)=\sqrt{m/q}\log q\,W_B(B_i)$. All four table atoms are primes. The matrix on the whole certified range has columns
$$
\big(c\log2+\eta_3 k,\quad c\log17+\eta_1 v,\quad \eta_2 w+\eta_4 k\big).
$$
For $B\le B_1$ all $\eta_i=0$. Both nonzero columns have direction $c$ and the third is zero. This factorization holds for any admissible continuous even transform supported in $[-B,B]$ with value one at zero. The first contact is the supremum of the half-bandwidths with no intersection with the closed band. At contact any continuous compactly supported transform vanishes at the edge.

For $B_1<B\le B_2$, $\det(M_{16},M_{17})=(\log 2)\eta_1 s^2(4-7s)/64>0$. The first sideband therefore produces a genuinely independent direction. For $B_1<B\le2B_1$, $\eta_1$ has the exact factor $2(1-B_1/B)^3$. The minor has a cubic onset, with its first two derivatives matching zero across the contact. For $B_2<B\le1/512$ the $16,18$ minor is negative, since $\det(c,w)=s^2(3s-4)/32<0$, $\det(c,k)<0$ and $\det(k,w)<0$. The $\eta_2\log2\,\det(c,w)$ contribution is strictly negative and all other terms are nonpositive. The coefficient at 41 is zero in the matrix at $B_2$ itself. At $B_3$ and $B_4$ the respective new coefficients again start at zero on the boundary, while the $16,18$ minor stays negative.

## What this gives for a smoothed linear comparison

Under RH, let $N(t)$ count positive ordinates up to $t$, let $\vartheta(t)=\Im\log\Gamma(1/4+it/2)-(t/2)\log\pi$ on the continuous branch, and use the counting discrepancy $S(t)=N(t)-1-\vartheta(t)/\pi$ almost everywhere for $t>0$. The archimedean term is $2\int_0^\infty H(t)\vartheta'(t)\,dt/\pi$. Subtract it from the Stieltjes form of the zero sum and integrate by parts. The function $N(t)-\vartheta(t)/\pi$ vanishes at $0$ and has $O(\log t)$ growth at infinity, so
$$
P(H)+\mathcal A(H)-Z(H)
=P(H)-2H(0)+2\int_0^\infty S(t)H'(t)\,dt .
\tag{2}
$$
Here $H(0)=0$ for both Wilson loops. Thus the pole-adjusted signed linear functional of the counting discrepancy is exactly the finite sum (1) divided by $2\pi\sqrt m$. It isolates the $\log p$ weights with a specified band, including the $\log19$ correction above first contact.

For the original same-index comparison, use $g_n$ on the increasing branch of $1+\vartheta(g_n)/\pi=n-1/2$, write $\Delta_n=\gamma_n-g_n$, and set
$$
G=2\sum_n H(g_n),\qquad L=2\sum_n\Delta_n H'(g_n),\qquad
R=2\sum_n\Delta_n^2\int_0^1(1-u)H''(g_n+u\Delta_n)\,du .
$$
Taylor's formula gives the exact comparison
$$
L= -\frac{M_{jm}}{2\pi\sqrt m} + (P(H)+\mathcal A(H)-G)-R.
$$
These are real-ordinate sums. The cited uniform $\Delta_n=O(1)$ and the decay of the first two derivatives of $H$ ensure absolute convergence. In particular $|R|\le\sum_n\Delta_n^2\sup_{t\text{ between }g_n,\gamma_n}|H''(t)|$. The rank statements concern the exact analytic subtraction in (1) or (2). The linearized same-index readout also carries the smooth-grid and Taylor corrections shown here. [Original same-index residual, 56267a6](https://github.com/the-omega-institute/trureturing-experiments/blob/56267a6cfc30d583398329e3e0e51466668602b1/experiments/ch39-omega-research/replay/ch39-prime-power-smooth-residual.md)

There is also an arithmetic-side linear comparison. For $f=|\lambda_{muv}|>B$ and $\Psi(x)=\sum_{q\le x}\Lambda(q)$, the packet's error relative to replacing $d\Psi(x)$ by the continuous measure $dx$ is exactly
$$
\int_1^\infty x^{-1/2}W_B(\log x-f)\,d(\Psi(x)-x).
$$
The smooth contribution itself is $e^{f/2}\int_{-B}^B e^{u/2}W_B(u)\,du$. For example an empty packet has zero arithmetic response and its error is the negative of this smooth contribution. The Haar rank calculation uses the discrete measure $d\Psi$. The smooth prime baseline, the smooth zero count and the same-index midpoint grid are three distinct comparisons.

## Comparison with archived work and scope

The two-loop source gives the Haar rank-one leading term under RH for a rectangular zero cutoff and rank two at three finite hard cutoffs. Its preceding ten-plaquette calculation already lists the closest noncentral pair for column 17, namely $(-1,1)$ and 19. The same-index residual source and the later ordinate-density note derive the fixed-frequency asymptotic and its linear height correction. The new statement gives the exact maximal initial band for both Wilson rows together, proves the absence of competing atoms and mirrors at that threshold, and gives the first nonzero minor and its vanishing order at the boundary. [Ten-plaquette fixed-frequency comparison](ch39-prime-weighted-arc-characters.md) · [Ordinate density and the smoothed-midpoint asymptotic](ch39-landau-ordinate-density-correction.md)

The archived eleven-crossing study and its two-clock inversion already apply compact-band explicit formulas to harmonic channels and isolate single atoms. Its affine comparison minimizes error for three translated window centers at a fixed band. The full-shell test with a single probe also supplies finite-prefix and tail estimates, and the low-frequency study handles the packet crossing frequency zero. The Wilson torque replay sweeps contacts of an unmodulated ten-plaquette action. The archived three-window interpolation experiment separates a prime atom from a smooth density chosen to match aggregate Wilson data. The six-center Wilson comparison already tests the Chebyshev measure against polynomial-log smooth replacements at fixed bandwidth. Here the carriers are fixed integers, both native rows are retained, and the varying parameter is the common bandwidth. The novelty claim is for this specified matrix and its rank transition in the Chapter 39 archive, where the sources were compared at the pinned source and archived branch commit 9848ca570251550818dacbda95ae0a691c32c9bf. [Eleven crossings, inversion and affine comparison](黎曼显式公式中的素数幂与十一处规范交点.md) · [Single-prime shell test](素数二单窗整壳判定只需有限临界线认证.md) · [Low-frequency pole and gamma terms](六次最短弧谐波抵达零载频时的极点项与无穷位项.md) · [Ten Wilson loops](ch39-five-link-wilson-prime-torque.py) · [Density interpolation](正光滑密度可复现任意有限个十方环总读数而单带三窗能检验原子.md) · [Six-center smooth-prime comparison](六个移窗的十方环读数排除三次对数修正的线性素数主项.md)

- **Q1.** The two Wilson components supply two independent directions for the specified corrected measurements above $B_1$. Deriving the three kinetic terms, physical thresholds, Higgs mass and electroweak hierarchy still requires the action and its matching.
- **Q2.** The matrix measures Wilson actions. The chiral operator, its index and a dynamical three-family selection remain open.
- **Q3.** Two independent directions can separate coefficients in a proposed two-loop response. Coupling those directions to $D_{\rm int}(\Phi_H)$, deriving the flavor spectrum and mixing, and determining the baryon-number operators remain open.
- **Q4.** A Lorentzian continuum measure, Regge scaling, gravitational normalization and the positive cosmological scale still require their own derivation from the same action. [Original four problems at fixed book commit](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## Replay

From the archived replay directory run the following command with Python 3 and python-flint. The reference run used Python 3.12.13 and python-flint 0.9.0, with 192-bit single-threaded Arb. Three source scripts are checked against the published source commit by digest. The replay also compares the original quaternion word, the closed forms and the Fourier expansion at four heights. The JSON records outward bounds for the contacts and four rational bandwidths. The proof covers the intervals between contacts. This replay evaluates the finite arithmetic side and leaves the optional independent zero-prefix sum and its tail budget unmeasured.

    python3 -B ch39-two-wilson-prime-bandwidth.py

[Replay script](ch39-two-wilson-prime-bandwidth.py) · [Reference output](ch39-two-wilson-prime-bandwidth.json)
