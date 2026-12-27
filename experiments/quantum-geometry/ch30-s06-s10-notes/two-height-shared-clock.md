# Two zero heights on one clock: moment reconstruction and interval certificate

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the paragraph after the endpoint cosines $c_0=32039/32761$, $c_3=979711921/1073283121$: the squared radii $0.054130,0.956889,0.989461,0.999520$ at $A=1/4$, the reconstruction of $\cos(8\arg v)$ from the moments of degree $8$ to $14$, the exclusion of simultaneous matches for $0<A\le32761/129600$, the collision when the two sweeps use separate origins, and the strictly positive tolerance to bounded additive error.

Programs: [`two-height-clock-replay.py`](two-height-clock-replay.py) (direct replay, $122$ checks) and [`two-height-clock-certificate.py`](two-height-clock-certificate.py) (interval certificate, $7583$ checks).

## Inputs

The classical Riemann hypothesis (frozen theorem `D5/S3/Zeros/GRH.riemannHypothesis`) makes the prime-2 clock $e^{i\gamma\log2/2}$ unitary. The first two positive ordinates lie in $[14.134724,14.134726]$ and $[21.022039,21.022041]$ (independently re-enclosed by `acb.zeta_zeros` at $14.1347251417\ldots$ and $21.0220396388\ldots$), so $\gamma_2-\gamma_1\in[6.887,6.888]$. The Cayley coupling of the defect, the equal-time waist paths, the gate presets, the constant offset, the gain constraints and the shared clock origin are model hypotheses stated in the book.

## Reduction

1. **Rows.** For a unit planar spin $x+iy$, the squared real Hamilton aperture $(\operatorname{Re}Lq\bar R)^2$ is a quadratic form in $(x,y)$. For a fixed right gate the eight left gates give two zero rows, two axial rows and four diagonal rows (checked from the $64$ exact coefficient rows). After the common preset the eight values per right gate are the ones in the book. Since $|v|\le1$, one upper axial row per right gate is at least $b+g/2$ and all other rows are at most that, so the minimum and the mean of a clean report identify the offset $b$ and gain $g$; equal reports must have equal $b,g$.
2. **Relative phases.** The ratio of the original spins is $(180-19i)/181$ and the $H=3$ multiplier equals it again, so the relative doubled phases are $z=((180-19i)/181)^2$ at closure and $z^2$ at $H=3$, with real parts $c_0$ and $c_3$.
3. **Moments.** For four absolute line projections of a vector of squared radius $u$ and argument $\psi$ (lines at multiples of $\pi/4$), the sum of $2k$-th powers is $M_k=4\cdot4^{-k}\binom{2k}{k}u^k$ for $k\le3$, and for $4\le k\le7$ it gains the term $8\cdot4^{-k}\binom{2k}{k-4}u^k\cos8\psi$ (Fourier expansion of $\cos^{2k}$; only modes divisible by $8$ survive the sum over the four lines). The replay checks this against the direct sums for $k=1,\dots,7$.
4. **Radii.** Write $a_j=2w_j(1-w_j)$, $A=(a_1+a_2)/2$, $h=|a_1-a_2|/(a_1+a_2)$. In a fit with relative cosine $c$ the four radius deficits are $a_j(1\pm c)$, and their averaged moments satisfy $D_1=A$, $D_2/A^2=(1+h^2)(1+c^2)$, $D_3/A^3=(1+3h^2)(1+3c^2)$, which determine the unordered pair $\{h^2,c^2\}$. Since $c_0>c_3>0$, a collision forces $h=c_3$ at closure and $h=c_0$ at $H=3$; at $A=1/4$ this gives the four radii above. From $a_j\le1/2$, $A\le1/(2(1+c_0))=32761/129600$.
5. **Angles.** The four moments $k=4,\dots,7$ are linear in $\cos8\psi_{st}$ with matrix columns $(u_{st}^4,\dots,u_{st}^7)$; its determinant is a product of fourth powers times a Vandermonde determinant in distinct radii, hence nonzero. So equal reports force, in each radius cell, equal angles up to a sign and an integer multiple of $\pi/4$.

## Interval certificate

Eliminating the fit origins, a simultaneous match requires, for some pair of cells with equal orientation signs, $\alpha_i-\alpha_j-\varepsilon_i(\beta_i-\beta_j)+[e(t_i-t_j)-\varepsilon_if(s_i-s_j)]\delta\in(\pi/4)\mathbb Z$ with $\delta=(\gamma_2-\gamma_1)\log2$, where $\alpha,\beta$ are the arguments of the closure and attenuation vectors, $e,f$ the scan-order signs and $\varepsilon$ the orientation signs; every sign assignment has such a pair. The angles are evaluated through $\arg(w+(1-w)e^{i\theta})=\theta/2+\arctan((1-2w)\tan(\theta/2))$, with half-angle tangents $19/180$ and $2r/(1-r^2)$, $r=19/180$, in outward-rounded fixed-point interval arithmetic ($\pi$ by Machin's formula; $\arctan$ and $\log2$ by series with explicit remainders). All $1024$ sign systems are excluded on $(0,1/1024]$ by a signed-derivative argument and on the rest of $(0,32761/129600]$ by subdivision into $61$ boxes (depth at most $10$). This covers the whole ordinate-gap interval.

## Positive error tolerance

Fix $g$ and let every arm gain be at least $G>0$, so $g\ge2G$ and each normalized gain $w$ lies in $[G/g,1-G/g]$. A raw row is $b$ plus the sum of two gain-weighted arm readings; let each arm reading carry an additive error of absolute value at most $\sigma$, chosen freely row by row. Let $X\in\mathbb R^{128}$ be the sorted clean report of a fit with the offset removed and divided by $g$.

1. For each endpoint ($H=0$ or $H=3$), $X$ is a continuous function of the clock origin (a circle), the gain fractions of the two sweeps (closed intervals) and $\gamma_2-\gamma_1\in[6.887,6.888]$. Sorting is continuous. With the height difference common to the two fits, the pairs $(X,X')$ of an $H=0$ report and an $H=3$ report form a compact set.
2. Let $\operatorname{osc}(Z)=\max Z-\min Z$ and $m=\min\operatorname{osc}(X-X')$ over that set; the minimum is attained. If $m=0$, then $X-X'$ is a constant vector. Each report has minimum $0$ (there are zero rows), so the constant is $0$ and $X=X'$. The moments then force $A=A'$ with $0<A\le32761/129600$ ($A>0$ because the gain fractions stay away from $0$ and $1$), and the interval certificate excludes this. Hence $m>0$.
3. An arm error of at most $\sigma$ moves a row by at most $2\sigma$, and sorting does not increase the largest coordinate difference, so two fits with a common noisy report have clean sorted reports within $4\sigma$ in every coordinate. Their difference is $g(X-X')+(b-b')$, whose largest absolute coordinate is at least $g\operatorname{osc}(X-X')/2$, with equality for the offset difference that centres it. So a common report requires $\sigma\ge gm/8$. Conversely, at $\sigma=gm/8$ take a minimizing pair and the centring offsets, match the rows in sorted order and move each matched pair to its midpoint, splitting the move equally between the two arm readings; the reports coincide.

The two endpoints are therefore distinguished for every $\sigma<gm/8$, a strictly positive radius. The argument is a compactness argument and gives no numerical value of $m$; no program evaluates it.

## Separate origins

With a free origin per sweep, the four conditions $\alpha_{st}+x_t=\varepsilon_{st}(\beta_{st}+y_s)$ (three positive signs, $\varepsilon_{11}=-1$, positive branch, $A=1/4$) are four linear equations with a unique solution, and the replay confirms that the two multisets then agree to $13$ decimals.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/two-height-clock-replay.py
python3 experiments/quantum-geometry/ch30-s06-s10-notes/two-height-clock-certificate.py
```

Standard library only; each under a second. Last lines `PASS 122 checks` and `PASS 7583 checks`.

First posted as a discussion comment on the book repository.
