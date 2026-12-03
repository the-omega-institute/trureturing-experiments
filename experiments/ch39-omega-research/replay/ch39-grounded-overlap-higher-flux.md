# Wilson overlap at unit and triple flux on the periodic $3^4$ lattice

At the chosen grounded-shell Wilson mass $M=2P-I$ on the periodic $3^4$ lattice, the charge-one overlap has index $-3$ at $k_{12}=k_{34}=1$ and $0$ at $k_{12}=k_{34}=3$. The full kernel inertias in positive, negative, zero order are $(2919,2913,0)$ and $(2916,2916,0)$, respectively. Relative to the neutral index $0$, the two shell indices are $-3$ and $0$. The triple-minus-unit difference is $+3$ for the shell and $+1$ per light copy. The oriented external charges $\langle c_1^2,[\mathbb T^4]\rangle/2$ are $1$ and $9$. [Replay](ch39-grounded-overlap-higher-flux.py) · [Certificate](ch39-grounded-overlap-higher-flux.json) · [Neutral control][unit]

## Fixed inputs and magnetic reduction

Take the unit spacing, Wilson parameter $r=1$, four coordinate hops, periodic spinors, and Clifford matrices $\gamma_j=\sigma_1\otimes\sigma_j$ for $j=1,2,3$, $\gamma_4=\sigma_2\otimes I$. Put $\Gamma=\gamma_1\gamma_2\gamma_3\gamma_4$, $T_\mu\psi(x)=U_\mu(x)\psi(x+\hat\mu)$, and

$$
 D_W=W+K,\qquad
 W=\sum_\mu\left(I-\frac{T_\mu+T_\mu^*}{2}\right),\qquad
 K=\sum_\mu\gamma_\mu\frac{T_\mu-T_\mu^*}{2},\qquad H_m=\Gamma(D_W-mI).
$$

The index at invertible $H_m$ is $-\tfrac12\operatorname{Tr}\operatorname{sgn}H_m=(N_--N_+)/2$, where $N_\pm$ count eigenvalues of $H_m$ and the index convention counts positive minus negative chirality of overlap zero modes. The shell projector $P$ has rank $3$ on the grounded 18 coordinates of the nineteen-point Behrend shell. The replay checks $P$ in exact rational arithmetic using the three pinned integer fixed-line vectors of the finite Riemann-zero construction, from the $11/1,17/1,19/1$ windows. The selection of those windows comes from the earlier arithmetic study. The external link acts as a scalar on the shell, so the full kernel is the sum of three copies of $H_{+1}$ and fifteen copies of $H_{-1}$. [Pinned conventions and trace proof](https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md) · [Pinned shell input](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json)

In each oriented plane $(a,b)=(1,2),(3,4)$, write $\zeta=e^{2\pi i/9}$. Raise the pinned unit-flux links to the same integer power $k$. Thus $U_a(x)=\zeta^{-k x_b}$ and $U_b(x)=\zeta^{3k x_a}$ at $x_b=2$, with $U_b=1$ elsewhere. The aligned plaquettes are $\zeta^k$ and mixed plaquettes are $1$. The oriented principal angles sum to $2\pi k$ in each plane for $k=1,3$, hence the product of the two flux integers gives the stated external charge.

At $k=3$ the boundary factor is $1$. Set $\omega=e^{2\pi i/3}$, $Zf(b)=\omega^{-b}f(b)$, and $Sf(b)=f(b+1\bmod 3)$. In the $x_a$ Fourier sector $p$, the two shifts act as $(\omega^p Z,S)$. Conjugation by $S^p$ sends these to $(Z,S)$. The two independent plane Fourier transforms reduce a $324$-dimensional $H_m$ to nine identical $36$-dimensional Hermitian blocks. The unit-flux computation uses the full $324$-dimensional matrix. The change from ninth-root to third-root plaquette phases is the cubed-link control of the pinned magnetic translation study. [Magnetic translation proof](https://github.com/the-omega-institute/trureturing-experiments/blob/c5fb1533735a99e6c6d852ad316b9996066c3cac/experiments/ch39-omega-research/replay/ch39-unit-flux-translation-rank.md)

## Fixed mass and exact gap at triple flux

| $k$ | $H_{+1}$, single charge copy | $H_{-1}$, single charge copy | Full shell Wilson gap |
| ---: | --- | --- | --- |
| 1 | $(163,161,0)$ | $(162,162,0)$ | $(0.3455097810,0.3455097812)$ |
| 3 | $(162,162,0)$ | $(162,162,0)$ | $2-\sqrt3$ |

For the nine equivalent blocks at triple flux, both masses have block inertia $(18,18,0)$. In one plane the matrix $(Z+Z^*+S+S^*)/2$ has eigenvalues $-1,(1\pm\sqrt3)/2$. Its top eigenvector is proportional to $u=(1+\sqrt3,1,1)$. Consequently $\min W=3-\sqrt3$, attained on $u\otimes u$. On $u$, the two antisymmetric shifts act as

$$
 (Z-Z^*)u/2=-i\sqrt3\,(0,1,-1)/2,\qquad
 (S-S^*)u/2=-\sqrt3\,(0,1,-1)/2 .
$$

The involutions $i\gamma_1\gamma_2$ and $i\gamma_3\gamma_4$ commute. The product of their $+1$ projections has trace $1$. On its range, $i\gamma_a+\gamma_b$ vanishes in both planes and $\Gamma=-1$. The corresponding product with $u\otimes u$ has $K=0$ and $H_m$ eigenvalue $m-(3-\sqrt3)$. For every $m<3-\sqrt3$, the Hermitian part of $D_W-mI$ is bounded below by $(3-\sqrt3-m)I$, and this eigenvector attains the bound on the least singular value. Thus the fixed $+1$ and $-1$ gaps are exactly $2-\sqrt3$ and $4-\sqrt3$. The homotopy $H_m(t)=\Gamma(W-mI+tK)$ is invertible there and ends at $t=0$ with balanced inertia because $W-mI$ is positive and acts on the site factor. The replay separately certifies both fixed-mass inertias and gap enclosures by interval congruence. The positive Hermitian part of $A_m=D_W-mI$ also rules out overlap zero modes at both fixed masses for triple flux. If the polar unitary $V=A_m|A_m|^{-1}$ had $Vx=-x$ for $x\ne 0$, then $\operatorname{Re}\langle x,A_m x\rangle=-\langle x,|A_m|x\rangle<0$. The earlier unit-flux certificate gives exactly three negative-chirality overlap zero modes. [Unit-flux zero-mode certificate][unit]

## Dependence on the Wilson mass cutoff

Here the light mass $m$ varies and the heavy shell mass stays at $-1$. The index for any invertible light $H_m$ is fixed by its negative count. Each bracket around a listed decimal center encloses the indicated number of real roots of $\det(D_W-mI)$ within strict radius $10^{-8}$. Multiplicities refer to the matrix used in that column. The jump in negative count has the same sign for every crossing within each bracket. Adding the jump to the preceding gap count gives the next gap count.

| Unit-flux center | Multiplicity | Jump in $N_-$ | Triple-flux center | Multiplicity per block | Jump in $N_-$ per block |
| --- | ---: | ---: | --- | ---: | ---: |
| 0.64948829 | 1 | −1 | 1.26794919 | 1 | −1 |
| 2.31697500 | 2 | +2 | 1.57600792 | 2 | +2 |
| 2.33411482 | 2 | +2 | 2.08823629 | 1 | −1 |
| 3.98728748 | 1 | −1 | 2.81368749 | 1 | +1 |
| 3.99651251 | 2 | −2 | 3.00000000 | 2 | +2 |
| 4.00422085 | 2 | −2 | 3.30805873 | 2 | −2 |
| 4.00565753 | 1 | −1 | 3.32591587 | 2 | −2 |
| 5.66220584 | 2 | +2 | 4.45426170 | 1 | +1 |
| 5.66283244 | 1 | +1 | 4.73205081 | 1 | −1 |
| 5.69483140 | 1 | +1 | 5.05796668 | 2 | +2 |
| 7.34358726 | 1 | −1 | 5.17971290 | 1 | −1 |

The initial $N_-$ is $162$ at unit flux or $18$ per block at triple flux. Thus at $m=1,3/2,7/4$ the single-charge indices at unit flux are $(-1,-1,-1)$, and the triple-flux indices are $(0,-9,+9)$. With the heavy mass fixed at $-1$, the corresponding shell values are $(-3,-3,-3)$ and $(0,-27,+27)$. This mass variation keeps the links and external charges fixed and exhibits different indices even in the usual free Wilson branch $0<m<2$. The first triple-flux root is exactly $3-\sqrt3$. At a singular mass the gapped overlap index is undefined. Within brackets of algebraic multiplicity two the certificate counts roots with multiplicity and bounds their positions at the stated resolution.

## Validation of the mass dependence

The replay uses exact dyadics for all eigensolver proposals and Arb enclosures for the roots of unity. For every real mass sample in the gaps, let $X$ and $J$ be the proposed eigenvector matrix and real diagonal. Strict row bounds $\epsilon=2^{-38}$ on $X^*X-I$ and $X^*H_mX-J$ imply spectral norm bounds because both defects are Hermitian. Hence $X$ is invertible. The code checks that the diagonal gaps exceed the perturbation bounds and applies Sylvester's law of inertia. For $H_m-tI$ the bound becomes $(1+|t|)\epsilon$, which also certifies the fixed-mass spectral gaps.

To account for every real crossing, let $X,J$ now be proposals for the eigenvectors and complex diagonal of $D_W=\Gamma H_0$, and $Y$ a proposed inverse. The interval products bound $E=YX-I$ and $F=Y(D_W X-XJ)$ in maximum row norm by $\epsilon$. It follows that

$$
 X^{-1}D_W X=J+(I+E)^{-1}F,\qquad
 \|(I+E)^{-1}F\|_\infty<2\epsilon .
$$

Eigenvalues therefore lie in disks of radius $2\epsilon$ around the diagonal entries. The disk counts in the disjoint bracket regions, restricted to imaginary part below $4\epsilon$ in absolute value, and the two outer half planes follow by continuity along $J+t(I+E)^{-1}F$, $0\le t\le1$. The code checks separation and containment. There are $308$ disks off the real strips for unit flux, $154$ in each half plane, and $20$ at triple flux per block, $10$ in each half plane.

At each real root, the change in $N_-$ is bounded in absolute value by the nullity of $H_m$ at that root. The nullity is at most the algebraic multiplicity of the root for $D_W$. Every certified exterior jump saturates the total disk count in its bracket, which forces every enclosed root to be real and each crossing to contribute its full multiplicity with the same sign. Outside the brackets all inertia values follow from the representative samples. This is an interval-validated finite matrix result with a written magnetic-translation reduction, at evidence level CERT.

## Boundary of the continuum comparison

At triple flux on the $3^4$ lattice the principal nontrivial plaquette angle is $2\pi/3$ and $|1-U_\square|=\sqrt3$. The box at that resolution lies outside small-plaquette admissibility bounds. The verified mass dependence concerns this fixed box.

A classical continuum comparison fixes the smooth external line connection, the physical torus side $\ell$ and $k$ before refinement. One can use $\nabla_a=\partial_a-iF_{ab}y_b$, $\nabla_b=\partial_b$, and the $b$-face spinor transition $e^{i F_{ab}\ell y_a}$ in each plane, where $F_{ab}=2\pi k/\ell^2$. Transcribing this connection by parallel transport on $N^4$ gives the same link formula with $\zeta=e^{2\pi i/N^2}$, seam $x_b=N-1$ and seam factor $\zeta^{Nkx_a}$. The nontrivial plaquettes have $|1-U_\square|=2|\sin(\pi k/N^2)|$, which tends to zero.

For each fixed dimensionless light mass $0<m<2$, the classical overlap index theorem on sufficiently fine nested transcripts, for example along $N=3\cdot 2^j$, gives the continuum index. To apply the $\mathrm{SU}(2)$ version to the line $L$, use the connection on $L\oplus L^{-1}$. On the lattice, complex conjugation of the links is intertwined by $C=\gamma_2\gamma_4\mathcal K$, where $\mathcal K$ is componentwise conjugation. This antiunitary fixes the spin matrices and $\Gamma$, so the two lattice indices agree and each is half the doubled index. Both continuum summands also have equal index.

With the chirality used here and positive $k$, set $B_{ab}=i\gamma_a\gamma_b$. The nonnegative plane Laplacian has lower bound $F_{ab}$ by factoring $(\nabla_a-i\nabla_b)^*(\nabla_a-i\nabla_b)$. The squared Dirac operator with its sign reversed is the sum of the two plane Laplacians minus $\sum F_{ab}B_{ab}$. A zero mode therefore lies in both $B_{ab}=+1$ spaces and has $\Gamma=-B_{12}B_{34}=-1$. The continuum torus index theorem gives magnitude $k^2$ for either line. Thus the signed smooth-field value is $-k^2$ per light copy and $-3k^2$ in the shell with heavy mass $-1$. At $m=1$ this gives the eventual shell values $-3,-27$ for $k=1,3$, respectively. The refinement theorem supplies a background- and mass-dependent spacing threshold. The finite certificate supplies no numerical threshold for this family. The match at $m=3/2$ for triple flux is one finite mass-window value. [Classical continuum theorem, equations (17)–(18)](https://arxiv.org/abs/hep-lat/0009026v2)

## Scope and replay

The periodic lattice, Cartan line, flux, covariant hopping, projector-to-mass coupling and the choice $M=2P-I$ are model inputs. The finite inertia and crossing claims use interval-certified linear algebra (CERT) and a written magnetic reduction. They address one Abelian weight of question 2. A common-action derivation still needs dynamical connection and flux selection, the full chiral matter representation and the gauge-covariant anomaly-free Weyl measure. The same action must also yield gauge thresholds and Higgs matching (question 1), Yukawa and mixing data and the proton selection rule (question 3), and Lorentzian spin-2 dynamics with Newton and positive vacuum curvature normalization (question 4). [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

Use Python 3.12, NumPy 2.5.4 and python-flint 0.9.0. Keep the two pinned input files beside the replay. The replay verifies their SHA-256 digests. [Pinned unit-flux code](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.py) · [Pinned shell input](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json)

~~~sh
python3 -B ch39-grounded-overlap-higher-flux.py > replayed.json &&
diff -u ch39-grounded-overlap-higher-flux.json replayed.json
~~~

[unit]: https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md
