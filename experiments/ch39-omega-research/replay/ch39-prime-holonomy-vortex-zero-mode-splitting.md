# A shell-clock harmonic splits the three vortex zero modes on all seven weights

## Fixed inputs and scope

Use the unit square flat spin torus $T^4=\mathbb R^4/\mathbb Z^4$, volume one, coordinates $x_i$ of period one and orientation $dx_1\wedge dx_2\wedge dx_3\wedge dx_4$. The line curvature is $F=2\pi(qz+k\lambda)$, where $z=dx_1\wedge dx_2+3dx_3\wedge dx_4$ and $\lambda=dx_1\wedge dx_3$. The seven weight pairs $(q,k)$ are $(1,2),(1,-1),(1,0),(1,-3),(-1,-2),(-1,1),(-1,3)$. Each has Pfaffian $3$. These are the reference connections of the near-threshold vortex in the fixed published model. [Seven weights and gap](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md) · [Line and representation data](https://github.com/the-omega-institute/trureturing-experiments/blob/614d6afe9dfdbe86257eed725260e72f272b1b36/experiments/ch39-omega-research/replay/ch39-three-family-flux-proton-remnant-mass-obstruction.md)

Use periodic spin structure and inherit the positive zeta zero index $n=11431$, $\gamma=\gamma_{11431}$, and the difference clock from the nineteen-point Behrend shell in the published Higgs-orbit experiment,
$$
\theta_d=\arccos(1-d/1734),\quad p=(\theta_{724}-\theta_{244})\gamma .
$$
Use the prime character $z_{19}=19^{i\gamma}=\exp(i\Theta)$, $\Theta=\gamma\log19$. Assign this character to the flat part of $B$ along coordinate 4, with all remaining added flat holonomies trivial. Thus a weight of charge $q$ has fourth flat phase $q\Theta$. This is a choice of map from arithmetic clocks to background line holonomies. Use one real scalar harmonic with unit amplitude
$$
h_{\rm probe}(x)=\cos(2\pi x_3+p).
$$
Reality requires the two conjugate Fourier components at $\pm e_3$, and the constant coefficient is zero. All seven weights use this common function. The chosen scalar phase and charge-dependent flat twists originate from the same fixed zero. The certificate uses those choices without fitting to a target spectrum. The assignment of the holonomy, momentum, amplitude, scalar profile and spin structure are probe inputs. [Published fixed phase, zero and shell](https://github.com/the-omega-institute/trureturing-experiments/blob/ab5289292c169c77acd7c35600f5f4bb14ddee41/experiments/ch39-omega-research/replay/ch39-higgs-orbit-response.md) · [Prime character convention](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md)

## Covariant momenta and the compressed harmonic

Write $F_{ij}=2\pi K_{ij}$ in the order $1,2,3,4$, with
$$
K=\begin{pmatrix}0&q&k&0\\-q&0&0&0\\-k&0&0&3q\\0&0&-3q&0\end{pmatrix}.
$$
Use a triangular gauge on the universal cover,
$$
a=2\pi(qx_1dx_2+kx_1dx_3+3qx_3dx_4)+q\Theta dx_4.
$$
The section boundary law of a shift $n\in\mathbb Z^4$ is multiplication by
$$
\exp(2\pi i(qn_1x_2+kn_1x_3+3qn_3x_4)).
$$
The integer coefficients make this a consistent cocycle. Spin signs are trivial by the chosen spin structure.

Set $\Pi_j=-i\partial_j-a_j$ so that $[\Pi_i,\Pi_j]=2\pi iK_{ij}$. Denote the orthogonal projection onto $\ker D^+$ in $L^2$ by $P$. The positive Pfaffian allows a constant oriented orthogonal frame with two positive curvature blocks of frequencies $b_i=2\pi\nu_i$, where $\nu_1\nu_2=3$ and $\nu_1^2+\nu_2^2=10+k^2$. The frame acts on global differential operators even if it does not preserve the period lattice. In each block let $A_i=(\Pi_x+i\Pi_y)/\sqrt{2b_i}$, so that $[A_i,A_i^\dagger]=1$. For Clifford multiplication $c(v)^2=-|v|^2$, define $S_i=i c_x c_y$ in block $i$. With $D=i\sum_j c_j\Pi_j$ the square is
$$
D^2=\sum_{i=1}^2 b_i(2 A_i^\dagger A_i+1-S_i).
$$
The commuting $S_i$ have eigenvalues $\pm1$. Their product is the positive-orientation chirality operator $-c_1c_2c_3c_4$. A zero mode requires $S_1=S_2=+1$ and $A_1\psi=A_2\psi=0$. The simultaneous $+1,+1$ spin space is one-dimensional. Thus all zero modes have positive chirality and the nonzero spectrum of $D^2$ on negative chirality is bounded below by $2\min_i b_i$. The index $\int c_1^2/2=3$ fixes the zero-mode dimension for the prescribed flat holonomies. [Chirality and index conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md)

For integral Fourier momentum $m$, set $E_m=e^{2\pi i m\cdot x}$, $\delta_m=K^{-1}m$ and
$$
U_m=E_m\exp(i\delta_m\cdot\Pi).
$$
All these operators act on sections of the original line bundle. The exponential is unitary covariant translation along the constant vector $\delta_m$. Since $[\Pi_j,E_m]=2\pi m_jE_m$ and $[\Pi_j,i\delta_m\cdot\Pi]=-2\pi m_j$, $U_m$ commutes with every covariant momentum and hence the Dirac operator. In particular $U_m$ restricts to a unitary on the three-dimensional zero space. The scalar commutators also give
$$
U_mU_n=e^{i\pi n\cdot\delta_m}U_{m+n},\qquad
U_mU_n=e^{2\pi i n\cdot\delta_m}U_nU_m.
$$
These identities follow by moving $E_n$ past the first exponential, which contributes $e^{2\pi i n\cdot\delta_m}$, and applying the central-commutator BCH formula to the translation exponentials, which contributes $e^{-i\pi n\cdot\delta_m}$.

The normal-ordered oscillator displacement on the kernel gives
$$
P e^{-i\delta_m\cdot\Pi}P
  =\exp(-\pi\delta_m^T|K|\delta_m/2)P,
\qquad |K|=\sqrt{-K^2}.
$$
Indeed the annihilation operators kill every vector in the kernel, their adjoints kill every vacuum bra, and the normal-ordering factor in block $i$ is $\exp[-b_i(\delta_x^2+\delta_y^2)/4]$. This computation is valid on the oscillator vacuum analytic vectors, on which the displacement series converge. As $m\cdot\delta_m=0$, the compressed multiplication is exactly
$$
PE_mP=\exp(-\pi m^T|K|^{-1}m/2)\,U_m|_{\ker D^+}.
$$
We use orthonormal $L^2$ zero modes, so no further degeneracy, volume or trace normalization enters this formula.

For the chosen nonzero $m=e_3$, $\delta_m=q e_4/3$, and for $n=e_4$, $\delta_n=(0,k/3,-q/3,0)$. Hence $U_mU_n=\exp(2\pi iq/3)U_nU_m$. The phase is primitive of order three for $q=\pm1$. Applying $U_n$ to any $U_m$-eigenvector cycles through three distinct eigenvalues. Since the kernel has dimension three, the multiplicities are all one. In the gauge above,
$$
\exp(i\delta_m\cdot\Pi)\psi(x)
=e^{-i(2\pi x_3+\Theta/3)}\psi(x+q e_4/3)
$$
and consequently
$$
U_m=e^{-i\Theta/3}T_{q e_4/3},\quad U_m^3=e^{-i\Theta}I,\qquad
\operatorname{spec}(U_m)=\{e^{-i\Theta/3}e^{2\pi i r/3}:r=0,1,2\}.
$$
The translation $T_{q e_4/3}$ shifts the argument by $q e_4/3$. Its third power is identity by the fourth-period boundary condition. The sign of $q$ reverses the order in which $U_n$ cycles through the roots. A change of the lift $\Theta\mapsto\Theta+2\pi$ permutes the roots and preserves the spectrum.

For the scalar form factor, $|K|=(-K^2+3I)/\sqrt{16+k^2}$ since the two positive singular frequencies obey $\nu_1\nu_2=3$. The $2,3$ block of $-K^2+3I$ is
$$
\begin{pmatrix}4&qk\\qk&12+k^2\end{pmatrix}
$$
of determinant $3(16+k^2)$. Thus $m^T|K|^{-1}m=4/(3\sqrt{16+k^2})$. Define $f_k=\exp[-2\pi/(3\sqrt{16+k^2})]$. The compressed real multiplication is therefore
$$
P h_{\rm probe}P = \frac{f_k}{2}(e^{ip}U_m+e^{-ip}U_m^\dagger),\qquad
\lambda_r=f_k\cos\left(p-\Theta/3+2\pi r/3\right).
$$
Its three singular values are $|\lambda_r|$. This gives a closed formula for every one of the seven weights.

## Certificate and counterchecks

Arb at 192 bits encloses the positive zero at index 11431 in $(11089.73646463452975,11089.73646463452977)$, with real part exactly $1/2$, matching the published zero. The full critical-strip counts at the two endpoints are 11430 and 11431, with multiplicity. The phase calculation uses the returned ordinate ball directly and the shell cosine lies in $(-0.661275,-0.661274)$. The probe gives one positive and two negative eigenvalues for each weight. The rows give strict decimal enclosures for the singular values in increasing order.

| $\lvert k\rvert$ | smallest | middle | largest |
| ---: | --- | --- | --- |
| 0 | (0.06155904, 0.06155906) | (0.47946327, 0.47946329) | (0.54102232, 0.54102234) |
| 1 | (0.06252897, 0.06252900) | (0.48701778, 0.48701781) | (0.54954676, 0.54954680) |
| 2 | (0.06505769, 0.06505772) | (0.50671315, 0.50671319) | (0.57177086, 0.57177089) |
| 3 | (0.06835511, 0.06835515) | (0.53239571, 0.53239575) | (0.60075084, 0.60075088) |

All seven have smallest singular value and both adjacent gaps strictly greater than $0.0615$. On the constant-flux reference, the ratio of the largest to the smallest singular value is the same in all seven weights and is strictly less than $8.8$, since the weight dependence is the positive common factor $f_k$.

The trace is zero, the trace of the square is $3f_k^2/2$, and the determinant is $f_k^3\cos(3p-\Theta)/4$. For any real effective phase $\phi=p-\Theta/3$, a pair of squared cosines collides exactly when $\phi\in(\pi/6)\mathbb Z$. Equality of two squared cosines requires either that their phase difference or sum be an integer multiple of $\pi$. The differences $2\pi(r-s)/3$ exclude the former for $r\ne s$, while the sums give the stated set. A zero singular value occurs at odd multiples of $\pi/6$. A constant scalar compresses to a scalar multiple of identity. For $m=e_1$, the displacement is $q e_2$, and the triangular gauge gives $U_{e_1}=T_{q e_2}=I$ by periodicity. Its real harmonic compression is also a scalar multiple of identity. A single complex Fourier component compresses to the form factor times a unitary, also giving equal singular values.

For $k=0$ the result can be checked directly without the projective translation argument. On the flux-three factor $(x_3,x_4)$ take the normalized lowest-Landau wavefunctions
$$
s_r(x_3,x_4)=6^{1/4}\sum_{\ell\in\mathbb Z}e^{2\pi i(r+3q\ell)x_4}
e^{-3\pi[x_3-(r+3q\ell-q\Theta/(2\pi))/(3q)]^2},
\quad r=0,1,2.
$$
The $x_4$ Fourier modes are disjoint across the three residues. For each residue the $x_4$ integration eliminates cross terms and the $x_3$ integration of the sum is the whole real Gaussian integral $1/\sqrt 6$, confirming unit norm. Tensor with the unit norm flux-one ground state and unit spin factor. Inserting $e^{2\pi ix_3}$ in the same Gaussian integral gives diagonal entries $e^{-\pi/6}\exp(2\pi i qr/3-i\Theta/3)$, the same root multiset and the same form factor $f_0=e^{-\pi/6}$.

## Persistence on the vortex for $0<C\le1/50000$

The published near-threshold estimate controls the unit charge connection shift by $6MC$ with $M=320$, $C=e^2\tau-24\pi\in(0,1/10240]$, and the reference opposite-chirality gap is strictly above $g=29/10$. All seven positive kernels have rank three on the same vortex. Fix the underlying spin and Hermitian line Hilbert spaces and compare with the same flat reference. For a normalized vortex zero mode $\psi$, one has $\|D_0^+\psi\|\le 6MC$. The gap on the orthogonal complement of $\ker D_0^+$ then gives $\|(1-P_0)\psi\|\le 6MC/g$. Equal finite ranks imply the projection-difference bound $\|P_C-P_0\|\le6MC/g$ by principal angles. This uses the equality of the maximal sine of the principal angles for the two projection directions. Since $\|h_{\rm probe}\|_\infty\le1$, the two compressed operators, treated as finite-rank operators on the common Hilbert space, obey
$$
\|P_Ch_{\rm probe}P_C-P_0h_{\rm probe}P_0\|\le 12MC/g.
$$
The min-max singular-value inequality bounds the change of each ordered singular value by this same number. For $0<C\le1/50000$ the number is at most $96/3625$. Twice this bound is less than $0.052965518$, strictly below the certified minimum gap, and the bound itself is less than the minimum singular value. Therefore all three singular values are still distinct and positive in this sufficient range, uniformly over the reference section triples for the chosen probe and holonomy. [Vortex construction](https://github.com/the-omega-institute/trureturing-experiments/blob/90853d2451c5f793e86caa5e1c6a4fb9a60715cf/experiments/ch39-omega-research/replay/ch39-three-condensate-vortex-shape.md) · [Uniform connection shift](https://github.com/the-omega-institute/trureturing-experiments/blob/9714a9fd9f7e02b054158d6628d1c7b4eb93e60e/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md)

## Physical interpretation and four questions

The up-quark, down-quark and charged-lepton pairs have opposite weight lines $(1,2)$ with $(-1,-2)$, $(1,-1)$ with $(-1,1)$, and $(1,-3)$ with $(-1,3)$. On matched dual connections the parallel antiunitary identification $J$ sends a positive zero-mode basis to a basis on the dual line. The invariant bilinear contraction evaluated on $\psi_a,J\psi_b$ is the Hermitian inner product between $\psi_a$ and $\psi_b$, up to the choice of inner-product convention. With the prescribed real multiplier it has the singular values of the Hermitian compression, up to any overall coupling magnitude. Generation bases affect the matrix entries and leave the singular values invariant. The neutral-lepton weight $(1,0)$ has its own three-dimensional compression and lacks a paired singlet in these seven weights. A parallel constant Higgs profile gives equal singular values for each matched pair. [Matched neutral Yukawa pairing](https://github.com/the-omega-institute/trureturing-experiments/blob/506bb234ef97b38d7e58aefc3809ac65da8b72d5/experiments/ch39-omega-research/replay/ch39-matched-neutral-yukawa.md)

The vortex elliptic equation determines a condensate of charged $B^3$ sections. This calculation takes the neutral profile and its scale as inputs. Deriving physical masses would require the microscopic action to produce the neutral profile, its coupling, the physical scale, and control of mode mixing and quantum matching.

- Q1 still requires lattice-to-continuum matching, higher-loop gauge terms, Planck-cell gravitational operators, and the electroweak vacuum and Higgs mass in physical units.
- Q2 gains overlap splittings on top of the established continuum multiplicities at fixed flux. Uniquely selecting the flux and constructing the interacting lattice chiral operator and measure remain open. The classical relaxed vortex energy plus a linear index weight cannot strictly select $N=3$ over both neighbors. [Flux selection](https://github.com/the-omega-institute/trureturing-experiments/blob/ffa4a2aab81d71d17d355e5d2d655f93fe3d2a86/experiments/ch39-omega-research/replay/ch39-vortex-flux-selection.md)
- Q3 gains conditional nondegeneracy for three paired low-mode matrices with a common prescribed harmonic. Deriving the physical hierarchy, CKM and PMNS mixing, the neutrino mass operator, and the quantum $\Delta B$ selection rule still requires the corresponding interactions and reduction from the microscopic action.
- Q4 still requires Lorentzian massless helicity-$\pm2$ propagation, Newton's constant, and the sign and scale of the vacuum energy without a horizon-radius input.

## Replay

The evidence consists of a written continuum-model proof and an Arb interval certificate of the fixed numerical instance. Run the following command from the directory containing the three files, or from the root of the extracted replay archive, using Python 3.12.13 and python-flint 0.9.0. The certificate uses 192-bit Arb with one thread and exact rational arithmetic for the perturbation bound. Standard output matches the adjacent JSON byte for byte. [Replay program](ch39-prime-holonomy-vortex-zero-mode-splitting.py) · [Certificate](ch39-prime-holonomy-vortex-zero-mode-splitting.json) · [Replay archive](../ch39-omega-math-replay.zip)

~~~sh
python3 -B ch39-prime-holonomy-vortex-zero-mode-splitting.py
~~~
