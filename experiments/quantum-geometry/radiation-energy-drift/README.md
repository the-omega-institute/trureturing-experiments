# A postcritical energy-drift criterion for the actual radiation occupation dynamics

Use the one-standing-mode quartic of the inversion-even marked ADM radiation model in its fixed linear curvature oscillator chart, with the positive free oscillator and the pure degree-four Wick term at a fixed nonzero real coupling. On the expanding conformal-time path \(X=N_{\rm wave}^2t^2\), the first critical background \(X_1\simeq0.109821497\) has one double real projective zero. The frozen quartic is negative definite below this value and develops two simple real zero directions immediately above it. [One-mode quartic classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical classification](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2471)

We establish a positive elliptic energy-drift inequality for the actual polynomial Hamiltonian near the first threshold. The inequality passes directly to the hard occupation sections. For finite-support initial data, bounded upper endpoint energy along a cutoff subsequence is equivalent to a bounded time-integrated occupation second moment along that subsequence. Under either condition a joint weak Galerkin limit preserves the norm at every time in the interval, including its endpoints. A positive norm deficit instead requires divergence of the finite-cutoff upper endpoint energy to \(+\infty\).

The needed upper endpoint energy bound remains open for the actual postcritical trajectory.

## The transverse crossing in the principal quartic

Use dimensionless oscillator coordinates \(q,\xi\) with \(\hbar=1\) and \(D=-i\partial_q\). In the fixed Hilbert-space representation, the full standing-mode Hamiltonian \(H(t)\) is the real Weyl polynomial of degrees four, two and zero obtained from the pure Wick quartic and the free oscillator. Denote its homogeneous principal quartic by \(P_{4,t}(q,\xi)\). It has smooth coefficients at the positive first critical time \(t_c=\sqrt{X_1}/N_{\rm wave}\).

The actual planar trace-jet calculation gives the dimensionless homogeneous quartic \(F_X(A,W)\) after dividing its conformal Hamiltonian by the positive normalization \(ah\Pi_*{\cal V}\). Here \(A\) is the standing shape amplitude, \(W\) is the shifted dimensionless shape momentum, \(\Pi_*=M^2a^3h\), and \({\cal V}=(2\pi)^3\) is the coordinate torus volume. Write \(F(X,r)=F_X(1,r)\). Its coefficients are
\[
\begin{split}
 F(X,r)={}&-X/16-307X^2/1536+55X^3/1152\\
 &+(-77X^2/576-77X^3/3456)r\\
 &+(29X/288+5X^2/1152+5X^3/1728)r^2\\
 &+(X/108+X^2/432-X^3/15552)r^3\\
 &+(-1/288+X/2592-X^2/5184-X^3/46656)r^4 .
\end{split}
\]
These are the homogeneous coefficients of the exact degree-four trace jet integrated over the standing wave. The quartic normalizations and canonical variables have been determined in the preceding calculations.

To specify the fixed curvature chart, write \(a=a_{\rm rad}t\), \(h=(a_{\rm rad}t^2)^{-1}\), \(M=M_P\), \(c=1/\sqrt3\), \(\omega=cN_{\rm wave}\), and \(b(t)=(\omega t)^{-1}\). Let \(\alpha=(3Mc a_{\rm rad})^{-1}\sqrt{2/{\cal V}}\), using the normalized real cosine mode. The linear curvature oscillator readout gives
\[
 A=\alpha\sqrt\omega(\xi-2b(t)q),\qquad
 W=-3\alpha\sqrt\omega(\xi-b(t)q).
\]
Consequently the principal quartic is
\[
 P_{4,t}(q,\xi)=
   \lambda^2 M^2a_{\rm rad}^2{\cal V}\,
        F_{X(t)}\big(\alpha\sqrt\omega(\xi-2b(t)q),
                         -3\alpha\sqrt\omega(\xi-b(t)q)\big).
\]
Here \(\lambda\ne0\) is the fixed real coupling and \(ah\Pi_*=M^2a_{\rm rad}^2\). The map from \(q,\xi\) to \(A,W\) is invertible at every positive time. [Canonical curvature chart](https://github.com/the-omega-institute/trureturing-experiments/blob/dedef9f0f41040ac88bc062ab6ca4ca86a491/experiments/quantum-geometry/marked-radiation-coupled-formal/README.md) · [Canonical coefficient in the first-root analysis](https://github.com/the-omega-institute/trureturing-experiments/issues/2453)

By the exact classification, \(P_{4,t_c}\le0\) and has exactly one double projective zero, represented by a pair of antipodal unit directions \(\zeta_0,-\zeta_0\in S^1\). Moreover
\[
 \partial_t P_{4,t_c}(\zeta_0)>0 .
\]
For a proof of this strict sign from the crossing, the angular stationary point that continues \(\zeta_0\) is smooth in \(t\), since its angular second derivative is strictly negative at \(t_c\). Its stationary value has a simple zero, because the quartic discriminant vanishes simply and the complementary pair stays distinct and nonreal. Equivalently, factor the local polynomial into its quadratic containing the merging roots and the complementary quadratic. The local merging discriminant has a simple zero there, and the nonzero angular second derivative makes the stationary value a transverse defining function for that discriminant locus. The stationary value is negative just below \(t_c\) and positive just above, by the two-root opening of the negative definite quartic. Its derivative at \(t_c\) is strictly positive. This derivative equals the time partial derivative at \(\zeta_0\) because the angular derivative vanishes there. The path crosses transversely since \(X'(t_c)=2N_{\rm wave}^2t_c>0\). The smooth time dependence of the canonical readout does not change the sign at a double zero, since the full homogeneous quartic gradient vanishes at that direction.

The same sign can also be checked directly from the table. At the first double root \((X_1,r_0)\), the rational enclosure for the integer polynomial \(P(X,r)=-746496F(X,r)\) gives \(-50200<P_X(X_1,r_0)<-50199\), so \(F_X(X_1,r_0)>0\), with the subscript here denoting the partial derivative in \(X\). The other derivative terms vanish at the zero and double root when evaluating the time derivative through the canonical readout. The conformal normalization and the factor \(A(\zeta_0)^4\) are positive. The root is finite in the raw \(r\) coordinate and \(A(\zeta_0)\ne0\). Thus the actual formula has the required strict derivative.

There is a fixed \(C>0\) such that
\[
 Q_{4,t_c}:=\partial_tP_{4,t_c}-C P_{4,t_c}
\]
is strictly positive on the unit circle. Indeed on small neighborhoods of the two zero directions, the first term is bounded below by a positive number and \(-C P_{4,t_c}\) is nonnegative. On their compact complement \(-P_{4,t_c}\) has a positive lower bound and \(\partial_tP_{4,t_c}\) is bounded. Choose \(C\) sufficiently large to obtain positivity on this complement as well. By compactness and continuity, a sufficiently short closed interval \([t_c,t_c+\delta]\) then has constants \(c_0,C_0'>0\) with
\[
 c_0(q^2+\xi^2)^2
 \ \le\ Q_{4,t}(q,\xi)=\partial_tP_{4,t}(q,\xi)-C P_{4,t}(q,\xi)
 \ \le\ C_0'(q^2+\xi^2)^2
\]
uniformly on the interval. The homogeneity extends the unit-circle bounds to all phase-space points. The same positivity also holds on a sufficiently short interval to the left by continuity.

## From principal coercivity to a two-sided occupation drift bound

Let \({\cal N}\) be the oscillator number operator and \(W=1+{\cal N}\). We claim the uniform form bounds on finite Hermite vectors
\[
 c_1 W^2-C_0\,1
   \ \le\ \partial_t H(t)-C H(t)
   \ \le\ c_2 W^2
\]
with \(c_1,c_2>0\), \(C_0\ge0\). The time interval is the one just chosen. All statements concern quadratic forms on finite vectors before any closure or selection of self-adjoint extension.

To verify the lower bound including the lower Weyl terms, let \(Q_t(q,\xi)\) be the real full Weyl symbol of \(\partial_tH-C H\). Its degree-four part is \(Q_{4,t}\). The remaining terms have degree at most two with uniformly bounded coefficients. Indeed pure normal ordering of a real quartic has Weyl symbol \(e^{-\Delta/4}P_{4,t}\), where \(\Delta=\partial_q^2+\partial_\xi^2\) on polynomial symbols. It modifies only the quadratic and constant parts, whose coefficients and derivatives are bounded near the positive threshold. The free oscillator terms are of degree two and zero. These facts remain true if the fixed free chart includes a smooth quadratic connection term.

Use canonical coherent states \(|z\rangle=e^{-|z|^2/2}\sum_{n\ge0}z^n|n\rangle/\sqrt{n!}\), labeled by \(z=(q+i\xi)/\sqrt2\). In this convention the anti-Wick quantization of a polynomial \(a(q,\xi)\) is its coherent-state integral
\[
 \operatorname{Op}_{\rm AW}(a)
     =\int_{\mathbb C}a(\sqrt2\operatorname{Re}z,
                       \sqrt2\operatorname{Im}z)
                   |z\rangle\langle z|\,\frac{d^2z}{\pi}
\]
as a form on finite Hermite vectors. The coherent-state resolution integrates the constant symbol one to the identity. The Weyl symbol of \(\operatorname{Op}_{\rm AW}(a)\) is \(e^{\Delta/4}a\), by Gaussian convolution with the coherent-state Weyl kernel. Hence the full Weyl polynomial \(Q_t\) is the anti-Wick quantization of \(e^{-\Delta/4}Q_t\). This finite inverse heat expansion retains the homogeneous quartic and adds only degree-two and constant terms. All coefficients of those lower terms are uniformly bounded in \(t\). The quartic bounds and absorption of degree-two terms by a small multiple of the radial fourth power therefore give positive \(c_3,c_4\) and \(C_4\ge0\) with
\[
 c_3(q^2+\xi^2)^2-C_4
       \le e^{-\Delta/4}Q_t(q,\xi)
       \le c_4\big((q^2+\xi^2)^2+1\big).
\]
Integrating against the positive coherent-state projectors preserves both inequalities.

The radial fourth moment has the exact occupation diagonalization
\[
 \operatorname{Op}_{\rm AW}\big((q^2+\xi^2)^2\big)
                         =4({\cal N}+1)({\cal N}+2).
\]
Indeed \(q^2+\xi^2=2|z|^2\), so the symbol is \(4|z|^4\). Angular integration makes its coherent-state operator diagonal, and its \(n\)-th diagonal entry is
\[
 4\int_{\mathbb C}|z|^4e^{-|z|^2}\frac{|z|^{2n}}{n!}
                           \frac{d^2z}{\pi}
  =\frac4{n!}\int_0^\infty y^{n+2}e^{-y}dy
  =4(n+1)(n+2).
\]
Since \(W^2\le W(W+1)\le2W^2\) on every occupation, the two anti-Wick bounds imply the stated two-sided drift inequality. This proves the bound directly on the full finite Hermite space and also on either parity sector.

Let \(P_K\) now denote the hard occupation projection onto \(0,\ldots,K\) of the full oscillator, and \(H_K=P_K H P_K\) with the zero exterior operator. Both \(H_K\) and its derivative are finite matrices there. Compression of the preceding form inequalities yields
\[
 c_1\|W v\|^2-C_0\|v\|^2
 \le \langle v,(\partial_t H_K-C H_K)v\rangle
 \le c_2\|Wv\|^2,\qquad v\in P_K{\cal H}.
\]
Here the Hilbert product is antilinear in its first argument. The inequality requires no upper-boundary commutator estimate. Only compression and the polynomial drift enter.

## Energy and spacetime occupation moment

Take a fixed nonzero finite Hermite vector \(\psi\) at a source time \(s\) and a target time \(t_1>s\), with \([s,t_1]\) in the short interval of the drift estimate. For all sufficiently large \(K\), the finite evolution is
\[
 i\partial_t u_K(t)=H_K(t)u_K(t),\qquad u_K(s)=\psi ,
\]
with \(u_K(t)\in P_K{\cal H}\). It exists on the full interval and preserves the norm, since the active matrix is Hermitian and smooth in time. Define its real instantaneous energy expectation by
\[
 E_K(t)=\langle u_K(t),H_K(t)u_K(t)\rangle .
\]
This is a differentiable scalar for every finite \(K\). In its derivative the contributions involving \(\partial_t u_K=-iH_K u_K\) cancel, since they are imaginary opposites. Therefore
\[
 E_K'(t)=\langle u_K(t),\partial_t H_K(t)u_K(t)\rangle .
\]
Inserting the two-sided drift estimate gives
\[
 c_1\|W u_K(t)\|^2-C_0\|\psi\|^2
 \le E_K'(t)-C E_K(t)
 \le c_2\|W u_K(t)\|^2 .
\]
Multiply by \(e^{-C(t-s)}\) and integrate. Write
\[
 {\cal M}_K=\int_s^{t_1}e^{-C(t-s)}\|W u_K(t)\|^2\,dt .
\]
The initial energy equals the fixed scalar \(E(s)=\langle\psi,H(s)\psi\rangle\) for all sufficiently large \(K\), by finite support of the input. The resulting endpoint inequalities are
\[
 c_1{\cal M}_K-C_0\|\psi\|^2\int_s^{t_1}e^{-C(t-s)}dt
 \le e^{-C(t_1-s)}E_K(t_1)-E(s)
 \le c_2{\cal M}_K .
\]
The exponential weight is bounded above and strictly below by fixed positive constants on this finite interval. Thus \({\cal M}_K\) is comparable to the unweighted time integral of \(\|W u_K(t)\|^2\), the occupation second moment including its lower powers.

It follows that, along any subsequence of cutoffs tending to infinity, boundedness above of the endpoint energies \(E_K(t_1)\) is equivalent to boundedness of the integrated occupation second moments. Divergence of the endpoint energies to \(+\infty\) along such a subsequence is equivalent to divergence of those moments to \(+\infty\). The initial finite-support assumption ensures that the initial energy is one fixed scalar throughout the cutoff comparison. The same proof works with a sequence of initial states of bounded norm and uniformly bounded initial energies in both directions.

## Norm preservation of a weak limiting trajectory at every time

Choose any joint weak Galerkin subsequence for the given compact interval, as in the earlier weak existence theorem. Its two-time propagator matrix elements converge uniformly on compact time squares to those of a contraction family. In particular the trajectory with the given source \((s,\psi)\) converges weakly to a bounded weakly continuous state \(u(t)\) with \(u(s)=\psi\). The weak trajectory satisfies the full finite-test Schrödinger equations. [Joint weak Galerkin framework](https://github.com/the-omega-institute/trureturing-experiments/blob/8e2d6b19d20e75f27d520b28017335cd6b963721/experiments/quantum-geometry/radiation-galerkin-weak-dynamics/README.md)

Suppose the endpoint energies of this subsequence are bounded above. By the endpoint inequality, the time integrals of \(\|Wu_K\|^2\) are uniformly bounded. Fix a finite occupation projection \(P_L\). The convergence \(P_Lu_K(t)\to P_Lu(t)\) is strong and uniform in \(t\) because this projection has finite rank and the weak convergence on fixed tests is uniform. Since \(WP_L\) is a bounded finite-rank operator, we get the same for \(WP_L u_K\), which implies
\[
 \int_s^{t_1}\|W P_Lu(t)\|^2dt
          \le\liminf_{K\to\infty}
                  \int_s^{t_1}\|Wu_K(t)\|^2dt .
\]
Let \(L\to\infty\). By monotone convergence of occupation sums, the weak limiting trajectory has a finite integrated occupation second moment, in the sense that it belongs to \(D(W)\) almost everywhere and
\[
 \int_s^{t_1}\|Wu(t)\|^2dt<\infty .
\]
The preceding argument also gives strong convergence of \(u_K\) to \(u\) in the time-integrated Hilbert norm by the uniform tail estimate. The exact probability balance yields norm preservation at fixed times, including the endpoints, as follows.

Choose a smooth radial cutoff \(\chi\) equal to one below one and zero above two, and let
\[
 E_L^{\rm mass}(t)=\sum_n\chi(n/L)|u_n(t)|^2 .
\]
The finite-coordinate equations give the exact identity
\[
 \begin{split}
 E_L^{\rm mass}(t)-E_L^{\rm mass}(r)
   &=\int_r^t {\cal F}_L(\tau)d\tau,\\
 {\cal F}_L(\tau)
   &=2\operatorname{Im}
     \sum_{l>0,n}
     (\chi(n/L)-\chi((n+l)/L))\,
                 \overline{u_n(\tau)}H_{n,n+l}(\tau)u_{n+l}(\tau).
 \end{split}
\]
All sums are finite here, since \(H\) has fixed bandwidth and \(\chi\) has compact support. Matrix symmetry pairs the two opposite edges and gives the difference of radial weights. The same formula holds separately in parity using its corresponding index and bandwidth. The uniform quartic entry bound \(|H_{n,n+l}|\le C(1+n)^2\) and the cutoff difference bound \(C/L\) give
\[
 |{\cal F}_L(t)|\le C L
                    \|P_{{\rm shell},L}u(t)\|^2 ,
\]
where the shell of indices \([L,2L]\) is enlarged by the fixed bandwidth. [Exact occupation-shell norm flux](https://github.com/the-omega-institute/trureturing-experiments/issues/2463)

On this large shell, \(W\) is at least of order \(L\). Hence the integrated moment estimate implies
\[
 L\int_s^{t_1}\|P_{{\rm shell},L}u(t)\|^2dt
                \le \frac{C}{L}\int_s^{t_1}\|Wu(t)\|^2dt
                \longrightarrow0 .
\]
In particular the integral of the absolute flux on every subinterval tends to zero. At each fixed endpoint the smooth partial mass tends to the full squared Hilbert norm, by dominated convergence in the occupation sum. Thus the preceding exact identity yields
\[
 \|u(t)\|^2=\|u(r)\|^2=\|\psi\|^2
               \qquad(s\le r,t\le t_1).
\]
This establishes norm conservation on the entire closed interval, including times where the occupation moment may be infinite. No exceptional-time inference from the integrated norm alone is required.

The weakly continuous trajectory with constant norm is strongly continuous. Its image on the compact time interval is then compact in Hilbert space. Since the finite vectors also have the same constant norm, the uniform weak convergence upgrades to uniform strong convergence:
\[
 \sup_{s\le t\le t_1}\|u_K(t)-u(t)\|\longrightarrow0 .
\]
For this assertion expand the squared difference using the preserved norms. The crossed scalar pairing converges uniformly because the weak convergence is uniform on fixed tests and \(u(t)\) ranges over a compact family, permitting a finite-net estimate. Thus bounded upper endpoint energy suffices for strong convergence along the selected weak Galerkin subsequence.

Conversely, suppose a selected weak limiting trajectory has a positive norm deficit at any time in this interval. If its endpoint energies failed to tend to \(+\infty\), some further infinite subsequence would have a bounded upper endpoint energy. The weak trajectory along that further subsequence is unchanged by the selected uniform weak convergence. The previous argument would force it to preserve norm everywhere, contradicting the deficit. Hence every selected weak trajectory with positive norm loss has
\[
 E_K(t_1)\longrightarrow+\infty,\qquad
 \int_s^{t_1}\|W u_K(t)\|^2dt\longrightarrow+\infty
\]
along its defining cutoff subsequence.

These conclusions concern forward paths in the interval where the actual energy drift is elliptic. They give a sufficient endpoint criterion for norm preservation and a necessary divergence condition for any weak norm loss. A proof of bounded endpoint energy is still required to apply the sufficient criterion to an arbitrary postcritical path. Norm-preserving trajectories could have divergent occupation second moments, so the energy criterion does not characterize all possible norm-preserving dynamics. The earlier subcritical unitary endpoint uses a different anisotropic energy bound before the loss of ellipticity. [Incoming unitary endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/bec31f96de6c874623b41b9cb95a4b4a0ce62b81/experiments/quantum-geometry/radiation-unitary-endpoint/README.md)

## Replay

Run `python3 ch39-radiation-energy-drift.py` with NumPy, SciPy and mpmath. Optional arguments select the pinned dynamic-boundary and frozen-resolvent source scripts, in that order. The fixture takes $N_{\rm wave}=1$, canonical quartic factor $1/2$ and $C=600$. At the three time samples $0.3314,0.3317,0.332$, the numerical stationary-point minima of the principal angular drift divided by four are approximately $0.00382235,0.00266422,0.00150431$. The finite matrix test checks positivity after adding $10^9$ times the identity at cutoffs 64, 256 and 1024. The exact finite-dimensional Schrödinger energy balance is checked by numerical integration at cutoffs 16, 32 and 64, starting with the vacuum at time $0.3314$ and ending at $0.332$. The two largest endpoint energies agree to within $10^{-6}$, and the energy-balance residuals are below $10^{-6}$. The analytic proof provides the uniform form inequality and the conditional infinite-cutoff theorem. The numerical fixture samples finite matrices and times.
