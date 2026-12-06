# No resonant cubic Wick term at strict staggered CFL

In a fixed finite periodic spatial box, the Wick-ordered staggered scalar coupling to physical transverse-trace-free (TT) metric oscillators has zero resonant block at strict massless CFL. With zero spatial modes removed and a finite occupation cutoff, the first-order Dyson sum is bounded in operator norm for all step counts. A period-four fixture gives a nonzero matrix element with exact multiplier \(i\). [Research issue #1447](https://github.com/the-omega-institute/trureturing-experiments/issues/1447)

## Free modes and Wick coupling

Let \(a_0=\tau>0\), let the spatial spacings be \(a_i>0\), and set \(c_i=(\tau/a_i)^2\), with \(\sum_i c_i<1\). For a nonzero spatial character \(p\) use the angle per time step
\[
 \omega_p=2\arcsin\sqrt{\sum_i c_i\sin^2(p_i/2)}\ \in(0,\pi).
\]
The real scalar and the physical TT modes have this same free angle. The scalar is expanded at vertices as
\[
 \phi_n(x)=\sum_{p\ne0}N_p\bigl(a_p e^{i(p\cdot x-n\omega_p)}
                  +a_p^\dagger e^{-i(p\cdot x-n\omega_p)}\bigr),
\]
where \(x\) is in lattice units and \(N_p>0\) is the chosen oscillator normalization. Expand \(h^{\mathrm{TT}}\) in creation and annihilation operators \(b^\dagger,b\) with the same plane waves, using each tensor component's own spatial offset. The polarization for a character \(k\) is a symmetric traceless matrix transverse to \(2\sin(k_i/2)/a_i\), with the conjugate polarization on the opposite character in the corresponding phase frame.

Take the interaction as \(V^{\rm Wick}_n=\frac12\sum_{ij}\langle h_{ij,n}^{\mathrm{TT}},:T'_{ij,n}[\phi]:\rangle\) with a counting average on each \(ij\) grid. Wick order the genuine oscillator expression before the occupation compression. The point-split bilocal stress is the negative product of two opposite-shift differences, followed by evaluation on the diagonal, plus the double-difference improvement and the Euler trace term. The free field obeys its Euler equation as an operator identity. For two signed plane waves with full angular tuples \(m,m'\) in the convention \(e^{i(m_0 n+m_{\rm sp}\cdot x)}\), the bilocal term contributes \(B_i B_j\), where \(B_i=\sin((m_i-m'_i)/2)/a_i\). Indeed each opposite-shift difference contributes \(iB_i\). The double-difference improvement is a sum of a longitudinal term and a trace term, both annihilated in the TT contraction. The tensor's midpoint phases are evaluated before taking the spatial average. A \(2\pi\) change of representative changes each affected half-grid phase sign in both the stress and its paired polarization. [Staggered point-split stress](../staggered-point-split-source/README.md) · [Ward trace correction](../offshell-staggered-ward/README.md)

For each of the two scalar factors choose the creation sign \(\sigma=+1\) or annihilation sign \(\sigma=-1\). The two equal signs give pair creation and pair annihilation. Mixed signs give \(a^\dagger a\) after Wick ordering, with both placements of the two scalar factors. Each term is multiplied by one TT creation or annihilation factor with its independent sign. Vacuum contractions in the point-split product have zero spatial character and are removed by Wick ordering. The spatial average enforces \(\sum_{j=1}^3 \sigma_j p_j=0\) modulo \(2\pi\). Every surviving monomial then has time multiplier
\[
 z=\exp\Big(i\sum_{j=1}^3\sigma_j\omega_{p_j}\Big).
\]
Coefficient cancellations, repeated labels and spatially self-inverse characters are allowed in this decomposition.

## Strict exclusion and first-order bound

If \(z=1\), the three full signed angular tuples sum to zero modulo \(2\pi\) in both time and space. Their half-angle tuples satisfy the massless shell. The sum of the first two is on shell because it agrees with the negative third modulo \(\pi\) and each equation uses squared sines. The strict massless triad theorem forces all half-angle sines of one of these three legs to vanish. This forces that leg's spatial character to be zero, which is excluded for both fields. This argument covers temporal aliasing as well as zero unwrapped frequency. [Frozen strict massless triad theorem](https://github.com/the-omega-institute/trureturing/blob/4ec3d7b002601d048d0b4251d1ffa455a4f53651/Golden/Frozen/state/D5/S3/Geometry/Lorentz/CenteredMasslessCFL.lean.json)

Let \(P\) project onto occupation states with total number at most a fixed finite cutoff. It commutes with free evolution \(U_0\) and spatial translations. Compressing the Wick operator to \(V_n=PV^{\rm Wick}_nP\) therefore preserves the momentum selection and the multipliers. The same argument applies to separate number bounds for the two fields. After grouping coincident multipliers, \(V_n=\sum_{z\ne1}z^n V_z\). Thus
\[
 \left\|\sum_{n=0}^{N-1}V_n\right\|
 \le\sum_{z\ne1}\frac{2\|V_z\|}{|1-z|},\qquad
 \frac{1}{N}\sum_{n=0}^{N-1}V_n\longrightarrow0
\]
in norm. Each term has a finite denominator in the fixed finite box. The equal-eigenphase blocks of \(V_0\) vanish even when free many-body eigenphases coincide.

The same denominator gives a bounded Hermitian operator \(A=\sum_{z\ne1}V_z/(z-1)\) on the cutoff space. It satisfies \(U_0^{-1}AU_0-A=V_0\), so its free translates obey \(A_{n+1}-A_n=V_n\). For the one-step ordering \(U_\kappa=U_0e^{-i\kappa V_0}\), conjugation by \(e^{i\kappa A}\) gives \(e^{i\kappa A}U_\kappa e^{-i\kappa A}=U_0+O(\kappa^2)\). The bound and conjugation concern first order at fixed box and occupation cutoff. [Classical staggered response #1442](https://github.com/the-omega-institute/trureturing-experiments/issues/1442) · [Classical four-mode exchange #1438](https://github.com/the-omega-institute/trureturing-experiments/issues/1438)

## Exact nonzero matrix element

Use spatial period four in each direction, \(\tau=1\), and \(a_i=2\), so the CFL sum is \(3/4\). A scalar of spatial momentum \(p=(\pi,0,0)\) goes to \(q=(0,\pi,0)\) while creating one TT quantum at \(k=p-q=(\pi,-\pi,0)\). The scalar angles are \(\omega_p=\omega_q=\pi/3\), and the TT angle is \(\omega_k=\pi/2\). For the scalar annihilation–creation pair the spatial covectors are \(R=(1,-1,0)\), \(B=(1/2,1/2,0)\). Take
\[
 \varepsilon=\begin{pmatrix}1&1&0\\1&1&0\\0&0&-2\end{pmatrix}.
\]
This tensor satisfies the TT constraints and \(\varepsilon:(B\otimes B)=1\). The character \(k\) is spatially self-inverse, and switching between \(k\) and \(-k\) rephases both the \(x\) and \(y\) axes, preserving the displayed polarization in its component frames. The two Wick placements of the scalar operators cancel the overall \(1/2\). With cutoff at least two, the matrix element from \(|1_p;0_{\rm TT}\rangle\) to \(|1_q;1_k\rangle\) is \(N_pN_qN_k\,i^n/\sqrt{8}\) for the unit polarization \(\varepsilon/\sqrt8\). The squared partial-sum magnitude in units of the squared prefactor cycles through \(0,1,2,1\).

The replay verifies the shell angles, both scalar Wick placements on the actual staggered component grids, TT transversality and reciprocal rephasing, and the exact period-four partial sum.

~~~sh
python3 experiments/quantum-geometry/staggered-cubic-fock/ch39-staggered-cubic-fock.py
~~~
