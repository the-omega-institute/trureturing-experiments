# Quantum response of a staggered transverse-traceless mode

A prescribed conserved stress drives the linear transverse-traceless (TT) field into a coherent state. On one staggered lattice mode the coherent displacement reproduces the classical retarded field. Two four-step stress histories with the same total, first moment and squared norm give distinct vacuum overlaps. The calculation uses an externally supplied stress in the physical TT Fock sector. Coupled nonlinear matter evolution remains a separate problem. [Research issue #1442](https://github.com/the-omega-institute/trureturing-experiments/issues/1442) · [Continuum retarded coherent response, Laga and Suyama](https://arxiv.org/abs/2604.20228) · [Retarded spin-two source](../retarded-spin2-source/README.md) · [Scalar Fock pulse](../centered-quantized-source-pulse/README.md)

## Canonical mode and Weyl kicks

Use time step \(\tau\) and spatial steps \(a_i\). The positive spatial operator \(L=-\sum_i\Delta_i^2\) has vertex symbol \(\lambda(k)=\sum_i4\sin^2(a_i k_i/2)/a_i^2\), with the same symbol on all shifted component grids. Take an orthonormal real spatial TT mode with \(0<\tau^2\lambda<4\) and choose \(0<\theta<\pi\) with \(\cos\theta=1-\tau^2\lambda/2\). In the oscillator normalization used here the projected source \(f_n\) and the mode coordinate satisfy
\[
 q_{n+1}-2\cos\theta\,q_n+q_{n-1}=\tau^2 f_n.
\]
The source amplitude includes the stipulated linear coupling. For the free oscillator let
\[
 q_n=\sqrt{\frac{\tau}{2\sin\theta}}
 \bigl(a e^{-in\theta}+a^\dagger e^{in\theta}\bigr),\qquad [a,a^\dagger]=1.
\]
Then \([q_n,q_{n+1}]=i\tau\), the canonical normalization for \(q_n\) and \((q_{n+1}-\cos\theta\,q_n)/\tau\).

Write \(D(z)=\exp(z a^\dagger-\bar z a)\). A kick \(\exp(i\tau f_n q_n)\) equals \(D(z_n)\) with \(z_n=i\sqrt{\tau^3/(2\sin\theta)}\, f_n e^{in\theta}\). The Weyl law gives the finite product with later kicks on the left as
\[
 U_f=e^{i\Gamma_f}D(z_f),\qquad
 z_f=\sum_n z_n,\qquad
 \Gamma_f=\frac{\tau^3}{2\sin\theta}
 \sum_{m>n} f_m f_n\sin((m-n)\theta).
\]
Conjugation by one kick at time \(n\) shifts \(q_m\) by \(\tau^2 f_n\sin((m-n)\theta)/\sin\theta\). Summing only the kicks \(n<m\) gives the retarded solution at \(m\), since this kernel has value zero at lag zero, value \(\tau^2\) at lag one, and obeys the free recurrence thereafter. With the vacuum as the reference input, \(\langle U_g0,U_f0\rangle\) has phase \(\Gamma_f-\Gamma_g+\operatorname{Im}(\bar z_g z_f)\) and modulus
\[
 V(f,g)=\exp\!\left[-\frac{\tau^3}{4\sin\theta}
             \left|\sum_n(f_n-g_n)e^{in\theta}\right|^2\right].
\]

## Conserved four-step source

Take \(\tau=1\), \(a_i=2\), and even spatial periods. The strict CFL sum is \(3/4\). The real spatial character with step angles \((\pi,\pi,\pi)\) has \(\lambda=3\) and \(\theta=2\pi/3\). Let \(Q=e e^{\mathsf T}-v v^{\mathsf T}\) for \(e=(1,-1,0)/\sqrt2\) and \(v=(1,1,-2)/\sqrt6\). The rational \(Q\) has trace zero, annihilates \((1,1,1)\), and has squared tensor norm two. Set \(T_{0\nu}=0\). On each \(ij\)-component's actual staggered grid take \(T_{ij}\) proportional to \(f_n Q_{ij}\cos(\pi\sum_i x_i/a_i)\). Each such grid has zero or two half-step offsets, so the real character takes the values \(\pm1\). The divergence of this profile vanishes because its staggered spatial covector is \((1,1,1)\). The time dependence is unrestricted by conservation, as all components with a time index vanish. Divide the spatial profile by its norm so its projected source coefficient is \(f_n\). For counting measure and \(N_{\rm sp}\) spatial vertices this norm is \(\sqrt{2N_{\rm sp}}\).

For \(\zeta=e^{2\pi i/3}\), choose \(f=(1,2,2,1)\) and \(g=(2,1,1,2)\) on \(n=0,1,2,3\). Both have total \(6\), first moment \(9\), squared norm \(10\), and the same multiset. The two sums \(\sum_n f_n\zeta^n,\sum_n g_n\zeta^n\) are \(0,3\). The retarded response to \(f\) vanishes after the source. The response to \(g\) starts its free tail with \(3,-3\). The Weyl phases are \(2,1/2\), so \(\langle U_g0,U_f0\rangle=\exp(i\,3/2)\exp(-3\sqrt3/2)\). The silent history returns the oscillator to vacuum with a nonzero phase.

In the same spatial mode, the five-step histories \(f=(2,1,3,1,2)\) and \(g=(1,2,3,2,1)\) have equal total \(9\), first moment \(18\), squared norm \(19\), and the same multiset. Both return the oscillator to vacuum since their three residue sums modulo three are all \(3\). Their phases are \(1/2\) and \(7/2\), giving \(\langle U_g0,U_f0\rangle=\exp(-3i)\) with unit visibility.

## Compact spatial TT stress and the infrared limit

For the open spatial lattice define the operator matrix \(\Pi_{ij}=\delta_{ij}L+\Delta_i\Delta_j\). Its entries have the correct half-grid shifts for their indices. For a compact symmetric tensor \(S_{kl}\) on its component grids, put
\[
 \mathcal T_{ij}=\sum_{k,l}\bigl(\Pi_{ik}\Pi_{jl}
                        -\tfrac12\Pi_{ij}\Pi_{kl}\bigr)S_{kl}.
\]
The identities \(\sum_i\Delta_i\Pi_{ij}=0\), \(\Pi^2=L\Pi\), and \(\operatorname{tr}\Pi=2L\) prove exact spatial transversality and zero trace. The support stays finite. For instance \(S_{yy}=\delta_0\) gives a nonzero tensor, as its Fourier TT projection along the \(x\) direction is nonzero. Its symbol is \(\lambda^2\) times the usual spatial TT projection, so the constructed stress is \(O(|k|^4)\) near zero.

Every compact symmetric spatial stress with zero divergence already satisfies \(\widehat{\mathcal T}_{ij}(k)=O(|k|^2)\). Use physical-position Fourier phases on the staggered component grids. Transversality reads \(s_i(k)\widehat{\mathcal T}_{ij}(k)=0\), summed in \(i\), where \(s_i=2\sin(a_i k_i/2)/a_i=k_i+O(|k|^3)\). Comparing the degree-one terms forces the constant tensor to vanish. The degree-two terms make the linear Taylor coefficient \(A_{ij\ell}\) antisymmetric in \(i,\ell\). It is symmetric in \(i,j\) by symmetry of the stress. Cycling those two identities gives \(A_{ij\ell}=-A_{ij\ell}\).

In strict CFL, \(\sin\theta(k)=\tau\sqrt{\lambda(k)}\sqrt{1-\tau^2\lambda(k)/4}\) is comparable to \(|k|\) near zero, and the factor in the second square root is bounded away from zero throughout the Brillouin zone. Thus finite temporal pulses of compact spatial TT sources give square-integrable Fock displacements. For a square pulse of \(N\) steps with spatial profile \(\mathcal T\), the spectral factor is \((1-\cos(N\theta))/(1-\cos\theta)\). With the orthonormal spatial Fourier and polarization measure, the limiting vacuum exponent on the infinite lattice is
\[
 -\log V_\infty=\frac{\tau^3}{4}
 \int \frac{\|\widehat{\mathcal T}(k)\|^2}
 {\sin\theta(k)\,[1-\cos\theta(k)]}\,d\mu(k).
\]
The denominator scales as \(|k|^3\) at zero and the vanishing-order estimate makes this integral finite in three spatial dimensions. The cosine term tends to zero by coarea and Riemann–Lebesgue since the group-frequency gradient is nonzero outside a measure-zero set. Finite periodic lattices instead have a discrete sum of mode oscillations and can exhibit recurrences.

Exactly silent sources of finite spatial and temporal support arise by choosing a compact TT field \(H_n\) and taking the projected source \(f_n=(H_{n+1}-2H_n+H_{n-1})/\tau^2+LH_n\), with all time-index components zero. The retarded response is \(H\) itself. In each nonzero spatial mode the temporal transform of the wave stencil vanishes at \(e^{i\theta}\), so the outgoing Weyl displacement is zero. This construction allows the spatial profile to vary between the time slices.

## Exact replay

The standard-library script checks the periodic TT tensor at its staggered locations, retarded recurrence against the kick response, the four-step and five-step spectral sums and phases, and a nonzero compact wave-stencil source with an exactly compact response.

~~~sh
python3 experiments/quantum-geometry/staggered-tt-quantum/ch39-staggered-tt-quantum.py
~~~
