# Hardy-space reciprocal quantization and late-area scattering

The homogeneous expanding material-area Hamiltonian admits an exact time-dependent canonical coordinate \(Y=u-\log R+\log a\) with negative conjugate momentum. Quantize this half-plane on the negative-frequency Hardy space. The direct positive multiplication form has zero domain, while its bounded reciprocal compression defines a self-adjoint inverse Hamiltonian with simple absolutely continuous spectrum. Its forward scale-factor evolution has a complete scattering comparison with multiplication by the classical Hamiltonian in the ambient line representation.

## The homogeneous canonical pair

Use the exact spatially constant sector of the smooth fixed-rest-law material-area model. The canonical one-form per material coordinate length is \(-R\,du\), where \(R=-W>0\) and \(u\) is the homogeneous shape. Let \(a>0\) be the prescribed increasing transverse scale, \(\mathcal H=a'/a\), and \(C=3M^2m_*>0\) with \(m_*=C_{\rm mat}D_0^{4/3}\). The reduced Hamiltonian per coordinate length at reference time \(t\) is \(\mathcal H(R+Ca^2e^u/R)\). Its exact one-form identity is
\[
 -R\,du-\mathcal H(R+Ca^2e^u/R)\,dt
                  =-R\,dY-dR-Ce^Y\,da,\qquad
                  Y=u-\log R+\log a.
\]
Fixed units for the positive arguments of logarithms are understood. On a material circle of coordinate length \(L_x\), the canonical momentum conjugate to \(Y\) is \(p=-L_xR<0\). The total Hamiltonian in the scale factor \(a\) as time is \(V(Y)=L_x C e^Y=\nu e^Y\), where \(\nu=L_x C>0\). The classical equations in this chart give constant \(Y\) and \(R(a)=R(a_0)+C e^Y(a-a_0)\). [Exact homogeneous canonical flow](https://github.com/the-omega-institute/trureturing-experiments/blob/ff40ce3cbaeef7153561a975871872c611345a4d/experiments/quantum-geometry/radiation-homogeneous-areal-boundary/README.md)

Fix \(\hbar>0\). The quantum Hilbert space used here is
\[
 \mathscr H_-=P_-L^2(\mathbb R,dY),\quad
       P_-=\mathbf1_{(-\infty,0)}(D),\qquad D=-i\hbar\partial_Y .
\]
This implements the sign of the expanding trace as a spectral restriction of the self-adjoint line momentum. Equivalently, \(\mathscr H_-\) consists of the boundary functions of the lower-half-plane \(H^2\) space. Define the Fourier transform by the kernel \((2\pi\hbar)^{-1/2}e^{-ipY/\hbar}\). A function in this subspace has an analytic lower-half-plane extension by multiplying its negative-frequency Fourier transform by \(e^{ip(Y+i y)/\hbar}\), \(y<0\). The Plancherel norms of these extensions are bounded by the boundary \(L^2\) norm. Conversely the Hardy boundedness on lower horizontal lines implies negative Fourier support: the analytic Cauchy-Riemann equation makes each Fourier coordinate evolve by \(e^{-py/\hbar}\) with \(y\), which is unbounded as \(y\to-\infty\) on every fixed positive frequency interval. This is the Hardy Fourier characterization, which is independent of the positive normalization \(\hbar\).

The reciprocal construction in this chart uses compression to \(\mathscr H_-\) in the \(Y\)-representation. The earlier logarithmic \((q,P)\) chart uses a coherent-state isometry and a reciprocal symbol on its full oscillator Hilbert space. [Logarithmic-chart reciprocal quantization](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

## Direct positive form obstruction

The direct positive multiplication form on this expanding sector would be \(\int V(Y)|\psi(Y)|^2dY\), restricted to \(\psi\in\mathscr H_-\). Its domain consists only of zero.

For completeness, use the Cayley map
\[
 \zeta(Y)=\frac{Y+i}{Y-i},\qquad
 Y(\zeta)=-i\frac{1+\zeta}{1-\zeta},\qquad
 (\mathcal U F)(Y)=\frac{1}{\sqrt\pi(Y-i)}F(\zeta(Y)).
\]
The map \(\mathcal U:L^2(\mathbb T,dm)\to L^2(\mathbb R,dY)\) is unitary, since \(dm=dY/[\pi(1+Y^2)]\) on the real-line parametrization, with \(dm\) the normalized angular measure. It maps the positive disk Hardy space onto \(\mathscr H_-\). To verify the subspace identity directly, the images of the nonnegative disk Fourier powers \(\zeta^n\) are linear combinations of \((Y-i)^{-j}\), \(1\le j\le n+1\). Their Fourier support is negative, from the residue or Laplace transform of a denominator with pole in the upper half plane. The images of the strictly negative disk Fourier powers are rational functions with poles only in the lower half plane, decaying as \(1/|Y|\), and have positive Fourier support. Since all Fourier powers form a complete orthonormal basis on the circle, the two transformed subspaces are exactly the negative and positive frequency subspaces of the line.

Every nonzero disk Hardy vector has an integrable logarithm of the modulus of its boundary function. Indeed factor out its finite vanishing order at zero, leaving a Hardy function whose value at zero is nonzero. Jensen's circle inequality gives a uniform lower bound on the integral of the log modulus on circles of radius less than one. Its positive part has bounded integrals from the \(H^2\) bound and \(\log_+ r\le r^2\). This bounds the integrals of the negative parts, and Fatou applied to the radial boundary values gives their integrability. The Cayley prefactor in \(\mathcal U\) has an integrable log modulus against \(dY/(1+Y^2)\). Thus every nonzero \(\psi\in\mathscr H_-\) satisfies
\[
                     \int_{\mathbb R}
                       \frac{\log|\psi(Y)|}{1+Y^2}\,dY>-\infty .
\]
If the direct positive form were finite, \(e^{Y/2}\psi\) would be in \(L^2\). For \(Y\ge0\), one has
\[
              \log|\psi(Y)|\le
                -Y/2+\log_+|e^{Y/2}\psi(Y)|.
\]
The second term has finite weighted integral from its \(L^2\) bound, while \(\int_0^\infty Y/(1+Y^2)dY=\infty\). The negative log part would therefore have infinite integral, contradicting the Hardy property. This proves the zero-domain assertion.

## Bounded reciprocal and spectral type

Set
\[
 b(Y)=(1+\nu e^Y)^{-1},\qquad
 B=P_-M_b|_{\mathscr H_-},\qquad K=B^{-1}-1 .
\]
Here \(M_b\) is bounded line multiplication. The compression satisfies \(0<B\le1\) in form order, since \(0<b<1\) everywhere and every nonzero Hardy vector has positive \(L^2\) mass. It is injective and has dense range. The spectral inverse therefore defines a densely defined nonnegative self-adjoint operator \(K\) on \(\mathscr H_-\).

The explicit Cayley isometry intertwines \(B\) with the disk Hardy Toeplitz operator of symbol
\[
             \omega(e^{i\theta})
                    =b\big(\cot(\theta/2)\big),
                         \qquad 0<\theta<2\pi .
\]
Indeed \(Y(e^{i\theta})=\cot(\theta/2)\), and the full-space unitary carries line multiplication to multiplication by \(\omega\), and \(P_-\) to the disk Hardy projection. The symbol is bounded, real and nonconstant, and its essential infimum and supremum are zero and one. It is strictly increasing on \(0<\theta<2\pi\), with one discontinuity at the identified endpoint. For every \(0<\lambda<1\), its strict sublevel consists of the single open arc
\[
                0<\theta<\theta_\lambda,\qquad
      \cot(\theta_\lambda/2)=\log\left(\frac{1-\lambda}{\nu\lambda}\right).
\]
The point at the discontinuity has no spectral symbol measure.

Apply Sobolev and Yafaev, *On spectral analysis of self-adjoint Toeplitz operators*, arXiv:1906.07075, Theorem 3.5, Corollary 3.10 and Theorem 4.14. Their Condition 2.1 holds since \(\omega\) is integrable, real and bounded below. Their Condition 4.1 holds on \(\Lambda=(0,1)\) with one arc for almost every level, as just verified. Thus \(B\) is purely absolutely continuous with spectrum \([0,1]\) and multiplicity one. Their spectral representation is unitary onto \(L^2((0,1),d\lambda)\), where \(B\) acts by multiplication by \(\lambda\). [Primary spectral theorem](https://arxiv.org/abs/1906.07075)

Under the additional change of spectral variable \(E=\lambda^{-1}-1\), the measure satisfies \(d\lambda=(1+E)^{-2}dE\) after reversing orientation. Multiplication by the positive square root of this density turns that representation into \(L^2((0,\infty),dE)\), where \(K\) acts by multiplication by \(E\). Hence \(K\) has simple purely absolutely continuous spectrum \([0,\infty)\).

In particular its scale-factor propagator is a unitary group on the expanding-trace Hilbert space:
\[
         U(a,a_0)=e^{-i(a-a_0)K/\hbar}.
\]
It exists for any \(a,a_0>0\) as an operator on this Hilbert space. No domain restriction associated with the finite backward endpoint of an individual classical positive-\(R\) trajectory occurs in this unitary construction.

## A complete forward scattering comparison

Let \(M_V\) be the self-adjoint line multiplication by \(V(Y)=\nu e^Y\) on the ambient Hilbert space \(L^2(\mathbb R,dY)\). The two Hamiltonians \(K\) and \(M_V\) have simple absolutely continuous spectrum on \([0,\infty)\): for \(M_V\), this follows directly from the increasing change of variable \(E=V(Y)\) with \(dY=dE/E\).

We will prove that the wave operator for positive scale-factor increments,
\[
 \mathcal W_+=\operatorname{s-lim}_{T\to\infty}
                    e^{iTK/\hbar}P_-e^{-iTM_V/\hbar},
\]
exists from the ambient line to \(\mathscr H_-\) and is unitary between these spaces. The proof uses the exact bounded reciprocal to compare vectors in the actual domain \(D(K)\).

Write \(P=P_-\), \(S=1-P\), \(C_1=M_{1+V}\), and \(b=(1+V)^{-1}\). When needed extend the notation \(B\) to its zero extension \(PM_bP\) on the ambient line. For \(f\in C_c^\infty(\mathbb R)\), put \(h_T=e^{-iTV/\hbar}f\) and
\[
               \Phi_T=e^{iTK/\hbar} B P C_1 h_T .
\]
For each fixed \(T\), the vector \(BPC_1h_T\) belongs to \(D(K)=\operatorname{Ran} B\) and its \(K\) image is \((1-B)PC_1h_T\). Dependence on \(T\) is continuously differentiable in the Hilbert space, with continuous graph image, because \(f\) is smooth with compact support and multiplication by \(V\) is bounded there. Differentiating \(\Phi_T\) is therefore justified by the self-adjoint unitary graph-domain derivative. It gives
\[
 \begin{split}
 \frac{d}{dT}\Phi_T
  &=\frac i\hbar e^{iTK/\hbar}
          \left[(1-B)P C_1 h_T - B P C_1 M_V h_T\right]\\
  &=\frac i\hbar e^{iTK/\hbar}
                         P M_b S C_1^2 h_T .
 \end{split}                                                    \tag{1}
\]
For the second equality, combine \(C_1+C_1 M_V=C_1^2\) and use \(M_bC_1=1\). In particular \(PC_1-BPC_1^2=PM_b(1-P)C_1^2\) on the compactly supported smooth inputs involved.

The positive-frequency leakage of the test functions in (1) decays faster than any power of \(T\). In fact for any fixed \(g\in C_c^\infty\), the Fourier transform of \(e^{-iTV/\hbar}g\) at momentum \(p\ge0\) has phase \(-[TV(Y)+pY]/\hbar\). On the compact support of \(g\), its derivative has absolute value at least \(c(T+p)\) for \(T\ge1\), since \(V'(Y)=V(Y)>0\) there. Repeated integration by parts dividing by this phase derivative gives, for each integer \(j\ge1\), an absolute bound \(C_j(T+p)^{-j}\), with constants depending on the support, derivatives of \(V,g\), and \(\hbar\). To verify uniformity at each step, the higher spatial derivatives of the phase are \(O(T+p)\) on the support, and each differentiation of reciprocal phase factors preserves their bounds with at least one denominator \((T+p)\) per integration by parts. Boundary terms vanish for smooth compact support. Integration of the square over \(p\ge0\) gives
\[
              \|S e^{-iTV/\hbar}g\|=O(T^{-j+1/2}).
\]
By taking \(g=(1+V)^2 f\) in (1), choose \(j\ge3\), so the derivative is integrable in norm over \(T\ge1\). This proves convergence of \(\Phi_T\).

Furthermore,
\[
 BPC_1h_T-Ph_T=-PM_b S C_1h_T ,
\]
whose norm vanishes by the same estimate for \(g=(1+V)f\). Thus the indicated wave operator converges on \(C_c^\infty\). The norm of \(Ph_T\) converges to \(\|f\|\), since \(Sh_T\to0\). The limiting operator is isometric on the dense test space and extends to an isometry on the full ambient line by the uniform norm bound on each approximating operator. The strong limit defines an isometry whose range is a closed subspace of \(\mathscr H_-\).

Shifting the parameter \(T\) by an arbitrary fixed real number \(s\) in the strong limit proves
\[
          e^{-isK/\hbar}\mathcal W_+
                     =\mathcal W_+ e^{-isM_V/\hbar}.
\]
Its range is therefore reducing for \(K\). The simple absolutely continuous spectral representations of \(K,M_V\) make the range equal to all of \(\mathscr H_-\). More explicitly, after applying their two scalar energy-space unitaries, \(\mathcal W_+\) becomes an isometry of \(L^2((0,\infty),dE)\) into the same space, intertwining all multiplication spectral projections. It must be multiplication by a measurable function of modulus one, since an operator commuting with every indicator multiplication on a scalar \(L^2\) space is a multiplication operator. The isometry condition forces its modulus to be one almost everywhere. This proves surjectivity and completeness.

## Forward survival and the rescaled trace

Given any normalized initial state \(\psi\in\mathscr H_-\), let \(f=\mathcal W_+^*\psi\), a uniquely determined normalized ambient \(L^2\) state. The strong wave limit, together with vanishing positive-momentum leakage for compactly supported comparison states and then density, gives
\[
            \|e^{-iTK/\hbar}\psi-e^{-iTV/\hbar}f\|_{L^2(\mathbb R)}
                                     \longrightarrow0 \qquad(T\to+\infty).
                                                                    \tag{2}
\]
The full norm comparison uses \(S e^{-iTV/\hbar}f\to0\) for arbitrary \(f\in L^2\), by approximating in norm by compactly supported smooth functions. Both sides have norm one, so (2) implies \(L^1(dY)\) convergence of their squared moduli. The probability density for the canonical coordinate \(Y\), measured by compression of the line position projections, tends to \(|f(Y)|^2\). In particular the survival probability in any fixed measurable \(Y\)-set \(\mathcal A\) tends to \(\int_\mathcal A |f(Y)|^2\,dY\).

The physical trace observable on \(\mathscr H_-\) is \(R=-D/L_x>0\) by spectral calculus on the negative-momentum subspace. For \(T>0\), consider its rescaled probability law \(R/T\) under the state at scale factor \(a=a_0+T\). For the ambient comparison \(h_T=e^{-iTV/\hbar}f\), the characteristic function of the signed momentum \(D/T\) satisfies
\[
 \begin{split}
 \langle h_T,e^{isD/T}h_T\rangle
     &=\int \overline{f(Y)} f(Y+s\hbar/T)
        e^{-iT[V(Y+s\hbar/T)-V(Y)]/\hbar}dY\\
     &\longrightarrow \int |f(Y)|^2e^{-isV'(Y)}dY .
 \end{split}
\]
Here the exponential of \(D\) translates by \(s\hbar/T\). The convergence follows directly from uniform continuity and the first derivative on compact support for smooth compactly supported \(f\). For general \(f\in L^2\) approximate by these functions, using the unitary bounds on both characteristic function operators. Equation (2), again with bounded unitary test operators, transfers the limit to the exactly evolved Hardy state. By the continuity theorem for characteristic functions, the probability measures of \(R/T\) converge weakly to the pushforward of \(|f(Y)|^2dY\) by
\[
                             Y\ \longmapsto\
                 \frac{V'(Y)}{L_x}= C e^Y>0 .                   \tag{3}
\]
In particular the probability of \(R\) in every fixed bounded positive interval tends to zero, since the limiting rescaled law has no atom at zero. To see this directly, for any \(\epsilon>0\) the fixed interval divided by \(T\) is eventually contained in the closed interval \([0,\epsilon]\); apply weak convergence and then \(\epsilon\downarrow0\). This is ballistic growth of the positive trace in future scale-factor increments, with the same velocity function as the exact classical homogeneous dynamics.

The proof is for the spatially constant, smooth fixed-rest-law model in its homogeneous half-plane canonical chart. The complete forward wave operator connects this quantization to the multiplication Hamiltonian in the ambient line, and the finite-cutoff log-chart reciprocal construction remains a separate quantization.

## Replay

The NumPy companion checks the pinned homogeneous canonical identity, the explicit Cayley normalization and logistic sublevel arc, the bounded reciprocal residual algebra, and finite Fourier diagnostics of the forward positive-frequency suppression and rescaled momentum characteristic functions. The latter are comparison multiplication evolutions for compactly supported initial data. For \(\hbar=\nu=1\) it samples the normalized bump proportional to \(e^{-1/(1-Y^2)}\) on \(|Y|<1\) in a periodic box of width 20 with \(2^{16}\) sample points. At scale increment \(T=1024\), the computed forbidden positive momentum probability is approximately \(3.4\times10^{-20}\), and the maximum error for the three tested ballistic characteristic parameters is about \(1.2\times10^{-6}\). The exact strong wave limit and its transfer to the Hardy dynamics follow from the proof above.

~~~sh
python3 -B ch39-radiation-homogeneous-hardy-scattering.py
~~~

Use the optional `--source` argument for the pinned homogeneous manuscript when it is outside the sibling layout.
