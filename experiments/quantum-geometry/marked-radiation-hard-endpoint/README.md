# A hard-endpoint obstruction in the marked planar radiation cubic

On every sharp time interval at positive volume, the first-order cubic transfer from a fixed planar radiation phonon has a divergent two-phonon output as the spatial cutoff is removed. The divergence comes from pairs with opposite directions and grows as the seventh power of the cutoff in squared norm. A smooth time window with compact support inside the interval gives a square-summable output for the same input. [Research issue #2190](https://github.com/the-omega-institute/trureturing-experiments/issues/2190) · [Planar marked cubic](https://github.com/the-omega-institute/trureturing-experiments/pull/2185) · [Finite resonant transition](https://github.com/the-omega-institute/trureturing-experiments/pull/2189)

## Fixed incoming mode and mixed-direction vertex

Use the pure marked ADM radiation barotrope with the homogeneous log-volume clock, the fixed linear comoving-curvature variables, and the planar periodic scalar sector. Write \(t=\eta-\eta_{\rm B}>0\), \(a=a_{\rm rad}t\), \({\cal H}=1/t\), \(c=1/\sqrt3\), \(A=M^2a/2\), and \(L=(3Mca_{\rm rad})^{-1}\). The normalized curvature field is \(\chi\), and \(\xi=L\chi\). The mode frequencies are \(\omega_j=c|j|\). The two linear shape variables satisfy \(u=\xi'-2{\cal H}\xi\), \(w=u+{\cal H}\xi\), where the prime is the conformal-time derivative. Put \(D=c\partial_x\).

Fix the incoming wave number \(k>0\). The mixed-direction daughters can be written uniquely as the unordered pair \(p=k+n,\ q=-n\), \(n\ge1\). The mismatch is \(\omega_p+\omega_q-\omega_k=2cn\). In extracting the ordered coefficient of \(a_k^\dagger a_pa_q\), the spatial multipliers \(D\) on the three labeled amplitudes are \(ic(-k,k+n,-n)\), and their temporal multipliers are \(ic(k,-k-n,-n)\). In particular the two high temporal multipliers share their leading sign while the spatial signs are opposite.

In the cubic integral normalized by \(aA/c^2\), the raw density after the first integration by parts is obtained from
\[
 \frac{H_{\eta,3}}{aA}
 =\int\left[u u_x^2-3w_x w u_x-\frac{w_xu_{xx}u_x}{2{\cal H}^2}
 -2u w_x^2-\frac{\xi_{xx}}{6{\cal H}}
   \left(6{\cal H}^2w^2+(2w+4u)u_{xx}+\tfrac72 u_x^2+w_x^2\right)\right]d^3x.
\]
These relations hold before taking a chiral restriction. Only two terms can have an \(n^5\) coefficient with \(k\) fixed. In \(D\) variables they are
\[
 -\frac{3}{2{\cal H}^2}(Dw)(D^2u)(Du),
 \qquad
 -\frac{1}{2{\cal H}}(D^2\xi)(2w+4u)(D^2u).
\]
In the first product, the low leg must be in \(Dw\) or \(Du\). In either case the two assignments of the high legs cancel the leading term since the odd spatial derivative flips sign and the even one does not. In the second product the low leg sits in \(2w+4u\), with value \(6ick-10{\cal H}\). The two high assignments have the same leading term and their factor of two is canceled by the ordered coefficient convention. Thus the ordered bracket is
\[
 \frac{(ic)^5(6ick-10{\cal H})}{2{\cal H}}\,n^5+O(n^4)
 = \left(-\frac{k}{9{\cal H}}-\frac{5ic}{9}\right)n^5+O(n^4).
\]
The surviving leading coefficient comes from eliminating the second trace term.

With the Fourier normalization \(1/\sqrt{2{\cal V}\omega_j}\), multiply this bracket by \(aA L^3/(2c^2\sqrt{2{\cal V}}\sqrt{\omega_k\omega_{k+n}\omega_n})\). Hence the ordered coefficient \(A_{k;k+n,-n}(t)\) satisfies
\[
 A_{k;k+n,-n}(t)
  =-\Lambda_k n^4(kt^3+5ic\,t^2)+O(n^3),\qquad
 \Lambda_k=\frac{M^2a_{\rm rad}^2 L^3}{36c^{7/2}\sqrt{2{\cal V}k}}.
\]
The expansion holds with any fixed number of time derivatives on a compact positive-time interval. Each unnormalized term is a finite product of the mode multipliers and smooth powers of \(a,{\cal H}\), with a common, time-independent frequency normalization.

## Boundary term and cutoff limit

The normalized daughter state has distinct momenta. Its first derivative in the cubic coupling therefore contains the factor two for the ordered pair. It equals
\[
 m_n=-2i\int_{t_0}^{t_1} e^{2icnt}\overline{A_{k;k+n,-n}(t)}\,dt .
\]
Integrating by parts, once for the error term and twice for the displayed leading term, gives
\[
  m_n=\frac{\Lambda_k}{c}n^3
     \left[e^{2icnt}B(t)\right]_{t_0}^{t_1}+O(n^2),
 \qquad B(t)=kt^3-5ic\,t^2 .
\]
Since \(|B(t)|^2=k^2t^6+25c^2t^4\) increases strictly for \(t>0\), the boundary difference has a positive lower bound independent of \(n\) whenever \(t_1>t_0>0\).

Write \(\theta=2c(t_1-t_0)\) and \(B_i=B(t_i)\). At the sharp triple radius cutoff \(R\) the mixed states have \(n\le\lfloor R-k\rfloor\), and those states are mutually orthogonal. Other two-phonon states with \(p+q=k\) have two positive daughter momenta and thus form a finite set. After summing the squared leading term and errors,
\[
 \lim_{R\to\infty}
 \frac{\|\Pi_2 \partial_\lambda U_{\lambda,I,R}|_{\lambda=0}|k\rangle\|^2}{R^7}
 =\frac{(\Lambda_k/c)^2}{7}
   \begin{cases}
       |B_1|^2+|B_0|^2, & \theta\notin2\pi\mathbb Z,\\
       |B_1-B_0|^2, & \theta\in2\pi\mathbb Z .
   \end{cases}
\]
For the first case, the partial sums of \(e^{in\theta}\) are bounded at fixed \(\theta\), so summation by parts makes the weighted cross term \(O(R^6)\). In the second case the phase difference is one for every \(n\). The squared-amplitude errors sum to \(O(R^6)\). Both constants are positive. Each fixed pair has a well-defined first-order matrix coefficient, but these coefficients cannot be components of a two-phonon Fock vector for a fixed nonzero sharp interval and the stated endpoint readouts.

If the first-order interaction is multiplied by a smooth real function of compact support in \((t_0,t_1)\), all boundary terms vanish in repeated integration by parts. For each fixed \(k\), its mixed pair coefficient then decays faster than any power of \(n\). The same frequency estimate controls the triple-creation tail for any fixed finite occupation input in the planar sector, since its mismatch is the sum of the three outgoing positive frequencies. This establishes a smoothed first-order vector on the finite occupation span. Common interacting domains and the nonlinear propagator after cutoff removal remain open.

## Replay

    python3 -B ch39-marked-radiation-hard-endpoint.py

The replay uses the full mixed-sign cubic and compares the resulting finite cutoff sums with both endpoint limits.
