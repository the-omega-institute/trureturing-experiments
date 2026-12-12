# The high spatial momentum limit of the corrected trace covariance

Fix a smooth coupled late branch and a finite corrected list. Use the scaled variables of the bounded spatial-momentum comparison, and fix the window and its reference time throughout the limit. A normalized trace covariance for a temporal carrier near the positive light cone has an exact order-\(p\) limit as the external spatial momentum \(p\) tends to infinity. The limit is a quadratic form of the signed rescaled field two-point function on null separation. Its sign on the coupled curved branch remains open. [Trace covariance at bounded spatial momentum](../corrected-trace-spatial-band/README.md)

## Statement and pair measure

Write \(\tau\) for scaled time, \(b\) for the scaled scale factor, \(H=b'/b\), \(X=b''/b\), and \(U_i=m_i^2b^2+\alpha_i X\). Put \(w_i=c_i\alpha_i^2\). The corrected moments give
\[
 \sum_i w_i=\sum_i w_i U_i(\tau)=0,\qquad
 \sum_i c_i\alpha_i m_i^2=0.
\]
Let \(C_{T,P}\) be the spatial Fourier fiber of the temporal covariance with normalization \(a(T)^{-3}\), symmetrized in time as required for a real spacetime test. Fix \(f\in C_c^\infty(J;\mathbb C)\) on a compact interior scaled window \(J\), and let \(p=|P|\), \(\sigma\in\mathbb R\),
\[
 G_p(\tau)=e^{i(p+\sigma/p)\tau}f(\tau),\qquad D=f'+Hf .
\]
For an exact rescaled outgoing mode \(V_i\), define \(B_i(\tau,k)=\sqrt{2k}\,e^{ik\tau}V_i(\tau,k)\). Momentum-dependent constant phases may be chosen independently for estimates. Then
\[
 \begin{split}
 \lim_{p\to\infty}\frac{C_{T,P}[G_p]}{p}
 &=\frac{\epsilon\hbar^2}{8\pi^2}
   \int_0^\infty du\int_{u/2}^\infty dk\,
      \sum_i w_i \left|\int_J e^{-iu\tau}D(\tau)B_i(\tau,k)\,d\tau\right|^2 .
 \end{split}
 \tag{1}
\]
The signed integrand is integrable. The scaled covariance includes the massless conformal vacuum, whose centered trace vanishes. The error in (1) before taking the limit is \(O(\log(2+p)/p)\) for each fixed branch and window, uniformly for \(\sigma\) in a compact set and for envelopes in a bounded \(C_c^N(J)\) class with sufficiently large fixed \(N\).

Use the two internal lengths \(k,l\) with total momentum \(P\). Azimuthal integration gives measure \(2\pi kl\,dk\,dl/p\) on \(|k-l|\le p\le k+l\). Set \(u=k+l-p\) and \(x=(k-l+p)/(2p)\), so
\[
 k=px+u/2,\qquad l=p(1-x)+u/2,\qquad
 d^3q=2\pi kl\,dx\,du,\quad 0\le x\le1,\quad u\ge0.
\]
The exact product of modes has a factor \(1/(2\sqrt{kl})\) multiplying \(e^{-i(k+l)\tau}B_i(\tau,k)B_i(\tau,l)\). This removes the \(kl\) in the measure upon taking the squared norm. The Wick factor with unnormalized angular measure is \(2\epsilon\hbar^2/(2\pi)^3\). Combining it with the Jacobian and the squared product gives \(\epsilon\hbar^2/(8\pi^2)\) before temporal symmetrization.

## Convergence at the two ends of the pair interval

Absorb the bounded detuning into \(f_p=e^{i\sigma\tau/p}f\) and put \(D_p=f_p'+Hf_p\). Transferring time derivatives onto \(G_p\) gives the exact oscillatory amplitude
\[
 \int_J e^{-iu\tau}\bigl(ip\alpha_iD_p+Q_{i,p}\bigr)
                   B_i(\tau,k)B_i(\tau,l)\,d\tau ,
 \qquad Q_{i,p}=m_i^2 b^2 f_p+\tfrac{\alpha_i}{2}
                    (f_p''+2Hf_p').
\]
The external \(p^2\) term cancels the second time derivative of the carrier. On the opposite temporal branch the Fourier distance becomes \(2p+u\) after the same detuning convention. The compact time support and bounded differentiated mode amplitudes give arbitrary inverse powers of this distance by time integration by parts, even before summing species. This contribution remains negligible after the polynomial powers of \(p\) in the trace row. Temporal symmetrization therefore contributes a factor \(1/2\) to the leading branch.

Fix a time anchor and write \(I_i=\int_{\rm anchor}^{\tau} U_i\). Uniformly on the window, including each fixed finite number of time derivatives, the exact high-momentum symbols obey
\[
 B_i(\tau,k)=1-i\,\chi(k)I_i(\tau)/(2k)+O(\langle k\rangle^{-2}),
\]
where \(\chi\) is a smooth cutoff equal to zero near zero and to one at large momentum. This follows from the outgoing high-order comparison after constant rephasing. At bounded \(k\) the displayed remainder bound follows from the exact bounded time jets and positive masses. The product and its time derivatives are uniformly bounded on the whole momentum range.

By symmetry in \(k,l\), use the half \(x\le 1/2\), multiply by two, and change \(x\) to \(k\), with \(dx=dk/p\). The factor of two cancels the temporal factor \(1/2\). After dividing the covariance by \(p\), the leading \(p^2\) squared amplitude is thus integrated in \(dk\,du\). Expanding its signed squared Fourier integrals, the all-constant and first-order mode terms cancel by \(\sum w_i=\sum w_i I_i=0\). Differentiated compact amplitudes and integrations by parts in time give the bound
\[
 C_N\langle u\rangle^{-N}
   \bigl(\langle k\rangle^{-2}+\langle l\rangle^{-2}\bigr)
\]
for this signed integrand. Replacing the hard mode \(B_i(\tau,l)\) by one gives a difference bounded by
\[
 C_N\langle u\rangle^{-N}
  \bigl(\langle l\rangle^{-1}\langle k\rangle^{-1}
           +\langle l\rangle^{-2}\bigr).
\]
Indeed the linear \(1/l\) term against the constant pair amplitude cancels, and its product with deviations from the constant soft amplitude costs another inverse radius. On this half \(l\ge p/2\), \(k\le l\), and \(k\in[u/2,p/2+u/2]\). The last error has integral \(O(\log(2+p)/p)\). The missing tail of the limiting \(k\) integral is \(O(p^{-1})\). A polarized version of the first signed estimate shows that replacing \(D_p\) by \(D\) also costs \(O(p^{-1})\).

The mixed term between the order-\(p\) row and \(Q_{i,p}\), after division by \(p\), is integrated with \(dx\,du\). Its all-constant component cancels by \(\sum c_i\alpha_i m_i^2=\sum c_i\alpha_i^2=0\). The remaining components have a factor \(O(\langle k\rangle^{-1}+\langle l\rangle^{-1})\) and rapid \(u\) decay, giving \(O(\log(2+p)/p)\) by the same change of variables. The squared \(Q_{i,p}\) term, which has no factor of \(p\), contributes \(O(p^{-1})\) after normalization. These estimates prove (1) and its rate. Their constants involve finitely many compact time derivatives, so they give the stated bounded-envelope uniformity.

## Null two-point kernel and constant-potential check

Put \(r=t-s\) in scaled time coordinates. The signed kernel in (1) is
\[
 L(t,s)
 =\int_0^\infty \frac{4k\sin(kr)}{r}
        \sum_i w_i V_i(t,k)\overline{V_i(s,k)}\,dk .
 \tag{2}
\]
To obtain it, first fix a finite \(k\) cutoff. Integration over \(0\le u\le2k\) gives \(2e^{-ikr}\sin(kr)/r\), which combines with \(B_i(t,k)\overline{B_i(s,k)}\) to give (2). Removing the cutoff after the test is justified by the signed integrable bounds in (1). In the convention \(d^3k/(2\pi)^3\) for the rescaled field two-point function, (2) is \(8\pi^2\) times the signed two-point function evaluated at spatial radius \(|r|\).

For \(r\ne0\) the signed large-\(k\) product \(B_i(t,k)\overline{B_i(s,k)}\) is \(O(k^{-2})\), making the radial kernel absolutely convergent and continuous as spatial radius approaches \(|r|\) from above. At strictly spacelike separations the two-point functions are real by commutativity and adjunction. Thus \(L\) is real symmetric. At the diagonal its continuous value is
\[
 L(t,t)=4\int_0^\infty k^2\sum_i w_i |V_i(t,k)|^2\,dk .
\]
For continuity across the diagonal use the next high-momentum coefficient of the signed mode product. Its order-\(k^{-2}\) coefficient is \(-\sum_i w_i(\int_s^t U_i)^2/8\), since the separate endpoint frequency corrections cancel. This coefficient is \(O(r^2)\). Integration against a factor bounded by \(\min(2k,2/|r|)\) yields a contribution \(O(r^2(1+|\log|r||))\) near zero lag. The order-\(k^{-3}\) remainder is absolutely dominated by \(C k^{-2}\) in the integral with that factor. This also justifies the kernel representation after both time integrations.

As an exact check take constant strictly positive potentials \(U_i\) with \(\sum w_i=\sum w_iU_i=0\), and plane modes \(e^{-i\sqrt{k^2+U_i}t}/\sqrt{2\sqrt{k^2+U_i}}\). The signed two-point function is Lorentz invariant. At spacelike separation it depends only on the invariant length, so its continuous null value equals the diagonal limit taken from equal-time spacelike separation. The signed radial integrals for that equal-time limit are absolutely dominated near zero radius by the cancellation of the first two inverse-momentum terms. Thus \(L\) is the constant
\[
 L_0=\sum_i w_i U_i\log\sqrt{U_i}.
\]
Indeed the diagonal primitive at cutoff \(K\) is \(K\sqrt{K^2+U_i}-U_i\log(K+\sqrt{K^2+U_i})+U_i\log\sqrt{U_i}\). The first two moments cancel its power, constant and logarithmic divergences. The limiting tested form is \((\epsilon\hbar^2/(8\pi^2))L_0|\int Hf|^2\), since the compactly supported derivative integrates to zero. For physical flat space \(H=0\) it vanishes, in agreement with a bounded flat multiplier and division by \(p\). On the coupled curved branch \(L\) and the compression by \(f'+Hf\) both enter the sign problem.

In flat space a test \(G\), possibly depending on \(p\), supported in a time interval of length \(L_J\) satisfies
\[
 \int_{|\omega-p|\le M/p}|\widehat G(\omega)|^2\frac{d\omega}{2\pi}
 \le \frac{M L_J}{\pi p}\|G\|_2^2.
\]
Cauchy–Schwarz bounds its Fourier transform by \(\sqrt{L_J}\|G\|_2\). The boosted flat threshold interval has width \(O(p^{-1})\), so its contribution vanishes for fixed supported test norm. For the fixed modulated envelope above, the flat multiplier tends instead to its positive plateau on positive detunings and to zero on negative detunings, by dominated convergence. These flat comparisons also follow directly from the invariant multiplier. [Flat operator](../corrected-trace-spatial-band/README.md#comparison-with-flat-space)

## Replay

The companion checks the angular-to-pair Jacobian and the signed constant-potential diagonal. It also verifies directly the fixed-duration bound on the spectral weight in an \(O(p^{-1})\) detuning band for a compact time input. The variable-geometry limit is established by the estimates above.
