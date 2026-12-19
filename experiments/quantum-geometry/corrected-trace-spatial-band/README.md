# Late trace positivity at bounded external momentum

Fix a cubic-corrected massive list on its smooth coupled expanding radiation branch. For each finite physical momentum bound \(P_*\), there is \(\gamma>0\) such that at sufficiently late conformal time \(T\) the full centered trace covariance is strictly positive on nonzero real tests whose proper-time support lies in a window starting at \(T\) of duration at most \(\gamma\log(T/T_{\rm ref})\), and whose comoving spatial Fourier support lies in \(|p|\le a(T)P_*\). The tests may be smooth and Schwartz in space with this Fourier support. We use the physical momentum evaluated at the start of each window. The lower bound is uniform in the allowed momentum band. [Cubic correction](../curved-trace-cubic-correction/README.md) · [Homogeneous growing windows](../corrected-trace-log-window/README.md)

## Pair row at external momentum

Set \(A_T=a(T)\), \(\tau=A_T(t-T)\), \(b(\tau)=a(t)/A_T\), \(P=p/A_T\), \(H=b'/b\), \(X=b''/b\), and \(U=m^2b^2+\alpha X\), with \(\alpha=6\xi-1\). Primes in these variables denote scaled time derivatives. For each fixed external mode write the internal momenta as \(\rho n\pm P/2\) with \(n\in S^2\) and radii \(q_\pm=|\rho n\pm P/2|\), so the two physical pair momenta with total \(P\) can be taken to be \(P/2+\rho n\) and \(P/2-\rho n\). For the scaled modes \(V(\tau,q)=A_T^{1/2}v(t,A_Tq)\), put \(F=V(\tau,q_+)V(\tau,q_-)\). The trace pair row, up to its common sign, is
\[
 D=m^2b^2F+\frac{\alpha}2\left[F''-(2HF)'+|P|^2 F\right].
\]
The plus sign on \(|P|^2\) follows by applying the spatial Laplacian in the Lorentzian trace identity and removing the overall minus. Relative to the conformal-time row this scaled row has one factor \(A_T^{-1}\). With \(G_P(\tau)\) the spatial Fourier coefficient of \(g=a^{-4}h\), the time integral in the pair amplitude is unchanged by the scaling. The original internal radial measure contributes \(A_T^3\). Thus a common normalization by \(A_T^{-3}\) acts separately at each comoving momentum.

For a high-order outgoing trial write \(F=d e^{-i\theta}\), \(d=(2\sqrt{W_+W_-})^{-1}\), \(S=\theta'=W_++W_-\). For \(s=n\cdot P\), define \(L=(|P|^2-s^2)/4\) and \(L_0=(|P|^2-2s^2)/4\). Uniformly for bounded \(P\), the centered large-\(\rho\) expansion is
\[
 S=2\rho+(U+L)/\rho+O(\rho^{-3}),\qquad
 d=(2\rho)^{-1}\left[1-(U+L_0)/(2\rho^2)+O(\rho^{-4})\right].
\]
Indeed each \(W_\pm=\sqrt{q_\pm^2+U}+O(\rho^{-3})\). The odd powers of \(s\) cancel in the sum and product. All estimates hold with the needed time derivatives and radial symbol estimates. Applying the trace row to this product gives
\[
 \begin{split}
 e^{i\theta}D
 &=m^2b^2d+\frac\alpha2
  \left[d''-2Hd'-2H'd+(|P|^2-S^2)d-i(2Sd'+S'd-2HSd)\right]\\
 &=-\alpha\rho+i\alpha H
   +\frac{m^2b^2-\alpha(H'+U)+\alpha |P|^2/4}{2\rho}
   +\frac{i\alpha(U'/4+Hs^2/8)}{\rho^2}+O(\rho^{-3}).
 \end{split}
 \tag{1}
\]
In particular the imaginary second inverse-power coefficient contains \(U'/4\), from \(2Sd'+S'd\), and the angular term from \(Sd\).

## Cancellation in the radial kernel

Form the pair kernel at midpoint \(\tau\) and lag \(r\), and use positive averaged frequency \(\omega=\int_{-1/2}^{1/2} S(\tau+ur,\rho)\,du\). On a common large-\(\rho\) region at bounded \(P\), \(\partial_\rho\omega=2+O(\rho^{-2})\) and
\[
 \rho=\frac{\omega}{2}-\frac{\overline U+L}{\omega}+O(\omega^{-3}).
\]
The bar denotes the midpoint average in the frequency. Use one common high-frequency cutoff in \(\omega\). Before this change of variable the product of the demodulated rows and the radial factor \(\rho^2\) starts at order four. By (1), the coefficients at degrees four and three are proportional to \(\alpha^2\). Degrees two and one are linear combinations of \(\alpha^2\), \(\alpha m^2\), \(\alpha^2 U\), and \(\alpha^2 U'\), evaluated at the two endpoints. The change of variable and its Jacobian mix orders four and three into two and one through a coefficient linear in \(\overline U+L\). These extra terms also have factors \(\alpha^2\) or \(\alpha^2\overline U\). The prescribed correction gives
\[
 \sum_i c_i\alpha_i^2=\sum_i c_i\alpha_i m_i^2
 =\sum_i c_i\alpha_i^2m_i^2=\sum_i c_i\alpha_i^3=0.
\]
Thus every positive degree of the kernel amplitude cancels before angular integration, also at nonzero \(P\). In particular the signed trial kernel has order zero and a complete inverse-frequency expansion to the needed finite order. This computation is on the center-time pair kernel, with the phase already common across species by the averaged-frequency coordinate.

Use the real symmetrized kernel in time for complex spatial Fourier fibers. The raw pair kernel depends on \(P\) only through rotation-invariant pair integrals and is the same at \(P\) and \(-P\). For real spacetime tests \(\widehat g(-p,t)=\overline{\widehat g(p,t)}\). Averaging the two contributions to the quadratic form replaces the raw kernel by its real symmetric part, which acts on both real and imaginary parts of the fiber. Equivalently use the two reflected branches in temporal frequency. With \(|P|\le P_*\), the norm estimates apply to this complexification of the real operator, uniformly in \(P\).

## Comparison with flat space

Work on \(J=[0,\ell]\) in stretched time with a unit collar. As in the homogeneous comparison, for \(\ell\le c\log(T/T_{\rm ref})\) all needed scaled trial symbol differences from flat space are \(O(D_T)\) with \(D_T=(1+\ell)T^{-2}\). For bounded \(\rho\), the exact mode comparison holds uniformly in angle and \(|P|\le P_*\), including where one internal radius vanishes, by the positive individual masses. The trial kernel difference in this region is \(O(D_T(1+|r|))\), including its accumulated pair phase. Its operator norm is at most \(C D_T(1+\ell)^2\).

On the high-momentum region the centered radii are comparable to \(\rho\). The exact first-jet outgoing error, with the second derivative obtained from the oscillator, bounds the trace row error by \(C T^{-14}\langle\rho\rangle^{-6}\). The trace row itself is of order one, so the radial kernel error is integrable in \(\rho\) and gives \(C\ell T^{-14}\) in operator norm. For the signed trial kernel, the common large-frequency cutoff and inverse map give differences of order zero with seminorm \(O(D_T)\). To see this, use the smooth inverse with \(\partial_\rho\omega\ge1\), the uniform trial expansions and (1) through the first vanishing orders, then expand one further coefficient of degree zero. The lower-frequency cutoff changes are on bounded momentum and obey the previous estimates. On a fixed small lag neighborhood, evaluate the degree-zero amplitude at lag zero and transfer the first power of the lag in its remainder to a frequency derivative. The degree-zero diagonal yields a multiplication coefficient whose difference is \(O(D_T)\), up to a smooth cutoff term. The resulting order-\(-1\) remainder is Hilbert–Schmidt of size \(O(D_T\sqrt{1+\ell})\) by Fourier transform in lag, as in the homogeneous calculation. Away from zero lag, frequency integration by parts bounds the kernel by \(C D_T |r|^{-2}\), giving an \(O(D_T)\) Schur bound. These estimates are valid after angular integration on \(S^2\), with all constants uniform over the bounded \(P\) ball. They give
\[
 \sup_{|P|\le P_*}\|C_{T,P}-C_{{\rm flat},P}\|
 \le C_{P_*}(1+\ell)^3T^{-2}.
 \tag{2}
\]

The flat multiplier on the full temporal frequency axis is
\[
 p_{{\rm flat},P}(\omega)=\frac{\epsilon\hbar^2}{128\pi}U_{\rm flat}(\omega^2-|P|^2).
\]
Here \(U_{\rm flat}\) is the signed flat scalar-cut numerator extended by zero below threshold and at spacelike invariants. To check the formula at \(P\ne0\), the flat on-shell vertex is \(m^2-\alpha(\omega^2-|P|^2)/2\). The two-body measure \(d^3q/(4E_+E_-)\,\delta(\omega-E_+-E_-)\) is the spatial reduction of invariant on-shell phase space with fixed total four-momentum. For timelike total momentum use the rest frame, where the radial measure gives the factor \(\sqrt{1-4m^2/(\omega^2-|P|^2)}\), with the overall normalization fixed by the homogeneous measure. The reflected temporal branch has the same scalar invariant. Thus the multiplier is nonnegative and bounded below by some \(p_*>0\) on \(|\omega|\ge B\), with \(B\) chosen independent of \(|P|\le P_*\). The bound follows from the positive flat high-energy limit and the bounded spatial momentum band.

Nazarov's time-frequency inequality supplies the uniform bound \(c_0e^{-C_B\ell}\|G_P\|_2^2\) for each flat compression of the symmetrized kernel, including complex inputs. Comparing with (2) gives at least half that bound for the exact covariance if \(\ell\le\gamma\log(T/T_{\rm ref})\), \(C_B\gamma<2\), and \(T\) is sufficiently large. The branch is expanding, so the stretched duration from \(T\) is at most the proper duration. Integrating the fiber lower bounds by spatial Plancherel gives the stated result for tests of bounded spatial Fourier support. No assumption on factorization of the time and spatial tests is needed. Positivity at unbounded physical spatial momentum and on arbitrary late time supports remains open. [Nazarov's time-frequency estimate](https://www.mathnet.ru/eng/aa397)

## Replay

The companion checks the centered pair expansion, including its angular imaginary term, for an independently evaluated trial frequency and three fixed nonzero external momenta. It verifies the required signed moments using rational arithmetic. The exact positive bound uses the estimates above.

The prescribed flat matching fiber has a finite carrier threshold for
a two-polarization correction on a bounded Dirichlet energy class.
[Flat model and exact endpoint fixture](../flat-scalar-matching-fiber/README.md)
