# The connected second Dyson phase of a marked radiation phonon

In the fixed marked scalar curvature chart, subtracting the vacuum survival coefficient leaves a divergent one-phonon relative phase. For a fixed nonzero incoming momentum and any nonzero compact smooth time window at positive volume, the leading imaginary term is positive and grows as \(R^{10}\) under the sharp triple momentum cutoff. [Research issue #2215](https://github.com/the-omega-institute/trureturing-experiments/issues/2215) · [Vacuum phase calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2217)

## The two intermediate sectors

Use the pure marked ADM radiation barotrope with fixed material density, homogeneous log-volume clock, and the fixed linear scalar curvature chart on the flat three-torus. Write \(t=\eta-\eta_{\rm B}>0\), \(a=a_{\rm rad}t\), \(H=1/t\), \(c=1/\sqrt3\), \(L=(3Mca_{\rm rad})^{-1}\), and \({\cal V}=(2\pi)^3\). Put
\[
 P_*=\frac{M^2a_{\rm rad}^2 L^3}{4c^{7/2}\sqrt{2{\cal V}}},\qquad M=M_P.
\]
Use a real nonzero \(f\in C_c^\infty((0,\infty))\) to multiply the interaction. The Wick cubic retains triples with every radius at most \(R\).

For a fixed \(k\ne0\), let \(K=|k|\) and \(d_R(k)\) be the second Dyson coefficient in the scalar state \(|k\rangle\). The cubic sends this input to the two- and four-particle sectors. The two-particle channel splits \(k\) into \(p,q\) with \(p+q=k\). In the four-particle channel the cubic creates a vacuum triple with total momentum zero and leaves the input phonon as spectator. If that triple creates \(m_k\) phonons of mode \(k\), the four-particle matrix amplitude is exactly \(\sqrt{m_k+1}\) times the vacuum amplitude. Its free mismatch is the sum energy of the created triple. The map from the created occupation to the four-particle occupation is injective because one can remove the fixed spectator.

Subtracting the vacuum coefficient \(d_R(\Omega)\) leaves the two-particle split plus the stimulated contribution from the four-particle channel. The latter has weight \(m_k\) times the squared vacuum coefficient, so only vacuum triples containing \(k\) remain. Their two other momenta obey \(p+q=-k\). If an occupation with multiplicities \(m_v\) has vacuum coefficient given by the full labeled coefficient divided by \(\sqrt{\prod_v m_v!}\), then \(m_k/\prod_v m_v!=1/\prod_v(m_v-\delta_{v,k})!\). Both connected channels can therefore be written as one half of the ordered high-pair sum with the full labeled amplitude, including exact repeated-mode factors. The real part of the relative coefficient is minus one half the sum of the two squared smoothed first-order norms, with the stimulation weight in the second channel. Those norms are finite by smooth time decay for fixed \(k\).

## One fixed leg and two high legs

Set \(\rho=|p|\), \(n=p/\rho\), and \(\chi=(\widehat k\cdot n)^2\), with \(q=\pm k-p\). The signed spatial vectors always close. For the unphased split symbol use the soft creator at signed momentum \(-k\) and the two hard annihilators. The transition from the actual incoming ket uses its conjugate. For the stimulated symbol use the soft creator \(k\) and two hard creators. The soft temporal multiplier is \(icK\) in both conventions. Write
\[
 u_s=icK-2H,\qquad
 A_\chi=\frac{K^2(1-\chi)}{4H^2},\qquad B_\chi=\frac{3\chi-1}{2}.
\]
The hard shape amplitudes have a common leading value \(u_h=\epsilon ic\rho+O_K(1)\), with \(\epsilon=-1\) for the split symbol and \(+1\) for stimulation. These are the scalar shape amplitudes in the normalization \(\xi=L\chi_{\rm can}\) with a unit \(\xi\) amplitude on each leg. The algebra is evaluated in the complete nonplanar constraint row. [Nonplanar trace and momentum row](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

The leading fixed-soft term comes from the second trace response when a hard leg is outside its quadratic source. To see the contributions, use \(d=A/h\), \(A=M^2a/2\), \(V=a^3\), \(Z=3M^2 a^2H\) and \(s=4M^2 aH^2\) in the row. Let \(W_s=-Z(u_s+H)\), and write \(Q_v=3\widehat v\widehat v^T-I\) for the shape polarization on a leg \(v\). The scalar momentum is \((d|v|^2u_v+W_v)Q_v/6\). The half-polarized kinetic source in a soft-hard pair, after including the trace square, is
\[
 \frac{\rho^2u_h}{M^2V}
   \left[-\frac{d^2K^2}{2}(1-\chi)u_s
                     +\frac{d}{6}(3\chi-1)W_s\right]+O_K(\rho^2).
\]
Here \(\operatorname{tr}(Q_sQ_h)=3(3\chi-1)+O_K(\rho^{-1})\) and the highest \(d^2\) part of the trace square combines with it into the common angular factor \(1-\chi\). For the mixed Ricci source, freeze the slow shape when taking the two highest derivatives on the hard mode. The linearized hard metric coefficient in the inverse-metric contraction is \(S_h-\{S_s,S_h\}/2\), with \(\{X,Y\}=XY+YX\) and \(S_v=u_v Q_v\). The full mixed curvature coefficient at this order is \(a^{-2}\rho^2 n^T\{S_s,S_h\}n/2=2a^{-2}\rho^2 u_su_h(3\chi-1)\). Its half-polarized contribution to the trace source, with the Ricci factor \(-M^2V/2\), is \(-A\rho^2u_su_h(3\chi-1)\). The mixed quadratic pressure gives only \(O_K(\rho^2)\).

Using \(d^2/(AM^2V)=1/(2H^2)\) and \(dZ/(M^2V)=3A\), these terms give the half-polarized quadratic source
\[
 -A\rho^2 u_h\,[A_\chi u_s+B_\chi(3u_s+H)] + O_K(\rho^2).
\]
The integrated trace feedback couples it to the outer \(\Delta_x(W+Zu)\), with \(W+Zu=-ZH\xi\). Each of the two hard outer legs multiplies the displayed source by \((c^2/A)\,2ZH\rho^2/(9sa^2h)\) in the ordered bracket convention of the scalar calculation. Their sum gives the following \(\rho^5\) coefficient of that bracket:
\[
 -\frac{\epsilon i c^3}{3H}
       [A_\chi u_s+B_\chi(3u_s+H)] .
\]
When the outer trace leg is soft the two hard legs have angular defect \(O_K(\rho^{-2})\) in their squared sine. Their quadratic source is \(O_K(\rho^4)\), so this assignment does not contribute at degree five.

The polarized connection term with \(W=-Zu\) reduces to the common-area identity and is \(O_K(\rho^4)\) in the ordered bracket. The remainder \(W+Zu=-ZH\xi\) can give degree five only when the \(W\) leg is soft. Exchanging the hard legs reverses the leading signed dot product while keeping the other leading factors equal, so that degree-five coefficient cancels. The connection contribution with the lower scalar momentum \(W\) inserted, the direct cubic Ricci term, and the inverse-metric pressure term are \(O_K(\rho^4)\). All estimates hold uniformly in \(n\) and for time derivatives on compact positive intervals. In particular the hard radii and unit directions have uniform expansions in \(\rho^{-1}\) when \(\rho>2K\).

In oscillator units the full distinct-mode amplitude is \(2P_*t^2/\sqrt{K P Q}\) times this ordered bracket, with one conjugation for the split as described above. Thus both channels have an amplitude of order \(\rho^4\), with equal squared leading magnitude
\[
 |G_k(t,n)|^2
 = \frac{4P_*^2 c^6 t^6}{9K}
      \big[(cK)^2(A_\chi+3B_\chi)^2+H^2(2A_\chi+5B_\chi)^2\big].
\]
For \(n=\widehat k\), this agrees with the planar split symbol, which has bracket coefficient \(-K/(9H)-5ic/9\) before taking the split conjugate. [Planar unequal-energy coefficient](https://github.com/the-omega-institute/trureturing-experiments/pull/2192)

## Relative time-ordered limit

At fixed \(k\) the high-pair mismatch is \(2c\rho+O_K(1)\) in both channels. In the split it is \(c(P+Q-K)\). In the stimulated channel it is \(c(P+Q+K)\). All exactly resonant split pairs are among finitely many momenta at fixed \(k\). In the retarded second-order integral, the equal-time boundary gives \(+i\int f^2 |A|^2/\Omega\), where \(\Omega\) is the mismatch in that channel. Two integrations by parts bound the error by \(O_K(\rho^6)\) per pair. The leading contribution per pair is \(i\rho^7(2c)^{-1}\int f^2|G_k|^2\). The cutoffs \(|p|,|\pm k-p|\le R\) remove at most a fixed-width shell from \(|p|\le R\), so the error in replacing them by the ball is \(O_K(R^9)\). The ball Riemann sum has the same error because the scaled integrand is Lipschitz, including at the origin after extension by zero. The radial integral is \(\int_0^1 r^9dr=1/10\) and each channel has the pair factor \(1/2\).

On the sphere \(\chi=\cos^2\theta\) has moments \(\int\chi^j d\sigma/(4\pi)=1/(2j+1)\). Applying these moments to the squared angular polynomial, and adding both high-pair channels, gives
\[
 \begin{split}
 \operatorname{Im}\big(d_R(k)-d_R(\Omega)\big)
 &= R^{10}\,\frac{4\pi P_*^2 c^5}{45}
   \int_0^\infty f(t)^2
   \left[\frac{K^5t^{10}}{90}+\frac{K^3t^8}{15}
          -\frac{Kt^6}{15}+\frac{5t^4}{K}\right]dt
   +O_K(R^9).
 \end{split}
\]
The coefficient is positive for every nonzero window and nonzero \(k\), as can also be seen from the nonvanishing angular integral near the planar direction. A common scalar phase multiplies the vacuum and one-phonon survival amplitudes equally, so their order-two relative phase still has this divergence. The calculation concerns two diagonal matrix elements of the fixed-chart cubic truncation. Operator counterterms on multiple particle sectors and nonlinear cutoff removal remain open.

## Replay

    python3 -B ch39-marked-radiation-connected-dyson.py

The replay uses NumPy, SciPy and mpmath and the adjacent pinned nonplanar tensor script. It compares full tensor extraction with the two leading angular amplitudes at six configurations. The largest relative difference in the leading extrapolation is \(4.8\times10^{-16}\). At \(R=192\), the two cutoff sums of the leading symbol give \(0.966234436\) and \(0.956000295\) of their respective continuum limits.
