# Continuous Dirac thermal reversal for two equal-action thirteen-grid lifts

The minimally coupled continuum fermion gives different thermal contributions on the two archived stationary lifts. With the same positive temperature and Kaluza–Klein scale in both sectors, the negative-index lift has the lower zero-temperature-subtracted one-loop fermion free energy for \(0<T/M_{\rm KK}\le 8\). The positive-index lift has the lower contribution for \(T/M_{\rm KK}\ge100\). At zero temperature the original common filtered action and the fermion determinant leave the relative vacuum energy undetermined. The unweighted quadratic and a quartic curvature invariant differ, and a single common finite coefficient can change the relative energy. The thirteen-grid link matrices coincide exactly. These statements combine an analytic derivation with an outward interval certificate for the heat-trace signs. [Fixed mass-gap result][gap] · [Integer witnesses and stationary action][pair]

## Fixed geometry and original matter

Use the oriented period-one \(T^4\), \(G_0=I_4-J_4/5\), and curvature \(-2\pi i g\) on each line. The base forms are \(u=e^{12}\), \(v=e^{13}-e^{14}+e^{23}-e^{24}+3e^{34}\), \(w=-u-v\). The replacement \(g=(a+b\sqrt5\,\star_{G_0})f\) is applied to the five forms \((u,v,w,u,-u)\). In the ordered coordinates \(12,13,14,23,24,34\), the three listed line types are

| Sector | \((a,b)\) | Image of \(u\) | Image of \(v\) | Image of \(w\) |
| --- | --- | --- | --- | --- |
| \(A\) | \((6423,-14534)\) | \((6423,-14534,14534,-14534,14534,-43602)\) | \((-72670,6423,-6423,6423,-6423,19269)\) | \((66247,8111,-8111,8111,-8111,24333)\) |
| \(B\) | \((-5069,14534)\) | \((-5069,14534,-14534,14534,-14534,43602)\) | \((72670,-5069,5069,-5069,5069,-15207)\) | \((-67601,-9465,9465,-9465,9465,-28395)\) |

The three listed types sum to zero in each sector. The other two are a second copy of the \(u\) curvature and its negative. Keep the old nineteen-site clock at any common height, in particular the certified actual positive zero numbered \(2{,}852{,}211{,}511\). Set \(\theta_d=\arccos(1-d/1734)\) and \((x,y)=\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\bmod\mathbb Z^2\). In the triangular gauge the five flat one-forms are
\[
 (\eta_u,\eta_v,-\eta_u-\eta_v,\eta_u+\kappa,-\eta_u-\kappa),\qquad
 \eta_u=xe^3+ye^4,\quad
 \eta_v=x(e^1-3e^3)+ye^3,\quad
 \kappa=e^3/6+e^4/3 .
\]
Each sector uses the same spin structure and original flat SM characters, including the character \((x-y)(e^3-e^4)\) multiplied by \(6Y\) in the source representation. Every magnetic block in the two lifts is full rank. The flat characters therefore leave the spectrum and kernel counts in this comparison unchanged. Dualizing the flavor line reverses both signed magnetic fields, preserving its absolute frequencies and Pfaffian. [Clock and base twists][twist] · [Actual zero and nineteen-site input][zero] · [Rank-five matter and common scale][extension]

The common classical Haar-normalized, filtered curvature energy is \(1{,}320{,}479{,}594{,}970\), with the line weights \((66,26,17,66,66)\). Both backgrounds have zero first variation and internal classical stress for that action. The fermion uses the minimal covariant derivative with the same metric, including the spin term from its square. The Wilson gauge weights consequently enter only the classical energy in this comparison. [Stationarity and filter][pair] · [Fermion mass convention][gap]

## Complete heat trace

Write \(p=\operatorname{Pf}(g)\), \(Q=|g|^2_{G_0}\), and \(b_1\le b_2\) for the two positive orthonormal magnetic frequencies. Then \(b_1^2+b_2^2=Q\) and \(b_1b_2=\sqrt5|p|\). Put \(\lambda=m^2/M_{\rm KK}^2\) and \(t=sM_{\rm KK}^2\) for physical proper time \(s\). The archived oscillator formula gives \(\lambda=(b_1(n_1+e_1)+b_2(n_2+e_2))/\pi\) for \(n_j\ge0\) and \(e_j\in\{0,1\}\), with complex multiplicity \(|p|\) per tuple. In each oscillator the state multiplicity at level \(k=n+e\) is \(1\) at zero and \(2\) at positive \(k\). Coincident levels add their multiplicities. The ground state is all of one internal chirality, with sign given by \(p\). On each positive eigenspace, the Dirac operator divided by the square root of its squared eigenvalue is an isomorphism between the two chiralities. In particular the positive \(\lambda\) multiplicities per chirality also give the multiplicities of either signed nonzero eigenvalue of the unsquared operator. [Oscillators and mass normalization][gap]

For every \(t>0\), set \(x_j=e^{-tb_j/\pi}\). A line contributes
\[
 \begin{aligned}
 H_g(t)&=\operatorname{Tr}e^{-t\lambda}
 =|p|\frac{(1+x_1)(1+x_2)}{(1-x_1)(1-x_2)}
 = |p|\coth\!\left(\frac{tb_1}{2\pi}\right)\coth\!\left(\frac{tb_2}{2\pi}\right),\\
 K_g(t)&=\tfrac12\operatorname{Tr}_{\lambda>0}e^{-t\lambda}
 =|p|\frac{x_1+x_2}{(1-x_1)(1-x_2)},\qquad
 \operatorname{Tr}(\Gamma e^{-t\lambda})=p .
 \end{aligned}
\]
With \(H,K\) summed over the five lines, \(H=N+2K\) and \(H_\pm=(H\pm I)/2\), where \(N=\dim_{\mathbb C}\ker\mathcal K\) and \(I=\operatorname{ind}\mathcal K^+\). These formulas use one spectator gauge component.

| Sector | \(p_u,p_v,p_w\) | \(N_+\) | \(N_-\) | \(N\) | \(I\) |
| --- | --- | ---: | ---: | ---: | ---: |
| \(A\) | \((-280055646,-1400278230,1611988251)\) | \(1611988251\) | \(2240445168\) | \(3852433419\) | \(-628456917\) |
| \(B\) | \((-221018538,-1105092690,1919530395)\) | \(1919530395\) | \(1768148304\) | \(3687678699\) | \(151382091\) |

In the rest of the report \(\Delta\) denotes \(A-B\). The replay proves \(K_A<K_B\) throughout \(t>0\), extending the archived lower-bound window. It also proves a unique root \(t_*\in(0.000373,0.000374)\) of \(\Delta H\), with \(\Delta H<0\) below the root and \(\Delta H>0\) above it. For all \(t>0\), \(|\Delta H(t)|<2\cdot10^8\). This gives \(\Delta H_+(t)<0\) and \(\Delta H_-(t)>0\) at every positive heat time since \(\Delta I=-779839008\). [Outward interval replay](ch39-equal-action-dirac-thermal.py) · [Certificate](ch39-equal-action-dirac-thermal.json)

For the two unbounded ends of the heat-time range, Euler's product for \(\sinh z\) gives \(z\coth z=1+2z^2\sum_{n\ge1}(z^2+\pi^2n^2)^{-1}\). The first two bounds on the inverse yield
\[
 1+\frac{z^2}{3}-\frac{z^4}{45}\le z\coth z\le 1+\frac{z^2}{3}.
\]
The common leading term cancels from \(\Delta H\). Multiplying the bounds, using \(z\coth z\ge1\) for the lower product, bounds the remainder on each line after the constant term, in units \(t^2/(4\pi^2\sqrt5)\), between \(-(Q^2-10p^2)/45\) and \(5p^2/9\). The replay uses these rational estimates on \(0<t\le 0.000010\). For \(t\ge0.002\), each \(x_j\) in \(B\) is less than \(1/250\) by the archived \(2794\) lower bound on \(b_j/\pi\). Thus
\[
 \Delta H(t)>\Delta N-\frac{4N_B/250}{(1-1/250)^2}>10^8 .
\]
For \(t\ge0.006\) the archived pair-tail estimate gives \(K_A/K_B<47e^{-746t}<1\), with the last inequality certified by the positive Taylor terms of the exponential. The closed intervals between the analytic bounds use directed arithmetic and bisection. The code verifies the sign of \(\Delta H\) outside the crossing bracket and verifies its strictly positive derivative on the entire bracket. Together the checks also give \(\Delta H<-4\cdot 10^7\) on \(0<t\le0.000100\).

## Ultraviolet invariants of the vacuum determinant

Expanding the two coth factors gives, for one line,
\[
 H_g(t)=\frac{4\pi^2}{\sqrt5\,t^2}+\frac{Q}{3\sqrt5}
       +\frac{35p^2-Q^2}{180\pi^2\sqrt5}\,t^2+O(t^4).
\]
The quadratic invariant is unweighted. For the quartic term, \(35p^2-Q^2=7(b_1b_2)^2-Q^2\) since the curvature is constant and the volume is \(1/\sqrt5\). In local notation it equals \(7\langle g,\star g\rangle^2/4-|g|^4\). Summing over the five lines gives the corresponding flavor trace of quadratic products of curvature contractions, evaluated on the diagonal background.

| Sector | \(\sum Q\) | \(\sum(35p^2-Q^2)\) |
| --- | ---: | ---: |
| \(A\) | \(40491396858\) | \(-335994833335236285861\) |
| \(B\) | \(41018611962\) | \(-344731433536315744101\) |
| \(A-B\) | \(-527215104\) | \(8736600201079458240\) |

For the real, parity-even one-loop potential on flat external \(\mathbb R^4\), one internal zero vector supplies one four-dimensional Weyl mode. A positive pair supplies one Dirac mode. Thus per spectator component the zero-point integral has integrand \(-\sqrt{\mathbf p^2+m^2}\) for each internal eigenvector of \(\mathcal K^\dagger\mathcal K\), including the kernel. Applying the proper-time representation of the square root and integrating the external momentum gives the relative cutoff potential
\[
 \frac{\Delta V_0(\epsilon)}{M_{\rm KK}^4}
 =\frac{1}{16\pi^2}\int_\epsilon^\infty\frac{\Delta H(t)}{t^3}\,dt .
\]
Here \(\epsilon\) is dimensionless, the overall additive constant is common, and the comparison is per spectator component. The \(t^{-2}\) volume coefficient cancels, but the remainder contains \(c_0/(2\epsilon^2)+c_2\log(1/\epsilon)+O(1)\) inside the prefactor, with \(c_0=\Delta\sum Q/(3\sqrt5)\) and \(c_2=\Delta\sum(35p^2-Q^2)/(180\pi^2\sqrt5)\). There is no \(t^{-1}\) or \(t^1\) internal coefficient for these constant flat-metric fields. Both displayed coefficients are nonzero. The already specified Wilson-weighted term has zero difference and cannot subtract either. The same sign obstruction survives a fixed common spectator sum with positive weights. In particular a local unweighted \(\operatorname{tr}|g|^2\) term is allowed by the original gauge symmetry. Shifting its finite coefficient by a single common number \(c\) shifts the relative vacuum potential by a nonzero common factor times \(c\,\Delta\sum Q\). A common quartic counterterm is also needed in proper-time subtraction. Thus even prescriptions with shared coefficients can return either zero-temperature ordering. For the internal determinant alone, a common positive mass leaves the UV logarithm proportional to \(c_0\). Removing the kernel instead leaves the logarithm proportional to \(c_0-\Delta N\). An unmodified massless internal determinant vanishes in both sectors because both have exact zero modes. The physical four-dimensional per-volume integral above is infrared convergent. A chiral phase, if specified by a microscopic measure, lies outside the parity-even potential. [Original filtered action][pair]

## Counterterm-independent thermal difference

Fix the unbroken free-fermion comparator on \(\mathbb R^3\times S^1_{1/T}\) with antiperiodic time spinors, zero external gauge holonomy and chemical potentials, and the same \(M_{\rm KK}>0\) and internal backgrounds at \(T\) and \(0\). For each sector let \(f(\theta)=(F(T)-F(0))/M_{\rm KK}^4\) per spatial volume and one spectator component, with \(\theta=T/M_{\rm KK}\) and \(\beta=1/\theta\). Temperature-independent local counterterms on each static background have the same free energy density at the two temperatures and cancel in \(f\). For one internal eigenvector the Weyl weight is two thermal states, including the antiparticle. A Dirac pair has four. The original \(Q,u^c,d^c,L,e^c\) gauge dimensions \(6,3,3,2,1\) multiply the per-component formula by \(15\) in total. The optional single neutral representation of the source would multiply it by \(16\) instead, leaving all comparisons unchanged. Each representation has the same scalar flavor spectrum because its extra characters are flat and its flavor duality preserves the frequencies. The Dynkin-index factors from gauge-coupling running are not thermal state multiplicities. [Original matter content and Dirac pairing][extension] · [Original gauge threshold weights][threshold]

For dimensionless external momentum \(k\), including all \(\lambda\) with multiplicity gives
\[
 \begin{aligned}
 f(\theta)
 &= -2\theta\sum_\lambda \int_{\mathbb R^3}
     \log(1+e^{-\beta\sqrt{k^2+\lambda}})\,\frac{d^3k}{(2\pi)^3}\\
 &= -\frac{1}{8\pi^2}\int_0^\infty t^{-3}H(t)
          W\!\left(\frac{\beta^2}{4t}\right)dt,\qquad
 W(z)=\sum_{n\ge1}(-1)^{n+1}e^{-n^2z}.
 \end{aligned}
\]
The second line follows by expanding the logarithm, subordinating the square-root exponential, and integrating the Gaussian momentum factor. The factor \(n\beta\) from subordination cancels \(1/n\) from the logarithm. The interchange is absolutely integrable against the momentum and tower measures. For \(z\downarrow0\) the sum of absolute winding terms is \(O(z^{-1/2})\) by a Gaussian integral bound, while for \(z\to\infty\) it decays exponentially. Together with bounded \(H\) at large \(t\) and \(H=O(t^{-2})\) at small \(t\), this gives integrability at both ends. It also shows why the common zero-temperature subtraction does not require an ultraviolet regulator for this thermal quantity.

The alternating series gives \(0<e^{-z}-e^{-4z}<W(z)<e^{-z}\). Changing variables to \(z=\beta^2/(4t)\) yields
\[
  \frac{\Delta f(\theta)}{\theta^4}
   =-\frac2{\pi^2}\int_0^\infty zW(z)\,
             \Delta H\!\left(\frac{\beta^2}{4z}\right)dz .
\]
This strictly positive weighting of the heat trace inside the integral differs from a positive-mass-only proper-time threshold or a signed index. The common prefactor is negative.

For \(0<\theta\le8\) and \(1\le z\le3/2\), \(t\ge0.002\) and \(\Delta H>10^8\). Any negative part of the heat difference requires \(t<0.000374\), hence \(z>10\) on this temperature interval. Using \(e^2<8,\ e^4>50,\ e>2\), the positive portion contributes more than \(10^8(5/8)(1/8-1/50)\) inside the integral, while the negative portion has absolute value less than \(2\cdot10^8\cdot 11/2^{10}\). This proves \(\Delta f<0\).

For \(\theta\ge100\) and \(z\ge1/4\), \(t\le0.000100\), so \(\Delta H<-4\cdot10^7\). On \(1\le z\le2\) alone the negative portion has magnitude greater than \(4\cdot10^7(3/2)(1/8-1/50)\). The positive portion can contribute at most \(2\cdot10^8\int_0^{1/4} z\,dz\), a smaller number. This proves \(\Delta f>0\). These intervals are sufficient bounds with the same scale in both sectors. By dominated convergence, the low- and high-temperature limits of \(\Delta f/\theta^4\) are respectively
\[
 -\frac{7\pi^2}{360}\,\Delta N,\qquad
 -\frac{7\pi^2}{360}\,c_0 .
\]
Indeed the integrable kernel has moment \(\int zW(z)\,dz=\sum_{n\ge1}(-1)^{n+1}/n^4=7\pi^4/720\). Continuity gives at least one crossing with \(8<T/M_{\rm KK}<100\). The number of thermal crossings in that interval remains open.

## Thirteen-grid comparison and scope

The integer lifts agree line by line modulo \(338=2\cdot13^2\). In the same marked endpoint frames the straight-link phase increment on the sampled route from \(p/13\) to \(q/13+n\) with displacement \(r/13\) is
\[
 \sum_{i<j}\Delta g_{ij}
  \frac{(2p_i+r_i)r_j-26n_iq_j}{338}\in\mathbb Z.
\]
The holonomy, seam transitions and common flat phases give identical sampled link matrices in both sectors. Consequently a determinant with the specified thirteen-grid kernel is identical, at zero or positive temperature, for common external and regulator inputs. The finite overlap instance has common index \(+3\), even over its archived signed Wilson shift interval. The continuous comparator uses the covariant derivative throughout the internal torus, including curvature between sampled vertices. The original nineteen-site matrices at the fixed actual zero also receive the same shell, clock and discrete inputs. [Link congruence][pair] · [Finite reference and continuous spectrum][gap] · [Original shell projector][zero]

This gives Q2 a precise distinction between a finite regulated index and continuum sector information. The free thermal correction supplies a conditional weighting of the two fixed continuous sectors. The physical vacuum still requires a regulator and matching from the microscopic partition function, including the finite local terms, allowed bundles and sector weights. Those data would also need to control gauge and gravitational fluctuations. For Q1 the result determines two UV differences in this comparator and supplies no lattice matching or Higgs potential. For Q3 the common finite links still give the same local readouts here and no derivation of Yukawa data or the proton operator. For Q4 the calculation freezes the geometry and gives no Lorentzian graviton, Newton normalization or cosmological constant. The four-question score stays \(0/4\). [Original four questions][four]

## Replay

Use Python 3 with assertions enabled in the directory extracted from the public replay package. The code checks the pinned witness and gap source digests, reuses the exact rational gap replay, computes the heat invariants with integers, and brackets the surds and exponentials with 42-digit directed Decimal intervals. It verifies closed interval covers, endpoint signs and a derivative bound. The UV expansion and thermal integration arguments are analytic within the stated model. [Replay program](ch39-equal-action-dirac-thermal.py) · [Certificate](ch39-equal-action-dirac-thermal.json) · [Download package](../ch39-omega-math-replay.zip)

~~~sh
python3 -B ch39-equal-action-dirac-thermal.py > recomputed.json
cmp ch39-equal-action-dirac-thermal.json recomputed.json
~~~

[gap]: https://github.com/the-omega-institute/trureturing-experiments/blob/3c35a9a027b34b2b467104ca9e9f78796a0eb8e7/experiments/ch39-omega-research/replay/ch39-equal-action-fermion-gap.md
[pair]: https://github.com/the-omega-institute/trureturing-experiments/blob/72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4/experiments/ch39-omega-research/replay/ch39-equal-action-opposite-indices.md
[twist]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md
[zero]: https://github.com/the-omega-institute/trureturing-experiments/blob/3c35a9a027b34b2b467104ca9e9f78796a0eb8e7/experiments/ch39-omega-research/replay/ch39-native-rational-light-projector.md
[extension]: https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md
[threshold]: https://github.com/the-omega-institute/trureturing-experiments/blob/8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b/experiments/ch39-omega-research/replay/ch39-global-finite-energy-dirac-threshold-window.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
