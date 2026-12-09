# The three-dimensional scalar graph of smooth marked radiation transfer

For every nonzero real compact smooth time window at positive volume, the squared one-to-two output of the first-order three-scalar transfer grows as \(|k|^{11}\). The limit coefficient is uniform in the incoming lattice direction. The closed one-particle domain of this first-order scalar map is the \(11/2\) power domain of the free energy. [Research issue #2198](https://github.com/the-omega-institute/trureturing-experiments/issues/2198) · [Nonplanar scalar cubic](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

## The two leading angular terms

Use the marked pure ADM radiation barotrope at fixed material density, with homogeneous log-volume clock and the fixed linear scalar curvature chart. The logarithmic shape and its exact canonical momentum are the variables of the cubic constraint expansion. Restrict the cubic to three scalar slots. Write \(t=\eta-\eta_{\rm B}>0\), \(a=a_{\rm rad}t\), \(H={\cal H}=1/t\), \(c=1/\sqrt3\), \(L=(3Mca_{\rm rad})^{-1}\), and let \({\cal V}=(2\pi)^3\). Put
\[
 P_*=\frac{M^2a_{\rm rad}^2 L^3}{4c^{7/2}\sqrt{2{\cal V}}}.
\]
For incoming \(k\) and daughter pair \(p,q=k-p\), let \(K=|k|,\ P=|p|,\ Q=|q|\), \(\delta=P+Q-K\), and \(\Delta=c\delta\). All wave vectors are nonzero. Let \(r=(K,P,Q)\), \(\lambda=ic(K,-P,-Q)\), and \(u_j=\lambda_j-2H\) for the three signed labels. The oscillator-normalized ordered vertex is \(A=P_*t^2 B/\sqrt{KPQ}\), with \(B\) the ordered bracket of the trace-row calculation.

Let \(C=|k\times p|^2\), \(U=u_1u_2u_3\), \(S=\sum_a r_a^2 u_bu_c\), where \(b,c\) are the remaining labels. The homogeneous geometric momentum term and the leading kinetic term in the second trace correction give the exact decomposition
\[
 B=-\frac{C}{24H^2}U-\frac{C}{72H^3}S+B_{\rm rem}.
\]
The first term comes from the ordered connection sum with angular overlap \(1-3\sin^2(\theta_{bc})/2\). That sum is \(C/4\). The second term comes from the quadratic trace source \(-d^2 C u_bu_c/2\) and the combined trace feedback proportional to \(\Delta_x(W+Zu)\), where \(\Delta_x\) denotes the spatial Laplacian. The contraction with the divergence of the skew commutator vanishes against the longitudinal scalar leg. These are algebraic identities on the three signed vectors. [Derivation of the connection and trace terms](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

For the remainder, each monomial has total momentum degree at most six and at least one length factor per leg in an absolute bound. Here is the grouping that supplies this bound. The cubic Ricci term differentiates two times and has three shape fields \(u_j=O(r_j)\). The quadratic pressure contraction has two first derivatives and three factors from \(W_j=O(r_j)\) or \(u_j=O(r_j)\). In the connection term \(p_b=d r_b^2u_b+W_b\), the \(W_b\) part has one derivative on each of the other two legs. In the remaining \(d r_b^2 u_b\) part, replacing the gradient of \(W_a\) by that of \(-Zu_a\) gives the first displayed angular term. Their difference has one derivative on \(-ZH\xi_a\) with a unit Fourier amplitude \(\xi_a\), two extra derivatives on the \(b\) leg, and one derivative on the \(c\) leg. Its degree is at most six with each leg carrying at least one length. Finally the trace feedback has \(r_a^2\xi_a\) times a quadratic source. After removing the displayed highest kinetic term, the source has at most two derivatives on two fields bounded by their respective lengths. This accounts for the lower kinetic terms, the quadratic Ricci term, and the pressure term. Unit-vector contractions are uniformly bounded. On compact positive-time intervals this proves, also after any fixed number of time derivatives,
\[
 |B_{\rm rem}|\le C_0\,KPQ(K+\delta)^3 .
\]

Write \(e_1,e_2,e_3\) for the elementary symmetric functions of the temporal multipliers \(\lambda_j\) in the next identity. Then \(e_1=-ic\delta\), and \(r_j^2=-\lambda_j^2/c^2\) gives
\[
 S=\frac{i\delta}{c}e_3+\frac{2H}{c^2}(e_1e_2-3e_3)
       +4H^2\sum_a r_a^2 .
\]
This identity keeps the detuning term that is smaller for fixed transverse momentum. It also yields \(|S|\le C_1\,KPQ(1+\delta)\) with the same bounds for time derivatives. Each pair of lengths is bounded by \(KPQ\) because the third length is at least one. The squared lengths are bounded by a constant times \(KPQ\) because the middle length is at least half the largest by the triangle inequalities.

## The transverse scaling limit

Set \(l=p\cdot k/K\), \(p_\perp=p-lk/K\), \(x=l/K\), and \(y=p_\perp/\sqrt K\) in an orthogonal transverse frame. For \(x\) in a compact subinterval of \((0,1)\) and \(y\) in a compact set, the expansions of \(P,Q\) give
\[
  \delta\longrightarrow \frac{|y|^2}{2x(1-x)},\qquad
  \frac{C}{K^3}=|y|^2,\qquad
  \frac{e_3}{K^3}\longrightarrow -ic^3 x(1-x).
\]
These limits are uniform on such compact sets and in the direction of \(k\). The scalar tensor contractions on a single triad are invariant under a common spatial rotation. The argument uses this invariance of the algebraic expression with real vector inputs, while the actual momentum sum stays on the original lattice.

Denote the limiting detuning in frequency units by \(s=c|y|^2/[2x(1-x)]\). The \(K^{-6}\) bracket limit is
\[
  -ic^3 x(1-x)|y|^2
       \left[\frac{5}{24H^2}-\frac{i s}{72c^2H^3}\right] .
\]
This follows by combining both leading angular terms and the \(-3e_3\) and \(i\delta e_3/c\) contributions to \(S\). The remainder divided by \(K^6\) tends to zero, and \(KPQ/K^3\to x(1-x)\).

Take \(f\in C_c^\infty((0,\infty);\mathbb R)\), and use the Fourier convention \(\widehat g(s)=\int g(t)e^{ist}dt\). For distinct daughters write the amplitude with both orderings as \(m(k,p)=-2i\int f(t)e^{i\Delta t}\overline{A(t)}dt\). The same definition can be used as an auxiliary entry for repeated daughters. The limit gives
\[
 K^{-9/2}m(k,p)
  \longrightarrow \frac{P_*c}{36}\sqrt{x(1-x)}\,|y|^2\,\widehat g(s),
 \qquad
 g(t)=5t^4f(t)-(t^5f(t))'=-t^5f'(t).
\]
The \(s\)-dependent bracket part contributes \(is\,\widehat{t^5 f}(s)\), so integration by parts supplies the derivative with its sign. There is a nonzero contribution for every nontrivial window, regardless of its time moments.

## Uniform lattice sum

The projection inequalities are
\[
 \delta\ge 2\operatorname{dist}(l,[0,K]),\qquad
 |p_\perp|^2\le\delta(2K+\delta)/4 .
\]
They give \(C\le K^2\delta(2K+\delta)/4\) and \(|y|\le C_2(1+\delta)\). Along with \(|U|\le C_3\,KPQ\) and the bounds above, these imply that \(|A|\) and its time derivatives on the window support are bounded by \(C_j K^{9/2}(1+\delta)^M\) for some fixed power \(M\). Integrating against the smooth compact test gives an arbitrarily high inverse power of \(1+\delta\). Uniformly in \(k\ne0\), for any desired \(J>2\),
\[
 K^{-11}|m(k,p)|^2\le
 C_J K^{-2}
 (1+\operatorname{dist}(l,[0,K]))^{-J}(1+|y|)^{-J}.
\]
At \(\Delta=0\) the same upper bound follows directly from the compact integral.

The transformed unit lattice cubes tile \((x,y)\) with volume \(K^{-2}\). Their longitudinal widths are at most \(\sqrt3/K\) and their transverse diameters at most \(\sqrt3/\sqrt K\), independently of the orthogonal frame. The weights in the bound are comparable throughout each cell because the changes in \(l\) and in \(y\) are bounded. Integrating the cellwise estimate over the exterior \(x\notin[0,1]\) gives \(O(K^{-1})\). The two endpoint layers of width \(\varepsilon\) give \(O(\varepsilon+K^{-1})\), and \(|y|>D\ge1\) gives \(O(D^{2-J})\). On each remaining compact region the uniform pointwise limit and the shrinking transformed cells give the Riemann integral. The omitted zero modes affect only two cells.

For distinct daughters the occupation output counts an unordered pair once. If \(p=q\), the normalized pair has coefficient \(m(k,p)/\sqrt2\). Therefore the squared two-particle weight is exactly one half of the ordered sum of \(|m(k,p)|^2\), including equal daughters. The latter have zero limiting grid measure. The limit is
\[
 \lim_{|k|\to\infty}\frac{B_f(k)}{|k|^{11}}
     =\frac{\pi P_*^2}{204120 c}\int_0^\infty s^2|\widehat g(s)|^2\,ds
     =\frac{\pi^2P_*^2}{204120 c}\int_0^\infty |(t^5 f')'(t)|^2\,dt ,
 \qquad B_f(k)=\|\Pi_2 D_f|k\rangle\|^2 .
\]
Here \(D_f\) is the first-order interaction-picture transfer with the weighted cubic. The polar change of variables is \(d^2y=2\pi x(1-x)\,ds/c\), and \(\int_0^1 x^4(1-x)^4dx=1/630\). Plancherel and reality give the second equality. A compact smooth \(f\) makes the constant positive unless \(f=0\), since zero would make \(t^5 f'\) constant and then force both \(f'\) and \(f\) to vanish.

## The scalar one-particle domain

Different incoming momenta have orthogonal two-particle outputs by total momentum. Thus the closure of the two-particle projection on finite Fourier support is the diagonal-weight graph with weights \(B_f(k)\), and its domain is \(D((1+H_0)^{11/2})\) on the one-particle sector. The other output from one particle under the Wick cubic is triple creation. Its mismatch is \(c(r_1+r_2+r_3)\), so a smooth compact window and a polynomial bound on all time derivatives give a square-summable three-creation kernel. Its action on one particle is the symmetrized tensor product of that input with the vacuum output, times two, and is bounded there. The closure of the complete first-order scalar column on the one-particle sector therefore has the same domain. The conclusion is for the fixed marked scalar projection and the first coupling derivative. Mixed scalar and tensor channels and fully interacting propagation remain open.

## Replay

    python3 -B ch39-marked-radiation-transverse-scaling.py

The replay uses NumPy, SciPy and mpmath. Its default input is the adjacent nonplanar tensor replay at the pinned SHA-256. For independent working directories, pass that script as the optional first argument. The full tensor contraction is extracted at high precision at seven times, checked at an eighth time, and integrated for two compact smooth tests. One test has three vanishing time moments. Separately, the limiting-symbol lattice sums in three incoming directions reproduce the continuum coefficient to within \(0.028\%\). The finite frequency truncation accounts for these residuals.

