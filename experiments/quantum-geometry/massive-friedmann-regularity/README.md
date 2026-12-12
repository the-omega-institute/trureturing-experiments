# Local regularity and a Hadamard counterexample for massive out modes

Use the homogeneous radiation model and the finite-weight solution of the [out-energy constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/930c4034dab2670ba99b6e39cd2c825db8a2f08f/experiments/quantum-geometry/massive-friedmann-nonlinear/README.md). The exact signed out energy has a local third-derivative term with a nonzero coefficient when the scalar cut is nonnegative and nonzero. Its remaining part gains enough observation-time regularity to make the constructed metric \(C^7_{\mathrm{loc}}\) at the weight \(\sigma=16\) used for existence. The pointwise cutoff pressure then has a \(C^5_{\mathrm{loc}}\) representative.

The same weighted \(C^3\) class contains smooth prescribed metrics arbitrarily close to the reference branch for which an exact future out state is non-Hadamard. The example uses a single entry with nonzero \(\alpha=6\xi-1\). It concerns an ambient metric direction and does not impose the Friedmann equation on that direction.

## One local derivative of the energy

Use the frequencies \(W_0,W\), reference slope \(B_0\), local mixing coefficient \(d=(q'-4B_0q)/(4W^2)\), and phase \(\theta'=W\) of the exact outgoing basis. Denote its two coefficients by \(A_k,B_k\). For \(C=\bar A_k B_k e^{2i\theta}\) and \(n=|B_k|^2\),
\[
 n'=2d\,\operatorname{Re} C,\qquad C'=2iWC+d(1+2n).
\]
The signed energy after removing the term \(3\hbar C_0\mathcal H(a''/a)'/a^4\) consists of the subtracted bracket with zero mixing, an occupation term and a mixed term. The first term depends on the first two metric derivatives and has a locally continuously differentiable radial integral for a \(C^3\) metric. The radial asymptotics in the exact-basis calculation are uniform with their first point-jet derivatives. The same moment cancellations remove the leading signed large-\(k\) coefficients after differentiating these jets.

For the mixed term, write \(B_{k,1}=-\int_t^\infty d(s)e^{-2i\theta(s)}ds\). On every compact observation interval and high shell \(k\asymp K\), the exact \(A_k-1=O(K^{-4})\) and \(B_k-B_{k,1}=O(K^{-6})\). Their derivatives from the coefficient equations are \(O(K^{-4})\) and \(O(K^{-6})\) there. The associated mixed-energy errors stay absolutely integrable after a time derivative, including the factor \(W=O(K)\) from the observation phase.

For the leading term first take a common smooth radial partition with compactly supported annular cutoffs in \(k/K\). Split the future variable \(s\) at a fixed \(S\) strictly beyond the compact observation interval. On the bounded time triangle the exact-basis formulas give
\[
 \begin{split}
 k^2M_I(t,k)d(s,k)&=\alpha\mathcal H(t)q'(s)/4+O(K^{-2}),\\
 k^2M_R(t,k)d(s,k)&=-\alpha(X+\mathcal H^2)(t)q'(s)/(8k)+O(K^{-3}),
 \qquad X=a''/a .
 \end{split}
\]
These errors have the same bounds with one observation derivative at fixed \(s\) and the required rescaled momentum derivatives. The free products at phase \(2k(s-t)\) cancel after the signed sum by \(\sum c_i\alpha_i m_i^2=\sum c_i\alpha_i^2=0\), including after one observation derivative. For the remaining phase difference, \(\Delta\Phi=2\int_t^s(W-k)\) is \(O((s-t)/K)\) and \(\partial_t\Delta\Phi=O(K^{-1})\), also in finitely many rescaled radial derivatives. Differentiating the subtracted integrand therefore gives at worst \(O(K^{-1}+s-t)\) before \(dk\) on this triangle. Interpolate between the two phases when bounding the phase difference. Their rescaled radial derivatives are comparable to \(K(s-t)\), so smooth annular integrations by parts bound the differentiated shell kernel by \(C_N(1+K(s-t))^{-N}(1+K(s-t))\). Its lag integral is \(O(K^{-1})\) for \(N>2\). The moving-diagonal term from differentiating the lower limit only uses the real part. Its signed free term vanishes and its remaining radial integrand is \(O(k^{-3})\) before \(dk\).

For \(s\ge S\) the lag stays positive. The time derivative at the observation endpoint costs at most \(C K\), and successive radial integrations give any needed inverse power of \(K^2\log((s+K)/(t+K))\). The bounds on \(d=O(s^{1-\sigma}/(s+k)^2)\) remain integrable in \(s\). In particular, when \(s-t\le K\), the signed comparison with the free product used for the stress bound can be differentiated with one additional radial integration to absorb the extra \(K\). For \(s-t\ge K\), use the absolute symbol estimates before radial integration and the larger phase derivative. These estimates hold uniformly on the observation interval and give convergence of the differentiated sum.

For the occupation contribution, write the radial bracket weight as \(k^2 P_0\), with \(P_0=O(k)\), \(\partial_tP_0=O(k)\) on the compact interval. With the shell norm weighted by \(k^3dk\), the squared-integral estimate for the outgoing mixing gives \(\|B_k\|=O(K^{-1/2})\). The coefficient equation and \(|d|=O(K^{-2})\) give \(\|B_k'\|=O(1)\) in the same norm. Cauchy–Schwarz bounds the derivative of the occupation integral by \(O(K^{-1/2})\) on the shell. Thus the occupation and mixed sums, and their observation derivatives, converge locally uniformly for the smooth partition. This proves differentiability of the common energy limit. The sharp-cutoff energy equals this limit by the preceding construction.

On the solution the energy constraint can now be solved algebraically for \(a'''\) after extracting the local term. Its coefficient is nonzero because \(C_0>0\), \(\epsilon>0\), and \(a'>0\). The remaining terms are \(C^1_{\mathrm{loc}}\), so \(a'''\) is \(C^1_{\mathrm{loc}}\). The geometric side of the constraint is then \(C^3_{\mathrm{loc}}\). Therefore the pressure from the conserved energy is represented by a \(C^2_{\mathrm{loc}}\) function. This provides the first derivative gain and the local jets for further differentiation.

## Further local derivatives and the pressure integral

For \(1\le j\le4\), assume the metric is \(C^{j+2}_{\mathrm{loc}}\) and retains the original weighted \(C^3\) bound at \(\sigma=16\). The noncontact energy is \(C^j_{\mathrm{loc}}\). Use the exact decomposition
\[
 C=C_1+C_3,\quad
 C_1=-\int_t^\infty d(s)e^{-i\Phi(t,s)}\,ds,\quad
 C_3=-2\int_t^\infty d(s)n(s)e^{-i\Phi(t,s)}\,ds,\qquad
 \Phi=2\int_t^s W .
\]
It follows from the equation for \(C\) and the future conditions. The subscripts indicate the first and next possible orders in the perturbation.

For the mixed \(C_1\) energy, first localize future time \(s\) with a smooth cutoff equal to one near the compact observation interval. In the near part put \(r=s-t\) and apply \(j-1\) derivatives at fixed \(r\), then return to \((t,s)\) and take the last derivative at fixed \(s\). Only the first \(j-1\) derivatives hit \(d(s)\), so they need at most \(q^{(j)}\) and hence \(a^{(j+2)}\). The fixed-lag phase derivatives are \(2(W^{(l-1)}(s)-W^{(l-1)}(t))=O(r/K)\) on high radial shells for \(1\le l\le j-1\). The last derivative costs \(K\) on the exponential and \(O(K^{-1})\) on the already formed phase differences. The leading signed free coefficients cancel under these operations just as for one derivative. Evaluating the near integrand at the moving endpoint requires no additional derivative of \(q\). The imaginary free term contributes zero to the real energy and the real free term cancels by the two matched moments. The remaining boundary integrands are \(O(k^{-2})\) or smaller after the radial measure. Thus the differentiated near shells again have \(O(K^{-1})\) lag integrals. On the separated far part all derivatives keep \(s\) fixed. Additional radial integrations absorb their \(K^j\) cost, with the original weights for \(d(s)\).

For \(C_3\) the occupation admits a useful global bound. For \(k\ge s\),
\[
 \left|k^2 C_1(s,k)+\frac14\int_s^\infty q'(u)e^{-2ik(u-s)}\,du\right|
 \le C\left(s^{5-\sigma}/k+s^{4-\sigma}/k^2\right).
\]
The frequency bound \(|W(u,k)-k|\le C u^2/k\) gives the phase error \(O(u^3/k)\); its \(q'\)-weighted integral converges for \(\sigma>5\). The other errors use \(B_0=O(u/(u+k)^2)\) in \(d\) and \(k^2/W^2-1=O(u^2/k^2)\). Also \(k^2|C_3|\le C s^{6-3\sigma}k^{-4}\) by the basic Volterra bounds. Plancherel for the future Fourier integral and \(n\le|C|^2\) therefore give
\[
 \int_{k\ge s} k^4 n(s,k)\,dk\le C s^{9-2\sigma}.
\]
At \(k\le s\) the original pointwise bound gives \(C s^{5-2\sigma}\) for the same moment. The interior \(C_3\) energy after \(j\) fixed-\(s\) derivatives is dominated by the integral of \(C s^{1-\sigma}(1+k^j)n(s,k)\). This is finite for \(j\le4\). Moving terms with undifferentiated \(n\) have at most \(k^{j-1}n\). From the equations for \(C,n\), the local derivatives satisfy \(C^{(l)}=O(k^{l-2})\) and \(n^{(l)}=O(k^{l-5})\) for \(l\ge1\) through the needed orders. Terms with differentiated \(n\) are then \(O(k^{j-6})\) before \(dk\).

For the occupation term, derivatives of its prefactor alone use the finite moment \(\int k^3 n\,dk\). For positive derivative order on \(n\), use \(n'=2d\operatorname{Re}C\). The near \(C_1\) integral has at most \(j-1\) derivatives, all at fixed lag. Its radial amplitude starts at \(k^2P_0 d(t)d(s)=O(k^{-1})\), including these derivatives, and the annular and lag integrations give \(O(K^{-1})\) per shell. For the separated far part keep \(s\) fixed and use the large phase derivative. The local bound \(C_3^{(l)}=O(k^{l-6})\), from its equation and its crude global bound, gives occupation shell terms at order \(l+1\) of size \(O(K^{l-4})\). They sum for \(l+1\le4\). The subtracted bracket with zero mixing needs only \(a^{(j+2)}\) and the same local radial bounds.

These differentiated sums with smooth cutoffs converge locally uniformly. Their undifferentiated limit agrees with the sharp-cutoff energy. Isolating \(a'''\) and iterating gives \(a\in C^7_{\mathrm{loc}}\). The constraint makes the energy \(C^6_{\mathrm{loc}}\), so conservation supplies a \(C^5_{\mathrm{loc}}\) pressure representative.

For the pointwise sharp-cutoff pressure only the first observation derivative of the cutoff energy is required. After the first regularity gain, \(q''\) exists locally. In the incomplete final shell take the fixed-lag derivative directly on the bounded near piece. It has no \(K\) cost from the phase, so one radial integration including endpoint terms makes the incomplete shell tend to zero. On the separated future piece use the fixed-\(s\) derivative. At lag at most \(K\), one radial integration with endpoints bounds its contribution by \(C\int_S^\infty s^{3-\sigma}\,ds\), uniformly on the observation interval. Beyond that lag the shell is \(O(K^{2-\sigma})\). Taking \(K\to\infty\) and then \(S\to\infty\) gives locally uniform convergence of the differentiated sharp energy cutoff. At every finite comoving cutoff the mode stress and each adiabatic subtraction order obey the homogeneous conservation identity. The limit of the pressure integral therefore agrees with the conserved representative.

## Smooth prescribed metrics with non-Hadamard out modes

Fix a massive species with \(\alpha\ne0\), a nonzero smooth nonnegative test function \(\chi\) supported in \((0,1)\), and \(\sigma>4\). For disjoint late time intervals \([t_j,t_j+1]\), place perturbations
\[
 h_j(t)=\delta\,t_j^{2-\sigma} k_j^{-3}\chi(t-t_j)
  \cos\!\left(2\int_{t_j}^tW_0(s,k_j)\,ds\right),
 \qquad k_j\gg t_j,\quad 0<\delta\ll1 .
\]
Their sum \(h\) is locally finite and smooth. The metric is exactly \(a_0\) in an initial strip, remains expanding, and has \(N(h)\le C\delta\) in the weighted norm of the nonlinear construction, by the first three differentiated pulse bounds. The frequencies can grow arbitrarily fast without changing this bound. The exact future basis exists because the absolute integral of \(|d|\) on the ray is finite.

On the \(j\)-th pulse and on a fixed sufficiently narrow band \(|k-k_j|<c\), the leading term of \(d\) is
\[
 \frac{2\alpha\delta}{A}\,t_j^{1-\sigma} k_j^{-2}\,
     \chi(t-t_j)\sin\!\left(2\int_{t_j}^t W_0(s,k_j)\,ds\right)
\]
with uniformly smaller error for late \(t_j\) and large \(k_j/t_j\). The leading term comes from \(\alpha h_j'''/a_0\) in \(q'\). All remaining derivatives of the bump and the background lose a power of \(k_j\) or \(t_j\). The phase derivative \(W_0(s,k_j)\) is \(k_j+O(t_j^2/k_j)\) there, and the derivative with respect to \(k\) is uniformly bounded near \(k_j\). The phase of one sideband in \(\int d e^{-2i\theta}\) varies by at most \(C c+o(1)\) over this interval after a constant phase is removed. Its integral has magnitude bounded below by a fixed multiple of \(\int\chi\). The opposite sideband is \(O(k_j^{-1})\) relative by one time integration by parts. In the Volterra transfer across the pulse, the higher mixing error is cubic in \(\int|d|\), so the exact off-diagonal coefficient has magnitude at least \(c_1\delta t_j^{1-\sigma} k_j^{-2}\) throughout the band.

Each transfer is a two-by-two matrix preserving the difference of the squared amplitudes and has norm bounded by \(\exp(\int |d|)\). Between pulses \(d=0\), and any change of phase convention multiplies the coefficients by unit phases. For a fixed earlier finite pulse block the off-diagonal amplitude decreases faster than every inverse power of \(k\). To see this, use all-order high-frequency WKB on its smooth finite interval with the same background data on the two common strips. Matching the two WKB expansions leaves a rapidly decreasing negative-frequency coefficient. For a later block starting after \(t_{j+1}\) the full absolute integral bound controls its mixing by \(C\delta t_{j+1}^{-\sigma}\), uniformly in \(k\). In the product of transfer matrices, the selected pulse contributes its off-diagonal amplitude multiplied by diagonal entries of modulus at least one. All other summands are bounded by the earlier and later off-diagonal amplitudes times uniformly bounded factors. Choose \(k_j\) after fixing \(t_j\), so the earlier block is negligible on the \(j\)-th band and \(k_j^2t_j^{2-2\sigma}\ge1\). Then choose \(t_{j+1}\) sufficiently large to make the later block negligible on that band. The bands can be chosen disjoint. The exact mixing on the initial strip consequently satisfies
\[
 \int_0^\infty k^6 |B_k|^2\,dk=\infty .
\]

For clarity, smoothness of the two-point difference on the initial strip would imply finiteness of that integral. The reference out state of the smooth radiation branch is Hadamard by infinite-order outgoing adiabatic comparison. If the state prepared by the pulse history were also Hadamard there, their two-point difference and its differentiated equal-time Cauchy covariances would be smooth. They are translation-invariant tempered kernels. The symbols \(B_0\) and \(W_0^{\pm1}\) on the shared slice are smooth symbols of orders \(-2,\pm1\); the corresponding spatial Fourier multipliers preserve smoothness locally near the diagonal. Equivalently, localize their convolution kernels near zero and use that the remaining tails are Schwartz. Form the covariance for \(z=y'+B_0 y\). The sum of the \(y\) variance multiplied by \(W_0\) and the \(z\) variance multiplied by \(W_0^{-1}\), after subtracting the background, has spectrum \(2|B_k|^2\). This follows directly from the exact basis and cancels the anomalous covariance. Its positive measure in momentum is finite because \(B_k=O(k^{-2})\). If its Fourier transform were smooth at zero, its centered fourth difference in any fixed spatial direction \(e\), divided by the fourth power of the step \(\ell\), would stay bounded. The multiplier of that difference is \(16\sin^4(\ell k\cdot e/2)/\ell^4\ge0\). Fatou's lemma forces the fourth directional moment to be finite. Radial symmetry makes that moment a positive multiple of \(\int k^6 |B_k|^2dk\), a contradiction. [Infinite-order adiabatic and Hadamard states](https://arxiv.org/abs/math-ph/0109010)

This counterexample leaves the Hadamard property of the actual coupled solution open. It shows that a proof based on the ambient weighted metric bounds alone, even restricted to smooth metrics in that class, cannot establish it.

## Replay

Run the Python 3 companion. It checks the exact occupation derivative identity, the finite-difference spectrum, and resonant mixing for individual future bumps. The infinite sequence and the local regularity gain use the estimates above.
