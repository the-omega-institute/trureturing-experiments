# The frozen spectrum depends on the four-standing energy completion

Two positive coherent-state quantizations can agree with the exact planar trace energy near homogeneous data and along all four large-amplitude escape directions while having different spectral behavior. A completion that is constant in a complementary cone has its bottom in the essential spectrum. A completion that grows exponentially in the complementary directions has compact resolvent. In four modes its eigenvalue counting function grows as the eighth power of the logarithm of energy. The two choices also satisfy the relative time bound used for unitary propagation through the first quartic threshold.

## Two positive completions

Use the fixed raw canonical chart and the exact energy \(H_{\rm ex}(t,z)>0\) on the known part of the classical domain. Take a time-independent cutoff \(0\le\chi\le1\) supported inside that domain. It equals one on a smaller homogeneous neighborhood and four smaller high-amplitude cones. Choose the cones narrow enough that the angular support of \(\chi\) outside a bounded set leaves an open complementary cone. The exact energy has a positive uniform lower bound on the reference support, and on the high-amplitude support it has uniform two-sided exponential bounds by the exact trace estimates. Choose \(m>0\) strictly below the infimum of \(H_{\rm ex}\) on these supports over the compact time interval. For any fixed \(b>0\) set
\[
 F_{\rm flat}(t,z)=m(1-\chi(z))+\chi(z)H_{\rm ex}(t,z),\qquad
 F_{\rm exp}(t,z)=(1-\chi(z))e^{b\langle z\rangle}+\chi(z)H_{\rm ex}(t,z),
 \qquad \langle z\rangle=(1+|z|^2)^{1/2}.
\]
Each defines a positive self-adjoint operator through the closed coherent-state form on \(L^2(\mathbb R^4)\). The time-dependent part is \(\chi H_{\rm ex}\) in both: its variation is bounded by \(C|t-s|\chi H_{\rm ex}(s,\cdot)\) by the normalized trace comparison. The relative form estimate and the common-domain construction therefore apply separately to both models. [Frozen coherent-state form](https://github.com/the-omega-institute/trureturing-experiments/blob/7e7c1edb426995867cba57d9a6f3e72201f9710e/experiments/quantum-geometry/radiation-four-standing-positive-form/README.md) · [Exact trace energy asymptotic](https://github.com/the-omega-institute/trureturing-experiments/blob/f220415ac78849f9e463026904a826eb2ef9549b/experiments/quantum-geometry/radiation-four-standing-energy-asymptotic/README.md) · [Relative time bound and propagation](https://github.com/the-omega-institute/trureturing-experiments/blob/3cb1bd582e7d147e1857047ec72d237c165127b8/experiments/quantum-geometry/radiation-four-standing-coherent-crossing/README.md)

## An essential bottom with a constant exterior

Fix \(t\), write \(A_{\rm flat}\) for the first operator, and let \(z_a=a v\) for a unit vector \(v\) strictly inside the complementary cone. For all large \(a\), the Euclidean distance from \(z_a\) to \(\operatorname{supp}\chi\) is at least \(d a\) for some \(d>0\). This follows from strict angular separation from the four supports and the bounded radius of the reference part. The coherent vectors \(\varphi_{z_a}\) have norm one and converge weakly to zero. For a finite Hermite test vector this follows from its Gaussian coherent coefficient, and density gives the claim for every Hilbert test vector.

Every coherent vector is in the operator domain because its coherent coefficient has Gaussian decay and the full symbol has at most exponential growth. If \(\mathcal C\) is the coherent-state transform and \(d\mu(z)=(2\pi)^{-4}dz\), then
\[
 \|(A_{\rm flat}-m)\varphi_{z_a}\|^2
 \le\int |F_{\rm flat}(t,z)-m|^2 e^{-|z-z_a|^2/2}\,d\mu(z).
\]
The integrand vanishes off \(\operatorname{supp}\chi\). There the squared symbol factor is bounded by \(C e^{B|z|}\). Set \(w=z-z_a\); using \(|z|\le a+|w|\) and \(|w|\ge d a\), the Gaussian tail gives a bound \(C e^{-c_1 a^2}\) for large \(a\). The Weyl criterion yields \(m\) in the essential spectrum. Since \(A_{\rm flat}\ge m\), it is the bottom of the spectrum. The strictly positive symbol difference on a nonempty open set also excludes an eigenvector at \(m\): the coherent transform is a Gaussian times an entire Bargmann function, which cannot vanish on that open set for a nonzero vector. Its resolvent is not compact.

## A compact resolvent with an exponential exterior

For the second symbol, there are constants \(c,C,b_1,b_2>0\) with
\[
             c\,e^{b_1|z|}\le F_{\rm exp}(t,z)\le C\,e^{b_2|z|}.
\]
Indeed on the high-amplitude mask both summands before convex combination have such bounds, from the exact trace and the radial exponential. On the bounded reference region adjust the multiplicative constants by continuity and positivity. Outside the mask the symbol is radial exponential. The constants may be chosen uniform in \(t\).

Let \(T_s\) denote the positive coherent-state form operator with symbol \(e^{s|z|}\), \(s>0\). It is diagonal by total excitation \(n\) of the four-dimensional oscillator. In fact the coherent coefficients of states at that level are homogeneous degree-\(n\) polynomials times the unit Gaussian, and the radial multiplier is constant on the angular integration. In the radial variable \(X=|z|^2/2\), the mean at each normalized level vector is the Gamma distribution of shape \(n+4\) and scale one. The eigenvalue there is
\[
                \lambda_s(n)=\mathbb E[e^{s\sqrt{2X}}].
\]
The diagonal description gives the whole form because Parseval in the angular variables applies to every coherent transform at fixed radius and the radial integrals are nonnegative. For explicit bounds write \(k=n+4\). The Gamma variable has \(\mathbb EX=k\), \(\operatorname{Var}X=k\). For \(k\ge8\), the probability of \(X\ge k/2\) is at least one half by Chebyshev. Hence \(\lambda_s(n)\ge\tfrac12 e^{s\sqrt{k}}\) for those \(k\). The finitely many smaller \(k\) are absorbed by a positive constant. For the upper bound use
\[
       s\sqrt{2X}\le s\sqrt{2k}+\frac{s}{\sqrt{2k}}(X-k)
\]
and the Gamma moment generating function for large \(k\). With \(u=s/\sqrt{2k}\le1/2\), the centered generating factor satisfies
\(\log \mathbb E e^{u(X-k)}=k[-u-\log(1-u)]\le k u^2\).
The smaller \(k\) again change only the constant, since all their means of the original exponential are finite. Thus for suitable bounds depending on \(s\),
\[
  c_s e^{s\sqrt{k}}\le\lambda_s(n)\le C_s e^{s\sqrt{2k}}.
\]
The operator \(T_{b_1}\) has compact resolvent. The lower form comparison \(A_{\rm exp}\ge c T_{b_1}\) then implies compact embedding of its form space into Hilbert space. The upper comparison \(A_{\rm exp}\le C T_{b_2}\) in form order provides finite-dimensional trial spaces for the min-max upper bound. The number of oscillator basis vectors at total occupation at most \(n\) is \(\binom{n+4}{4}\). The lower exponential estimate bounds the eigenvalue count from above by the number with \(n\le C'(\log E)^2\); the upper estimate supplies at least the number with \(n\le c'(\log E)^2\), for appropriate constants and large \(E\). It follows that
\[
              N_{A_{\rm exp}}(E)=\Theta\!\big((\log E)^8\big).
\]
Here \(N\) counts multiplicity. The same bounds give
\(\operatorname{Tr}e^{-\beta A_{\rm exp}}
=\Theta((\log(1/\beta))^8)\) as \(\beta\downarrow0\).
The lower bound uses the eigenvalues up to \(1/\beta\). For the upper bound integrate \(\beta e^{-\beta E}N_{A_{\rm exp}}(E)\) over \(E\ge0\), then use \(u=\beta E\) and \(\log(2+E)\le\log(1/\beta)+\log(2+u)\) for \(\beta\le1\). The exponential weight makes the remaining logarithmic moments finite.

## Exact heat coefficient for conical masks

The compact completion also gives an exact heat-trace coefficient. Choose the high-radius mask to depend only on direction beyond a fixed radius. For each of the four rays, take the positive set of the angular mask to be a spherical cap strictly inside its exact trace cone, with a smaller plateau. The caps are disjoint and their boundaries have surface measure zero. Write \(\Omega_j\) for these open caps and \(\ell_j(z)=-u_z(\theta_j)\) for the corresponding linear reading at their fixed shape minima. Shrink the caps if necessary so that the closure of each has \(\ell_j\) uniformly positive on the unit sphere. Choose \(b>0\) smaller than this common bound. For \(\omega\) outside the cap boundaries define
\[
 \mu(\omega)=
 \begin{cases}
 \ell_j(\omega),&\omega\in\Omega_j,\\
 b,&\omega\text{ outside the caps}.
 \end{cases}
\]
At every such direction and every \(r>0\), the exact energy asymptotic implies
\[
 \lim_{L\to\infty}\frac{\log F_{\rm exp}(t,Lr\omega)}{L}
              =r\mu(\omega).
\]
On a cap the angular weight is strictly positive at the given direction and stays bounded below on a small neighborhood. There the \(\ell_j\) exponent dominates the radial exterior term. Off the closures the argument lies in a constant angular sector of the radial completion.

The Gaussian coherent expectation \(\overline F_t(z)=\langle\varphi_z,A_{\rm exp}\varphi_z\rangle\) has the same directional limit. Indeed at \(z=Lr\omega\), phase offsets \(|w|\le\eta |z|\) for sufficiently small fixed \(\eta>0\) remain in a compact subset of that sector. On a cap, the exact asymptotic bounds the integrand above and below by fixed positive multiples of \(e^{\ell_j(z+w)}\) there. Its Gaussian convolution contributes the same exponential rate by linearity and finite Gaussian exponential moments. In the complement the integrand is \(e^{b\langle z+w\rangle}\), and \(|\langle z+w\rangle-|z||\le 1+|w|\) gives the same claim. The remaining offsets have Gaussian tail \(O(e^{-c|z|^2})\) by the global exponential upper bound. Both \(F_{\rm exp}\) and \(\overline F_t\) have a global lower bound \(c'e^{b'|z|}\) with \(b'>0\), for the latter by integrating over unit offsets.

Jensen's inequality gives the two trace bounds
\[
  \int e^{-\beta\overline F_t(z)}\,d\mu_{\rm coh}(z)
    \ \le\ \operatorname{Tr}e^{-\beta A_{\rm exp}}
    \ \le\ \int e^{-\beta F_{\rm exp}(t,z)}\,d\mu_{\rm coh}(z),
       \qquad d\mu_{\rm coh}=(2\pi)^{-4}dz .
\]
For the first use the coherent vector spectral measure and resolution of the identity. For the second apply Jensen to each eigenvalue as the coherent expectation of \(F_{\rm exp}\) in its normalized eigenvector, then sum the eigenbasis and use Parseval. Set \(L=\log(1/\beta)\) and \(z=Lr\omega\) in both integrals. Each integrand tends almost everywhere to the indicator of \(r\mu(\omega)<1\). The global exponential lower bound gives a common integrable dominator: for \(L\ge1\) and \(b'r\ge2\), the integrands are at most \(\exp(-c'e^{b'r-1})\); on the remaining bounded radial interval use one. Squeezing by the trace bounds yields
\[
 \lim_{\beta\downarrow0} \frac{\operatorname{Tr}e^{-\beta A_{\rm exp}}}
                                 {(\log(1/\beta))^8}
       = \frac{1}{8(2\pi)^4}\int_{S^7}\mu(\omega)^{-8}\,d\omega .
\]
The same coefficient governs \(N_{A_{\rm exp}}(E)/(\log E)^8\). For fixed \(0<\delta<1\), apply the heat trace at \(\beta_+=E^{-1-\delta}\) for the upper bound \(N_{A_{\rm exp}}(E)\le e^{\beta_+E}\operatorname{Tr}e^{-\beta_+A_{\rm exp}}\). For the lower bound use \(\beta_-=E^{-1+\delta}\) and split the heat trace at \(E\). The contribution above \(E\) is at most \(e^{-\beta_-E/2}\operatorname{Tr}e^{-(\beta_-/2)A_{\rm exp}}\), which is \(o((\log E)^8)\). Letting \(\delta\) tend to zero gives the same coefficient for the eigenvalue count.

The coefficient can change with \(b\), since the complement of the caps has positive surface measure. This proof uses only the explicit coherent-state trace inequalities above.

Both conclusions concern frozen spectra of models agreeing on the prescribed classical domains. They show that these domains and unitary crossing alone leave global spectral compactness undetermined.

## Replay

The standard-library replay verifies the oscillator multiplicity sums, the spherical volume normalization, and the radial case of the heat coefficient. The displayed normalized integrals are numerical diagnostics. The operator inequalities and dominated convergence establish the general conical result.

`python3 ch39-radiation-four-standing-completion-spectrum.py`
