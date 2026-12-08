# The radiation acoustic energy form domain

On the \(2\pi\)-periodic three-torus, the marked linear radiation scalar has a Fock implementer between distinct positive conformal times. Its transported vacuum has finite expected particle number and infinite expected free acoustic reference energy. The same obstruction occurs for a single acoustic-to-curvature chart at a fixed positive time. [Research issue #2153](https://github.com/the-omega-institute/trureturing-experiments/issues/2153) · [Exact curvature chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

## Ultraviolet coefficients

Use \(\hbar=1\), the same acoustic reference frequency \(\varpi_r=r/\sqrt3\) at both endpoints, and the normal-ordered free reference Hamiltonian \(H_0=d\Gamma(\varpi)\). The radius is \(r=|k|\) with \(k\ne0\). The count takes one real sine and one cosine oscillator for each unordered pair \(\{k,-k\}\), giving full nonzero lattice multiplicity. The background is the pure ADM marked radiation solution with positive \(\eta_0<\eta_1\).

Let \(T(r\eta)\) be the radiation canonical chart to curvature in normalized oscillator coordinates. It tends to a rotation by multiplication by \(i\) on the complex coordinate. Its coefficients are
\[
 \alpha_T(r\eta)=i+O(r^{-1}),\qquad
 \beta_T(r\eta)=\frac{3(\sqrt3-i r\eta)}{((r\eta)^2+6)^{3/2}}
                 =-\frac{3i}{r^2\eta^2}+O(r^{-3}).
\]
The actual transfer is \(M=T(r\eta_1)^{-1}R(\theta)T(r\eta_0)\), where \(R\) acts by \(e^{-i\theta}\) and \(\theta=r(\eta_1-\eta_0)/\sqrt3\). Its creation term is
\[
 \beta_M(r)=\frac{3}{r^2}
       \bigl(\eta_1^{-2}e^{i\theta}-\eta_0^{-2}e^{-i\theta}\bigr)+O(r^{-3}).
\]
The leading endpoint magnitudes differ, so the triangle inequality gives a positive \(r^{-2}\) lower bound for \(|\beta_M|\) at all sufficiently large radii. The upper bound \(O(r^{-2})\) gives square summability in dimension three. [Bounded acoustic propagation at positive times](https://github.com/the-omega-institute/trureturing-experiments/pull/2148)

The energy term for a mode is
\[
 \varpi_r|\beta_M(r)|^2=
 \frac{3\sqrt3}{r^3}\left[
 \eta_0^{-4}+\eta_1^{-4}-2\eta_0^{-2}\eta_1^{-2}
 \cos\!\left(\frac{2(\eta_1-\eta_0)r}{\sqrt3}\right)\right]+O(r^{-4}).
\]
The \(O(r^{-4})\) remainder sums absolutely and its tail is \(O(R^{-1})\) beyond radius \(R\).

## The sharp spherical cutoff

Unit-cube comparison gives \(\#\{k:0<|k|\le R\}=4\pi R^3/3+O(R^2)\). Partial summation yields
\[
 \sum_{0<|k|\le R}|k|^{-3}=4\pi\log R+C_0+O(R^{-1}).
\]
For each fixed \(t\ne0\), the weighted oscillatory sum \(\sum_{k\ne0}|k|^{-3}e^{it|k|}\) also converges in the sharp spherical order, with \(O(R^{-1})\) tail. To see this, take a partial dyadic shell \(L\le r\le R\le 2L\) and smooth its radial indicator by a fixed smooth unit-width convolution. Only two bounded-width layers change. Each contains \(O(L^2)\) lattice points and therefore contributes \(O(L^{-1})\) to the weighted difference.

Apply Poisson summation to the smoothed function \(\chi(r)r^{-3}e^{itr}\), supported away from the origin. The zero reciprocal mode is a radial integral with amplitude \(\chi(r)/r\). One integration by parts gives \(O(L^{-1})\), since the \(L^1\) norm of the differentiated amplitude is \(O(L^{-1})\). For reciprocal vector \(m\ne0\), the angular integral gives the factor \(\sin(2\pi |m|r)/(2\pi|m|r)\). The resulting waves have phases \((t\pm2\pi|m|)r\) and amplitude proportional to \(\chi(r)/(|m|r^2)\). The finitely many \(|m|\) bounded in terms of \(t\) contribute \(O(L^{-1})\) by absolute integration, including any exact resonance. For larger \(|m|\), integrate by parts three times. The third derivative of \(\chi(r)/r^2\) has \(L^1\) norm \(O(L^{-2})\), and the reciprocal sum of \(|m|^{-4}\) converges. Every partial shell thus contributes \(O(L^{-1})\). Summing the dyadic bounds gives the sharp-cutoff tail.

It follows that the cutoff reference energy in the transported vacuum is
\[
 12\sqrt3\,\pi(\eta_0^{-4}+\eta_1^{-4})\log R+C_{\eta_0,\eta_1}
     +O(R^{-1}) .
\]
For a single chart at \(\eta>0\), the energy instead has logarithmic coefficient \(12\sqrt3\,\pi\eta^{-4}\). This follows directly by squaring the exact chart coefficient. The curvature oscillator on its own evolves by a phase and preserves the reference energy.

## No common reference energy form domain

For either marked transfer or single chart, let \(U\) be a Fock implementer. The form domains \(D(H_0^{1/2})\) and \(U D(H_0^{1/2})\) intersect only in zero. Indeed, if \(\psi\) belongs to both, then \((\sqrt{\varpi_j}a_j\psi)_j\) and \((\sqrt{\varpi_j}b_j\psi)_j\) are square summable, where \(b_j=Ua_jU^*=\alpha_j a_j+\beta_j a_j^\dagger\) with the corresponding orientation. Reversing that orientation leaves \(|\beta_j|\) unchanged. In each individual mode the two operators agree on finite occupation vectors. The equality extends to \(D(a_j)\), using the equality \(D(a_j)=D(a_j^\dagger)\), approximation by cutoffs in that one mode, and closedness of \(b_j\).

The \(\alpha_j\) are bounded, so subtraction makes \((\sqrt{\varpi_j}\beta_j a_j^\dagger\psi)_j\) square summable. The single-mode identity
\(\|a_j^\dagger\psi\|^2=\|a_j\psi\|^2+\|\psi\|^2\) then bounds its squared norm below by \(\|\psi\|^2\sum_j\varpi_j|\beta_j|^2\). The latter diverges for every nonzero \(\psi\). The free curvature rotation, implemented by \(e^{-i(\eta_1-\eta_0)H_0}\), preserves the reference energy form domain. The form-domain comparison is specific to the stated reference Hamiltonian and the pure linear radiation sector.

## Replay

    python3 -B ch39-radiation-acoustic-energy.py

The standard-library calculation compares the exact real transfer with the complex composition law and uses exact lattice shell counts for the radial sums. It measures the logarithmic slopes for a single chart, a generic interval, and an interval whose interference phase is at an exact reciprocal resonance. It also evaluates the interference sums separately.
