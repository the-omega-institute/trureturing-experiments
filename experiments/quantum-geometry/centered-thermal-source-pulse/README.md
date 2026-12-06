# Thermal crossover for pulsed centered scalar sources

A free boson field at any fixed positive temperature gives a linear long-duration coherence exponent for unequal parity charges. Its coefficient depends on the squared norm of the source schedule. A continuous triangular pulse retains a positive vacuum visibility at long duration. At positive temperature it has one third of the linear exponent of a square pulse with the same peak. The ratio of inverse temperature to pulse duration controls the crossover. [Research issue #1378](https://github.com/the-omega-institute/trureturing-experiments/issues/1378) · [Vacuum pulse calculation](../centered-quantized-source-pulse/README.md)

## Thermal visibility in the supplied model

Keep the fixed spatial lattice and the same pinned scalar source histories. Let \(\beta>0\) be the inverse temperature of the initial free Gaussian field state, independent of the source label. On each coarse parity torus use the positive Laplacian symbol \(\lambda=4\alpha\sum_i\sin^2(k_i/2)\) with \(\alpha=(2a)^{-2}\) and frequency \(c\sqrt\lambda\). Let the difference of the sources be \(y(t/T)\,\Delta f\), with real finite spatial support for \(\Delta f\) and a fixed piecewise \(C^2\) schedule on \([0,1]\). Write \(F_y(u)=iu\int_0^1 y(s)e^{ius}\,ds\). Its zero-extended schedule has finitely many jumps and bounded one-sided derivatives, so the filter is bounded and \(F_y(u)=O(u)\) near zero.

The exact thermal characteristic function of the Weyl displacement inserts the occupation factor \(\coth(\beta c\sqrt\lambda/2)\) into the vacuum coherence exponent. This is the Gaussian expectation of a displacement, with half the displacement norm squared weighted by the oscillator covariance. In infinite volume it may be defined on the Weyl fields by the Gaussian equilibrium state. The pulse displacement has finite weighted norm because of the factor \(F_y(u)=O(u)\). Thus
\[
 -\log V_{\beta,T}=\frac{g}{4c}\sum_\sigma\int_{\mathbb T^3}
     \lambda^{-3/2}|\widehat{\Delta f}_\sigma|^2 |F_y(cT\sqrt\lambda)|^2
     \coth(\beta c\sqrt\lambda/2)\,\frac{dk}{(2\pi)^3}.
\]
This is the same temperature factor that appears in exact purely dephasing boson models. [Thermal bosonic dephasing](https://doi.org/10.1103/PhysRevA.95.020101)

## Fixed positive temperature and long duration

Define \(A=g\alpha^{-3/2}\sum_\sigma(\Delta Q_\sigma)^2/(4\pi^2)\) as for the vacuum. With the near-zero coordinates \(q_j=2\sin(k_j/2)\) and \(r=|q|\), the symbol is exactly \(\alpha r^2\). The source modulus squared and Jacobian have remainders \(O(r^2)\) after subtracting the charge terms. Indeed the modulus squared of the transform of a real compact source is smooth and even, as is the Jacobian. At fixed \(\beta,c\),
\(\coth(\beta c\sqrt{\alpha}r/2)=2/(\beta c\sqrt\alpha r)+O(r)\). The remainder after subtracting the leading radial term is therefore integrable with a bound independent of \(T\). The leading part of the exponent is
\[
 \frac{A}{\beta c^2\sqrt\alpha}\int_0^{r_0}
       |F_y(cT\sqrt\alpha r)|^2\,\frac{dr}{r^2}.
\]
Rescale to \(u=cT\sqrt\alpha r\). Extending the integral to \(u=\infty\) costs a bounded error in the exponent, since the filter is bounded and the resulting tail is \(O(T^{-1})\) before multiplication by \(T\). Plancherel and reality of \(y\) give \(\int_0^\infty |F_y(u)|^2\,du/u^2=\pi\int_0^1 y(s)^2ds\). Thus
\[
 -\log V_{\beta,T}
   =\frac{\pi A}{\beta c}\,T\int_0^1 y(s)^2\,ds+O(1).
\]
For a continuous endpoint-zero schedule, the \(O(1)\) remainder improves to \(O(T^{-1})\). The radial remainder has bounded density near zero, and \(|F_y(cT\sqrt\alpha r)|^2=O(\min((Tr)^2,(Tr)^{-2}))\) there. Away from zero the filter gives a bound \(O(T^{-2})\), as does the extension error in the leading integral. A unit square and a unit sign-reversing echo both have squared norm one. The unit triangle has squared norm \(1/3\). If the parity charges match, the thermal displacement weight is integrable and the exponent stays bounded. The frequency averaging argument for the vacuum applies to this integrable weight. In particular, a continuous endpoint-zero schedule then has visibility tending to one.

## Cooling on the time scale of the pulse

Now hold \(c\) fixed and take \(T\to\infty\) with \(\beta/T\to b\in(0,\infty)\). Let \(V_{\infty,T}\) denote the vacuum visibility at the same duration. Subtract the vacuum exponent, rescale the near-zero radial variable as above, and obtain
\[
 -\log V_{\beta,T}+\log V_{\infty,T}
 \longrightarrow \frac{A}{2c}\,\mathcal D_b(y),\qquad
 \mathcal D_b(y)=\int_0^\infty
       |F_y(u)|^2[\coth(bu/2)-1]\,\frac{du}{u}.
\]
The rescaled contribution is bounded at zero by \(F_y(u)=O(u)\), and at large \(u\) by exponential decay of \(\coth(bu/2)-1\). The errors in the source and Jacobian go to zero by dominated convergence, while the thermal correction away from zero is exponentially small. This limit holds with or without jumps. A charged jump schedule retains its separate vacuum logarithm.

For a continuous endpoint-zero schedule the total exponent instead has the finite limit \((A/2c)\mathcal J_b(y)\), where \(\mathcal J_b\) uses \(\coth(bu/2)\) in the same integral. It tends to the vacuum plateau exponent as \(b\to\infty\). As \(b\downarrow0\),
\[
 b\mathcal J_b(y)\longrightarrow 2\pi\int_0^1y(s)^2\,ds.
\]
For the latter, use \(b\coth(bu/2)\le b+2/u\) and the decay of the continuous filter to apply dominated convergence.

## Exact square and echo corrections

Put \(S(x)=\sinh(x)/x\) and \(x=\pi/b\). The thermal corrections for the square and the sign echo are
\[
 \mathcal D_b(\mathrm{square})=2\log S(x),\qquad
 \mathcal D_b(\mathrm{echo})=8\log S(x/2)-2\log S(x).
\]
Use \(\coth(bu/2)-1=2\sum_{n\ge1}e^{-nbu}\) and the integral of \(e^{-nbu}(1-\cos(\xi u))/u\), which equals \(\tfrac12\log(1+\xi^2/(nb)^2)\). For the square use \(|F|^2=2(1-\cos u)\). For the echo use \(8(1-\cos(u/2))-2(1-\cos u)\). The two nonnegative cosine-difference integrals have finite exponential series separately. Euler's product for \(\sinh(x)/x\) gives the displayed expressions. Their difference is \(4\log[\tanh(x/2)/(x/2)]<0\). The echo therefore has a smaller thermal correction in the joint limit, even though its vacuum logarithmic coefficient is larger.

The model uses the supplied free scalar equilibrium state and externally specified source histories. Thermal states of interacting relativistic geometry remain open.

~~~sh
python3 experiments/quantum-geometry/centered-thermal-source-pulse/ch39-centered-thermal-source-pulse.py
~~~
