# Compact conserved completion of a calibrated signed density

A local polarization flip in the [single-copy calibration](../world-operator-curvature-ensemble/README.md#best-single-copy-calibration-on-a-rank-two-support) changes the dimensionless source reading by \(36/169\) at half pinching. A proposed coupling can use this contrast as a coefficient of a signed density perturbation. Its spatial profile must allow a conserved stress completion before it can serve as a source for linearized gravity.

A distributional comparison uses the same conservation requirement at the future cone of a position measurement. It evaluates the positive bulk and singular terms along a complete background null line in the frozen-source model. [Averaged null energy of a measurement shell](measurement-shell-averaging.md)

## Exact criterion for ordinary commuting shifts

Represent a finitely supported source by a polynomial with time shift \(z_0\) and spatial shifts \(z_i\), with lattice origins translated if necessary. Write \(D_\mu=z_\mu-1\). A prescribed density \(\rho\) admits finitely supported current \(J_i\) and symmetric stress \(S_{ij}\) satisfying
\[
D_0\rho+\sum_i D_iJ_i=0,\qquad
D_0J_j+\sum_iD_iS_{ij}=0
\]
if and only if its total spatial mass and every dipole component vanish at every time. All coefficients here are rational.

For necessity, eliminate the currents to get \(D_0^2\rho=\sum_{i,j}D_iD_jS_{ij}\). Setting all spatial \(z_i=1\), or taking one spatial derivative first, kills the right side. The resulting polynomial in \(z_0\) vanishes after multiplication by \((z_0-1)^2\). Cancellation gives both moment conditions at each time. For sufficiency, expand \(\rho(z_0,1+y_1,\ldots,1+y_d)\) in the shifted spatial variables. Its constant term is the mass and its linear coefficients are the dipoles. Each remaining monomial has two spatial factors. Assign each monomial to one such pair and then average the coefficient array with its transpose. Substituting \(y_i=D_i\) yields \(\rho=\sum_{ij}D_iD_j Q_{ij}\) with symmetric \(Q\). Choose \(J_j=-D_0\sum_iD_iQ_{ij}\) and \(S_{ij}=D_0^2Q_{ij}\). Direct substitution gives both identities. This handles arbitrary time dependence of the density inside a finite box. The replay first translates the componentwise spatial minima to zero, then translates the completed arrays back. In these coordinates the construction stays in the same spatial bounding box and extends temporal support by at most two forward steps.

The continuum signed-source analogue uses compact double-divergence potentials and vanishing affine moments. A localized divergence inverse can be applied twice, followed by symmetrization. Its standard support-preserving forms give the corresponding continuum construction. A nonnegative compact density with zero total mass vanishes, so the calibration example concerns a contrast relative to an apparatus background. [Mao, Oh and Tao, §§2.4 and 3.3.1](https://doi.org/10.5802/slsedp.191)

## What the density determines

The replay scales a three-slot quadrupolar density by the calibrated \(36/169\) contrast. It also checks a nonseparable time-dependent example and rejects monopole and uncompensated dipole perturbations. At the same density and current, one can shift the spatial stress by
\[
\delta S_{11}=D_2^2W,\quad
\delta S_{22}=D_1^2W,\quad
\delta S_{12}=\delta S_{21}=-D_1D_2W.
\]
The spatial divergence vanishes by commutation. For a symbol varying along the first axis, \(D_2=D_3=0\), this changes the plus projection \((S_{22}-S_{33})/2\). The replay evaluates the polynomial symbol at \((z_0,z_1,z_2,z_3)=(-1,-1,1,1)\), yielding \(0\) and \(144/169\) with the same density and current. The evaluation is a check of source polarization freedom. A wave prediction requires a matched propagation law and a stress calibration, with the polarization evaluated on that law's characteristic frequencies. Centered or staggered stencils have different symbols and their compatibility conditions require separate analysis.

Run **`python3 ch39-compact-ward-density.py`** from this directory to check the two Ward identities coefficient by coefficient on the finite support.

## Retarded wave at fixed density, current and trace

Use the same apparatus frame for both sources and prescribe a stress-only difference on flat spacetime. For three commuting operators \(D=(D_1,D_2,D_3)\), set \(a=(D_2,-D_1,0)\), \(b=(D_1D_3,D_2D_3,-D_1^2-D_2^2)\), and
\[
\delta S_{ij}=(a_i b_j+b_i a_j)W,\qquad \delta T^{0\mu}=0 .
\]
The identities \(D\cdot a=D\cdot b=a\cdot b=0\) give zero divergence and zero trace. All components are compact when the potential \(W\) is compact and the operators are ordinary derivatives or finite forward shifts. In the continuum the tensor is a specialization of the symmetrized-curl construction. [Tafel, eq. (50)](https://doi.org/10.1007/s10714-018-2355-7)

Now take \(D_i=\partial_i\) and the retarded linearized Einstein solution in harmonic gauge on Minkowski spacetime, with no incoming wave. For an observer at \(R e_1\), put \(u=t-R/c\) and \(F(u)=\int W(u+y_1/c,\mathbf y)\,d^3y\). The far-field cross component comes from \(\delta S_{23}=\partial_1(\partial_1^2+\partial_2^2)W\). After inserting the source at the retarded time, the transverse derivative integrates to zero in the coefficient of \(1/R\). Each fixed-source-time \(\partial_1\) becomes \(-c^{-1}\partial_u\) by integration by parts. With \(h_\times=h^{\mathrm{TT}}_{23}\),
\[
\delta h_\times=-\frac{4G}{c^7 R}F'''(u)+O(R^{-2}),\qquad
\delta h_+=O(R^{-2}).
\]
Compact \(F\) has \(F'''\equiv 0\) exactly when \(F\equiv 0\). This leaves the choice and calibration of \(W\) to the source dynamics. [Thorne, §V.A](https://doi.org/10.1103/RevModPhys.52.299)

The replay uses \(c=1\) and \(W(t,\mathbf y)=\phi(t-y_1)\prod_i\phi(y_i)\), with \(\phi(s)=(1-s^2)^8\) for \(|s|<1\) and zero otherwise. Here \(F(u)=M^3\phi(u)\) and \(M=\int\phi(s)\,ds\). Write \(I_R\) for \(R\) times the retarded \(\delta S_{23}\) integral before the \(4G\) normalization. Expanding the distance and the retarded time through first order gives
\[
I_R=-M^3\phi'''(u)+\frac{M^3}{R}\left[-2\phi''(u)+\frac{\phi^{(4)}(u)}{19}\right]+O(R^{-2}).
\]
The correction uses \(\int s^2\phi(s)\,ds=M/19\). At \(u=1/8\), the analytic leading coefficient is \(-15.38868731\) and direct quadrature gives \(-15.33126746\) at \(R=160\). At \(u=0\), the leading term vanishes and a finite-radius term remains. At \(u=-9/8\), the retarded integral vanishes before the source reaches the observer. These are checks of the classical response to prescribed histories. Holding the three readouts fixed is a condition in the chosen apparatus frame, and a physical comparison needs an apparatus law that realizes the stress difference and fixes its scale.

Run **`python3 ch39-tracefree-retarded.py`** from this directory. It checks all stress conservation coefficients with the same shift representation as the Ward replay, then compares the full retarded kernel on two spatial grids with the analytic expansion and both zero controls.

## Signed comparison across preparations and orientations

At half pinching, the affine source means for two opposite local preparations differ by \(36/169\). Write their centered values as \(p\,18/169\), with \(p=\pm1\) and \(p=+1\) for the higher mean. For a candidate linear coupling, multiply the compact stress potential by this centered value and a common gain \(g\). Keep the detector location, polar axes, and phase reference fixed. In the second orientation, actively rotate the entire source by \(\pi/2\) about the sight line. The distance in the retarded kernel is unchanged after rotating the integration coordinates. In the fixed detector frame \(S_{23}\) becomes \(-S_{32}\). Thus the two retarded cross components have opposite signs, including the finite-radius harmonic-gauge component in this replay. The model requires a common calibrated transfer and a signed detector readout. [Scalar calibration](../world-operator-curvature-ensemble/README.md#best-single-copy-calibration-on-a-rank-two-support) · [Thorne, §V.A](https://doi.org/10.1103/RevModPhys.52.299)

For this trace-free stress difference, the retarded solution has \(\delta h_{0\mu}=0\). With \(x^0=ct\) and \(R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\cdots\), the observable linearized curvature in the fixed orthonormal frame is
\[
\delta R_{0203}=-\frac{1}{2c^2}\,\partial_t^2\delta h_{23}.
\]
It controls the corresponding component of relative acceleration in geodesic deviation, even at finite radius. The replay applies centered time differences at three step sizes to the same retarded integral. At \(u=1/8\), the two orientations give approximately \(-443.40731\) and \(443.40731\) for \(R\delta R_{0203}/(4G)\) when \(c=1\) and the centered source coefficient is set to one. The physical template may include the independently measured transfer from this tide to the detector.

Let \(Y_{pr}\) be the signed detector readout and \(X_{pr}\) the predicted template for unit gain, with \(r=\pm1\) encoding the two orientations. Allow a preparation-only offset \(b_p\), an orientation-only offset \(c_r\), and errors \(|e_{pr}|\le \epsilon_{pr}\), with \(\epsilon_{pr}\ge0\). Define \(D(Z)=Z_{++}-Z_{+-}-Z_{-+}+Z_{--}\) and \(B=\sum_{pr}\epsilon_{pr}\). The exact consistency test for \(Y_{pr}=b_p+c_r+gX_{pr}+e_{pr}\) is
\[
|D(Y)-gD(X)|\le B .
\]
Both offsets vanish under \(D\). Conversely, when \(B>0\) assign \(e_{pr}=pr\,\epsilon_{pr}[D(Y)-gD(X)]/B\). The remaining table has zero alternating sum and decomposes into a row plus a column. When \(B=0\), consistency forces the alternating residual to be zero and one can take all errors zero. Hence the feasible gain interval has center \(D(Y)/D(X)\) and radius \(B/|D(X)|\) for \(D(X)\ne0\). If \(D(X)=0\), the bound accepts all gains or excludes all gains. This uses the interaction contrast of a two-level factorial design. [NIST factorial design](https://itl.nist.gov/div898/handbook/pri/section3/pri3331.htm)

The replay checks reversal at \(R=40\), the exact early-time zero at \(u=-9/8\), and a nonzero finite-radius response at \(u=0\), where the leading far-field coefficient vanishes. It then uses a template normalized to unit signed response and unequal rational bounds to obtain the gain interval \([551/1200,889/1200]\), with witnesses at both endpoints. An unreceived ensemble label has equal scalar means across the rows, so it gives \(D(X)=0\) under the same local device and response kernel. A joint preparation–orientation disturbance proportional to \(pr\) has the same sign pattern as the signal. Independent controls must bound that disturbance to infer a gravitational gain. The replay prescribes the stress response and uses simulated detector values.

Run **`python3 ch39-signed-rotation-contrast.py`** from this directory.

## Gain with time-dependent drift

Use the signed four-cell contrast divided by four at each of several pulse phases. Let \(y_i\) be this reduced measurement, \(x_i\) its independently specified template for unit gain, \(t_i\) the registered drift time, and \(b_i\) the sum of the four absolute error bounds divided by four. Suppose \(y_i=gx_i+d(t_i)+e_i\), with \(|e_i|\le b_i\) and one common drift satisfying \(|d(s)-d(t)|\le L|s-t|\) for a calibrated \(L\ge0\). Then the exact feasible gain set is given by
\[
\big|(y_i-y_j)-g(x_i-x_j)\big|\le b_i+b_j+L|t_i-t_j|\quad\text{for every }i,j .
\]
The forward implication adds the two residual budgets and the drift bound. For the converse put \(r_i=y_i-gx_i\) and choose \(d(t)=\max_j(r_j-b_j-L|t-t_j|)\). The cone based at \(t_i\) gives \(d(t_i)\ge r_i-b_i\), and the pairwise inequalities give \(d(t_i)\le r_i+b_i\). Every cone and their maximum have Lipschitz constant at most \(L\). Coincident observations give a constraint with zero drift allowance. This is a real-interval Lipschitz selection applied to the reduced measurements. [Shvartsman, Proposition 2.9](https://arxiv.org/abs/2306.14042)

At \(R=40\) the retarded times \(-9/8,\ 1/8,\ 11/8\) have equal spacing and sample three phases of the compact profile. Its extra transverse delay lies in \([0,1/(R-1)]\), so the early and late tide are exactly zero throughout the finite difference stencil. The middle tide is nonzero and reverses with the source orientation. Normalize that model template to \(x=(0,1,0)\) for the synthetic inference fixture, and use \(t=(0,1,2)\) with one drift unit per phase interval in this fixture. The readings \(y=(1,4,2)\), bounds \((1/10,1/5,3/10)\), and \(L=1/2\) yield \([11/5,3]\). The replay reconstructs compatible four-cell readings at both endpoints. Zero gain becomes compatible exactly when the assumed drift bound reaches \(27/10\). A single window leaves every gain feasible, and conflicting readings of the same template at the same time can exclude every gain.

In a device, the time used for drift must come from the actual acquisition sequence. A repeated pulse phase does not guarantee identical apparatus conditions. The raw four settings must be registered to that phase and their acquisition skew accounted for in the error bounds. Before using the test, a matched control or other independent calibration must bound the nuisance in the alternating contrast over the signal window. The simulated zeros arise from the specified compact retarded source.

Run **`python3 ch39-tidal-gain-with-drift.py`** from this directory.

## Detector laws for a single-bit feedback model

Take the eight-slot coordinate measurement at half pinching and retain only its calibrated binary outcome \(B\in\{0,1\}\) as the actuator input. Projecting onto slot \(i\) and tossing the corresponding biased coin is a local quantum instrument with Kraus operators \(\sqrt{\Pr(B=b\mid i)}P_i\), where \(P_i\) is the slot projector. Summing over both coin values and all slots gives a trace-preserving operation. The retained bit has click probabilities \(p_H=1743/2704\) and \(p_L=1167/2704\) for the two local preparations. [Eight-slot calibration](../world-operator-curvature-ensemble/README.md#a-nonconstant-single-copy-response)

Start the actuator after the record at \((t,\mathbf x)=(0,\mathbf0)\). In the \(c=1\) fixture use the conserved stress above with potential \((B-p_0)W(t-4,\mathbf x)\), where \(p_0=(p_H+p_L)/2\). The support satisfies \(t\ge2\) and \(|\mathbf x|\le\sqrt{3}\), so it lies in the future cone of the record. Each branch has zero stress divergence and trace, and keeps the energy and momentum densities fixed in the common apparatus frame. With no incoming wave, both retarded tides vanish before arrival. At the sampled pulse they give about \(238.59380\) for \(B=0\) and \(-204.81351\) for \(B=1\) in the normalization \(R\delta R_{0203}/(4G)\). Their mixture reproduces the mean response to \(p-p_0\) for a preparation of click probability \(p\).

Suppose each detector bin has a common conditional law \(Q_b\) at a given \(B=b\) across the two preparations. This permits nonlinear response and branch-dependent noise. The observed laws are \(P_j=(1-p_j)Q_0+p_jQ_1\) for \(j=H,L\). Their total variation distance is \((p_H-p_L)\operatorname{TV}(Q_1,Q_0)\), hence at most \(36/169\), with equality for disjoint branch laws. An exact test for any detector event \(A\) is
\[
\frac{961}{1537} P_L(A)\ \le\ P_H(A)\ \le\ \frac{581}{389} P_L(A).
\]
For binned laws, it suffices to check each bin. Solving the two mixture equations gives
\[
Q_0=\frac{p_H P_L-p_L P_H}{p_H-p_L},\qquad
Q_1=\frac{(1-p_L)P_H-(1-p_H)P_L}{p_H-p_L}.
\]
The bounds say that both recovered vectors have nonnegative coordinates. Normalization of \(P_H\) and \(P_L\) makes them probability laws. This is the finite detector outcome test for a stochastic postprocessing of the bit. [Blackwell](https://doi.org/10.1214/aoms/1177729032)

In the replay, noiseless bins that resolve the two tide signs attain the total variation bound. A rare-bin pair with probabilities \(1/100\) and \(2/100\) has total variation \(1/100\) for its two-bin laws and violates the upper likelihood-ratio bound. Another control issues actuator commands drawn independently of the bit and preparation. Under common reset and response, both preparations must then produce the same detector law at fixed command. These tests address mediation by the retained bit under the stated common-channel conditions. The stress actuation and detector response are inputs to the effective model, and other inputs to the actuator require separate controls.

Run **`python3 ch39-single-bit-retarded-feedback.py`** from this directory.

## Uncertain click calibration and finite counts

Let the high and low click rates be ordered. Suppose their calibrated intervals allow the extreme pair \(p_L=c,\ p_H=b\), with \(0\le c<b\le1\). The detector laws explainable by some allowed rates are exactly those explainable at \((c,b)\). To see this, for any allowed rates put \(q(r)=p_L+(p_H-p_L)(r-c)/(b-c)\). The endpoint values \(q(0),q(1)\) lie in \([0,1]\). They define a common random conversion of the incoming bit that sends the extreme click rates to the chosen rates. Composing the conversion with the detector channel reproduces the same laws. Conversely the extreme pair is itself allowed. Thus one common endpoint pair tests all detector bins, including cases with \(c=0\) or \(b=1\). [Blackwell](https://doi.org/10.1214/aoms/1177729032)

For one detector event \(A\) specified before collecting data, write \(L_H\) for a lower confidence bound on \(P_H(A)\), \(U_L\) for an upper bound on \(P_L(A)\), \(b\) for an upper bound on \(p_H\), and \(c\) for a lower bound on \(p_L\). The condition \(cL_H>bU_L\) excludes the entire ordered single-bit model on the event that all four bounds hold. Use fixed sample sizes and a binomial model within each acquisition group. Four one-sided binomial bounds with error \(1/80\) give at least 95% simultaneous coverage by the union bound, without assuming independence between the four bounds. Testing additional bins or both inequality directions requires a simultaneous bound valid for the larger family. [Clopper and Pearson](https://doi.org/10.1093/biomet/26.4.404)

| Synthetic acquisition | Count | Certified bound |
| --- | --- | --- |
| High preparation, click | \(6446/10000\) | Upper \(33/50\) |
| Low preparation, click | \(4316/10000\) | Lower \(83/200\) |
| High preparation, detector event | \(800/40000\) | Lower \(91/5000\) |
| Low preparation, detector event | \(400/40000\) | Upper \(227/20000\) |

The script certifies the four binomial tails at these rational bounds by exact integer arithmetic. The exclusion margin \(L_H-(b/c)U_L=31/207500\) is positive. A separate two-bin fixture is compatible at the calibrated extremes and incompatible at the nominal click rates, so calibration uncertainty can change the decision. For apparatus use, the counts must respect the fixed event, reset and common conditional response assumptions of the single-bit comparison. The table provides a synthetic rejection fixture for that protocol.

Run **`python3 ch39-binary-calibration-confidence.py`** from this directory.

## Distance to the calibrated binary channel

Fix the low-preparation detector law \(L\) and let \(H\) be the high-preparation law to compare. At the calibrated endpoints \(0\le c<b\le1\), a candidate high law \(V\) is compatible exactly when it has unit mass and lies between the coordinate bounds
\[
\ell_i=\frac{1-b}{1-c}L_i,\qquad
u_i=\begin{cases}(b/c)L_i&c>0,\\1&c=0.\end{cases}
\]
These bounds come from the shared binary channel above. The low law \(L\) itself is feasible. The distance to this set in total variation is
\[
\min_V \operatorname{TV}(H,V)=\max\!\left\{\sum_i(H_i-u_i)_+,\ \sum_i(\ell_i-H_i)_+\right\}.
\]
The two sums are respectively lower bounds on the mass any compatible law must remove from \(H\) and add to \(H\). Clip each coordinate into its interval and restore unit mass. If mass needs to be added, the coordinates clipped to their upper bounds have no room, so the removed mass stays equal to the first sum. If mass needs to be removed, the coordinates clipped to their lower bounds cannot be lowered, so the added mass stays equal to the second sum. Feasibility of \(L\) guarantees capacity in either direction. The restored law attains the bound and yields valid branch laws on inversion.

The replay checks both click-rate endpoints and compares the constructive projection against exact three-bin enumeration. The grid contains a minimizer because splitting each coordinate interval at \(H_i\) makes the objective linear on each part. At a vertex of a part intersected with the unit-mass plane, all but at most one coordinate are interval endpoints. The remaining coordinate is one minus their sum. The four-bin fixture has an exact distance of \(3/20\) from excess in two bins.

The preceding finite-count certificate also bounds the distance for the true detector laws with at least 95% simultaneous coverage under its stated sampling assumptions. Any compatible high law with the true low law fixed has \(V(A)\le(b/c)P_L(A)\) for the prespecified event \(A\). Thus \(P_H(A)-V(A)\ge L_H-(b/c)U_L=31/207500\) when the four confidence bounds hold. The population replay uses synthetic detector laws to check the model distance. The finite-count bound measures departure from the common binary-channel assumption and leaves its physical cause undetermined.

A separate apparatus calibration could bound the change in each conditional detector law when running the same forced command in both preparation groups. If the calibration transfers to the record-driven trials, the high law moves by at most the two branch bounds averaged with the high click probability. For an interval of possible high click rates, the larger endpoint average is a valid comparison budget. A distance lower bound above that budget excludes the retained-bit model with the calibrated drift.

Run **`python3 ch39-binary-law-projection.py`** from this directory.

## Forced-command calibration for a threshold event

Fix \(A=\{X>\theta\}\). At each forced command \(s\in\{0,1\}\), pair the detector readouts \(X_L,X_H\) from the two preparations. The pairing must have the correct two forced-command marginals. Applying it to the record-driven experiment also requires those marginals to equal the natural detector laws conditioned on bit \(s\), with the same response protocol and reset.

For a prespecified displacement allowance \(a\ge0\), count a pair when \(X_L\le\theta\) and either \(\theta-a<X_L\) or \(|X_H-X_L|>a\). An upward crossing \(X_L\le\theta<X_H\) is counted. The resulting probability bounds the high-minus-low difference in event probabilities at the fixed command. For a fixed set of flagged trials, the bound is attained over the class of allowed shifted readings. Increase the reference by \(a\) on unflagged trials and keep flagged readings above the threshold. A point mass at \(\theta\) can cross with probability one for arbitrarily small positive \(a\). A flagged trial can contribute to the bound while its actual pair stays below the threshold.

Let \(\epsilon_0,\epsilon_1\) bound the two bad-pair probabilities. Write \(0<c\le p_L\le p_H\le b\) for the click calibration. Use the low-preparation conditional laws as the reference. The high-preparation threshold probability exceeds the reference mixture by at most \((1-p_H)\epsilon_0+p_H\epsilon_1\). The reference mixture is bounded above by \((b/c)P_L(A)\). In this replay \(\epsilon_1\ge\epsilon_0\), so the largest allowed crossing budget is \((1-b)\epsilon_0+b\epsilon_1\). The robust exclusion condition is
\[
L_H-(b/c)U_L>(1-b)\epsilon_0+b\epsilon_1 .
\]

The preceding four synthetic count bounds still pass with one-sided error \(1/120\). Two additional synthetic groups each have zero bad pairs in 50,000 trials. The exact binomial upper bounds are \(\epsilon_0=1/10000\) and \(\epsilon_1=3/25000\). Six bounds at error \(1/120\) give at least 95% simultaneous coverage by the union bound under the fixed-size binomial model within each group. Independence between the six bounds is unnecessary. At \(b=33/50\), the crossing allowance is \(283/2500000\). The previous margin \(31/207500\) exceeds it. These counts test a directional exclusion for the specified threshold and matched-pair calibration protocol.

Run **`python3 ch39-forced-command-crossing.py`** from this directory.

## Tidal samples with acquisition jitter

Let \(J_R=R\,\delta R_{0203}/(4G)=-I_R''/2\) in units \(c=1\), with the same compact source and retarded kernel. Use the score \(Z=\sum_iw_iJ_R(u_i)\) at nominal retarded times \(u_i\) with signed weights \(w_i\). A shared delay field \(\Delta(\mathbf x)\) changes the source argument at each tap from \(u_i-\mathrm{delay}(\mathbf x)\) to \(u_i-\mathrm{delay}(\mathbf x)-\Delta(\mathbf x)\). For \(|\Delta(\mathbf x)|\le\eta\), apply the first derivative bound on the segment between the two arguments at each source point. Integrating the bound and summing with \(|w_i|\) gives \(a=K\eta\sum_i|w_i|\), where \(K\) is the integrated derivative envelope below. This estimate also permits a separate bounded shift at each tap.

A constant delay also represents a time translation of the conserved source. A spatially varying delay here models a timing or path error when evaluating the integral. Applied to the stress as a new source, such a delay generally introduces extra spatial terms in its divergence and can violate the Ward identity.

The bump \(\phi\) is \(C^7\). At \(R>1\) the retarded kernel is bounded on the source cube, so time differentiation under the integral gives \(I_R''\) and \(I_R'''\). In the source expression for \(\partial_t^m S_{23}\), the derivatives of \(\phi(u-\mathrm{delay})\) run from order \(m\) to \(m+3\). Bound each factored polynomial term \(c\,s^\ell(1-s^2)^r\) by \(|c|q^\ell\) when \(|s|\le q\le1\). Use \(q=1\) for the spatial factors. With \(R=40\), \(u=(3/32,1/8,5/32)\), and \(\eta=10^{-6}\), the delay is in \([0,1/39]\) and the jittered bump argument has magnitude below \(1/6\). The product rule gives \(|\partial_t^3 S_{23}|\le198544640/81\) on this range. The cube has volume \(8\) and \(R/|R e_1-\mathbf x|\le R/(R-1)\). Including the tidal factor \(1/2\) gives \(K=31767142400/3159\). The same bound applies to the midpoint sum in exact arithmetic because its weights sum to the cube volume. For \(w=(1/2,-1,1/3)\), \(a=109199552/5923125\).

The two jittered support-control intervals centered at \(u=-9/8\) and \(u=11/8\) give exact zero for the tide and its time derivative. At \(R=40\), midpoint grids with \(20^3\) and \(28^3\) nodes give nominal scores \(97.93227343\) and \(97.93232998\). A common constant delay translates every tap time by its negative. The replay checks this identity and applies one field with delays \(+\eta\) for \(x_1\ge0\) and \(-\eta\) for \(x_1<0\) to all three taps. The largest change at the eight separate tap-shift corners on the coarser grid is \(0.00420715\). These are floating-point quadrature checks. The analytic allowance covers the continuum and the exact midpoint model. A numerical implementation must account for its own roundoff and for quadrature error when comparing with the continuum.

For a continuum nonzero check at a finite radius, write \(C_m\) for the pointwise bound on \(|\partial_t^m S_{23}|\) from the factored terms. Since \(\left||R e_1-\mathbf x|-R\right|\le\sqrt3<2\) and the delay is at most \(1/(R-1)\), the difference of a finite-radius tide from its far-field value is at most \(4(2C_2+C_3)/(R-1)\) at these phases. The factor \(2C_2\) bounds the change in the kernel amplitude and \(C_3\) bounds the time shift. The far-field tide is \(M^3\phi^{(5)}(u)/2\), where \(M=\int\phi\). Exact rational evaluation gives a far-field score above \(98\). At \(R=10^6\), the sum of the three radius errors weighted by \(|w_i|\) is below \(23\), so the continuum score exceeds \(75\) at that radius.

For a strict event \(Z>\theta\), the jitter allowance gives the preceding crossing strip \(\theta-a<Z_{\rm nominal}\le\theta\). The replay checks an upward crossing inside the strip and probes both sides of its open endpoint. A probability bound on crossings requires separate evidence about the distribution of nominal scores in the strip and the rate of timing faults.

Run **`python3 ch39-retarded-tidal-jitter.py`** from this directory.

## Continuum certificate for a shared time shift at \(R=40\)

For the same source and taps, put \(Z(h)=\sum_iw_i J_{40}(u_i+h)\) for one shift \(h\) shared by every source point and every tap. The continuum values satisfy
\[
97.932333828348<Z(0)<97.932333828350,\qquad
276.02<Z'(h)<276.04\quad (|h|\le10^{-6}).
\]
Thus the signed score changes by at most \(0.00027604\). A constant delay \(+\Delta\) corresponds to \(h=-\Delta\). Since the phase slope is strictly positive throughout the certified interval, a positive common delay lowers the score by at least \(276.02\Delta\). Starting at or below a strict upper threshold, that delay alone cannot produce an upward crossing. The bound uses the cancellation between signed tap derivatives and applies to this common shift. Spatially varying delays and separately shifted taps have the derivative-envelope bound above.

Write \(a=R-x_1\), \(r=x_2^2+x_3^2\), and \(s=r/a^2\). The extra retardation is \(\delta=a(\sqrt{1+s}-1)\), and the distance factor is \(R/d=(R/a)(1+s)^{-1/2}\). Every source time argument for these shifted taps stays inside the polynomial bump. Taylor expansion of its temporal factors in \(-\delta\) is therefore finite and exact. For each retardation power \(k\), use the identity
\[
\frac{R\delta^k}{d}=R a^{k-1}\sum_{j=0}^k(-1)^{k-j}\binom{k}{j}(1+s)^{(j-1)/2}.
\]
Truncate the binomial series after \(s^{16}\). The series of every term has successive absolute-term ratio at most \(s_{\max}=2/39^2\) from the first omitted term onward. Hence the absolute remainder is bounded by the first omitted term at \(s_{\max}\) divided by \(1-s_{\max}\), with the prefactors bounded over the cube. The combined series begins at \(s^k\). For each retained \(s^n\), expand \(a^{-p}=R^{-p}(1-x_1/R)^{-p}\), where \(p=2n+1-k\). Truncate after degree \(14\) in \(x_1/R\). At that cutoff the first omitted coefficient is \(\binom{p+14}{15}\), and the subsequent absolute-term ratios at \(|x_1|\le 1\) are bounded by \((p+15)/(16R)\). The resulting remainder uses a second geometric bound.

The retained terms are polynomials in the three source coordinates. Integrate their products with the spatial bumps exactly, moving spatial derivatives to monomials by integration by parts. Bump moments follow the beta-integral recurrence. For the kernel remainders, bound each other factor by the absolute sum of its polynomial coefficients on the relevant argument interval. This gives a uniform error bound for the signed score and its first derivative. The integrated polynomial gives the derivative variation on \(|h|\le10^{-6}\) by an exact Taylor sum at \(h=0\). All interval comparisons use rational arithmetic. The printed decimal approximations of the centers and error radii summarize those comparisons.

Run **`python3 ch39-retarded-continuum-certificate.py`** from this directory.

## Continuum bounds for a shared spatial timing field at \(R=40\)

At a source point \(\mathbf x\), add a measurable argument shift \(h(\mathbf x)\) to the retarded time of every tap. The shifts may differ between source points, with \(|h|\le\eta=10^{-6}\). Write \(K(\mathbf x)\) for the first derivative of the signed tidal integrand with respect to this shared argument. With \(d=|R e_1-\mathbf x|\) and \(\delta=d-(R-x_1)\), it is
\[
K(\mathbf x)=-\frac{R}{2d}\sum_i w_i\,\partial_t^3 S_{23}(u_i+x_1-\delta,\mathbf x).
\]
The linearized change is \(\int Kh\) and its maximum absolute value is \(\eta N\), where \(N=\int|K|\). The field \(\eta\,\operatorname{sgn}K\) attains the linearized maximum. These fields describe sampling or path uncertainty in the retarded integral. Applying a spatially varying shift as a change to the source would require a new check of stress conservation.

For the same source and taps, the replay certifies \(1159.31<N<1259.40\). It keeps the signed sum of temporal derivatives at each source point before taking absolute bounds. Expand the temporal factors through delay order six. Keep transverse degree six and axial degree eight in the kernel expansion above. Taylor's theorem and the two kernel tail estimates give a polynomial \(P\) with \(\int |K-P|<0.08113\). The delayed time arguments remain inside \(0<s<1/6\) for the entire shift range. The spatial factors of \(P\) contain a common nonnegative weight \(W=(1-x_1^2)^5(1-x_2^2)^6(1-x_3^2)^8\), so \(P=WQ\) for a polynomial \(Q\).

For each of sixteen equally spaced axial slabs \(D\), exact integration gives
\[
\left|\int_D P\right|\le\int_D|P|
\le\sqrt{\left(\int_D W\right)\left(\int_D W Q^2\right)}.
\]
The script adds these lower and upper bounds, rounds the square roots upward with integer arithmetic, and includes the \(L^1\) approximation error. The field \(h=\eta\,\operatorname{sgn}(\int_D P)\) on each slab also witnesses the stated lower bound for the linear change, after allowing for \(\int |K-P|\).

For finite shifts, Taylor's theorem bounds the absolute nonlinear remainder by \(M\eta^2/2\). Here a uniform bound on \(|\partial_t^4S_{23}|\) over the shifted segments gives \(M\) after multiplication by \(4R\sum_i|w_i|/(R-1)\). The factor \(4\) includes cube volume and the tidal factor \(1/2\). The remainder is below \(0.00007572\). Adding it to the upper bound and subtracting it for the slab witness gives a worst-case absolute score change strictly between \(0.00108359\) and \(0.00133512\).

Run **`python3 ch39-retarded-spatial-jitter.py`** from this directory.

## A sheared stress potential and a timing-only comparison

Replace the compact potential by \(W_\epsilon(t,\mathbf x)=\phi(t-(1+\epsilon)x_1)\prod_i\phi(x_i)\) and apply the same stress operator. In pulled-back coordinates \(t'=t-\epsilon x_1\), the physical longitudinal derivative becomes \(\widetilde D_1=D_1-\epsilon D_t\). The other spatial derivatives keep their form. Building the stress with these commuting derivatives preserves symmetry, trace zero, and all three Ward divergences. In the cross component, the coefficients multiplying \(f',f'',f'''\) from the longitudinal chain rule acquire factors \(1+\epsilon,(1+\epsilon)^2,(1+\epsilon)^3\), respectively. Here \(f=\phi(t-(1+\epsilon)x_1)\), and its primes differentiate the bump argument.

A timing-only comparison applies the time shift to the already formed baseline stress. If interpreted as a source, it has the Ward residual \(-\epsilon D_t S_{13}\) in the third spatial column. In the pulled-back coordinates this equals \(+\epsilon D_tD_2(D_1^2+D_2^2)W\), since \(S_{13}=-D_2(D_1^2+D_2^2)W\) for the baseline. At \((t,x_1,x_2,x_3)=(1/4,0,1/2,0)\) and \(\epsilon=1/1000\), it is exactly \(-11279835225/137438953472\). The timing-only score uses this prescription as a sampling model.

At \(R=40\), the signed taps above probe the same retarded argument \(u-\delta-\epsilon x_1\) in both models. Exact interval evaluation gives the following normalized scores when \(\epsilon=1/1000\).

| Model | Lower bound | Upper bound |
| --- | ---: | ---: |
| Conserved sheared potential | \(97.931772526706\) | \(97.931772526710\) |
| Timing-only samples | \(97.638124171773\) | \(97.638124171777\) |

The threshold \(97.8\) lies between the two intervals. To certify the integrals, expand each temporal bump polynomial in \(-(\delta+\epsilon x_1)\). Each power expands into products \(\delta^j x_1^{k-j}\), so the existing finite-radius kernel expansion and remainder bounds apply after multiplying by the axial monomial. The chain-rule factors distinguish the two exact sums. Separate midpoint evaluations agree with the interval centers to within \(10^{-5}\). Exact support checks give zero in both the early and late control windows. At zero shear both calculations return the baseline interval. An added constant delay translates the retarded time for both the unsheared and the sheared source. For a record at \((0,\mathbf 0)\), delaying the sheared source by four time units puts its support entirely in the future cone. On the source cube, the earliest possible time is \(2-|\epsilon|>\sqrt3\) at the stated shear and the largest spatial radius is \(\sqrt3\).

Run **`python3 ch39-retarded-potential-shear.py`** from this directory.

## Two tidal samples separate shear and a common phase shift

Use the conserved potential shear from the preceding experiment. At \(R=40\), sample the normalized continuum tide at nominal phases \((u_1,u_2)=(1/32,25/64)\). Write \(Y_j(\epsilon,h)=J_{40,\epsilon}(u_j+h)\) for a common phase offset \(h\). Use the same time normalization as in the retarded replay and the readout normalization \(R\delta R_{0203}/(4G)\). The Jacobian with columns \((\epsilon,h)\) at the origin is approximately
\[
\begin{pmatrix}
5.554919913 & -4205.072162907\\
-4.999782937 & 3789.785751464
\end{pmatrix}.
\]
Rational interval arithmetic gives \(27.50828<\det DY(0,0)<27.50830\).

To enclose the exact parameter coefficients, expand the temporal bump factors in \(h-\delta-\epsilon x_1\) and multiply by the finite chain-rule polynomials in \(1+\epsilon\). Inside the parameter box \(|\epsilon|,|h|\le10^{-3}\), every time argument stays inside the polynomial bump. Each monomial uses an integral of \(\delta^k x_1^p R/d\) against spatial derivatives of the bump. The existing finite-radius kernel expansion evaluates these moments with a rigorous remainder using \(|x_1|^p\le1\). This provides a rational center and error for each coefficient of the two exact reading polynomials. Differentiating the finite polynomials propagates the coefficient bounds to the Jacobian.

The rational contrast \(C=Y_2-qY_1\) with \(q=-901241549/10^9\) gives \(|\partial_h C(0,0)|<3\times10^{-6}\). For the narrower timing range \(|h|\le10^{-4}\), the certified contrast intervals for \(\epsilon=0\) and \(\epsilon=10^{-3}\) are separated by more than \(4.49\times10^{-6}\). A threshold at \(C=-99.8737335\) still distinguishes them when each normalized reading has absolute error at most \(10^{-6}\). Each interval allows its own value of the common offset.

For the full box \(|\epsilon|,|h|\le10^{-3}\), use both readings. The derivative bounds for \((Y_1,C)\) give a determinant between \(6.17\) and \(48.93\) for any matrix with entries in those bounds. Differences between two parameter points are given by the Jacobian averaged along the segment joining them, and this average stays within the same entry bounds. The two raw readings therefore identify \((\epsilon,h)\) throughout the box. Cramer's rule bounds the raw maximum-norm distance between the \(\epsilon=0\) and \(\epsilon=10^{-3}\) reading sets below by \(7.7\times10^{-7}\), even when the common offsets differ. Both sets remain distinguishable with componentwise absolute error at most \(3\times10^{-7}\) in the normalized readings. These tolerances assume the stated source and a fixed calibrated detector gain.

Run **`python3 ch39-retarded-shear-phase.py`** from this directory.

## Three tidal samples with unknown common detector gain

Keep the conserved shear at \(R=40\), and take readings \(Y_j\) at the nominal phases \((-5/16,7/16,-1/8)\) with the common phase offset \(h\). The underlying normalized reading is \(R\delta R_{0203}/(4G)\). In the box \(0\le\epsilon\le10^{-3}\), \(|h|\le10^{-3}\), the reference reading \(D=Y_0\) exceeds \(265\). The noiseless ratios \(r_j=Y_j/D\) remove an unknown positive gain shared by the three readings.

For the interval calculation, replace the second ratio by \(C=r_2-qr_1\) with \(q=-10.3032629\). Use the derivative columns \((\partial_\epsilon+\kappa\partial_h,\partial_h)\) with \(\kappa=0.001723652\). These constant row and column operations have determinant one. For each derivative of \(P/D\), form \(D\,\partial P-P\,\partial D\) as a signed polynomial before dividing its enclosure by \(D^2\). The replay also subtracts the central derivative times \(D^2\) inside this polynomial, retaining the common denominator contribution. It evaluates the polynomials around \(\epsilon=1/2000\). Terms through total degree three and rational bounds on the remaining terms and coefficient errors enclose each entry.

Every matrix in the resulting entry intervals has determinant between \(0.0002388\) and \(0.07777\). The gradients averaged along a segment in the parameter box obey those same entry intervals. In the transformed columns they act on \((\Delta\epsilon,\Delta h-\kappa\Delta\epsilon)\). Hence the ratios identify \((\epsilon,h)\) throughout the box, and the noiseless reference reading then gives the common gain. Cramer's rule gives a maximum-norm distance exceeding \(6.88\times10^{-9}\) between the ratio sets at \(\epsilon=0\) and \(\epsilon=10^{-3}\), allowing their phase offsets to differ.

For additive errors in the three measured values \(gY_j\), take \(g\ge 1/2\) in these normalized detector units and absolute error at most \(\sigma=1.5\times10^{-7}\) per reading. With \(D_{\min}\) the certified reference lower bound and \(r_{\max}\) the certified ratio magnitude bound, the ratio error is at most \(\sigma(1+r_{\max})/(g_{\min}D_{\min}-\sigma)\). The replay checks this denominator is positive and that twice the ratio error is below the set separation. The claim assumes a common gain within each group of three samples and applies to bounded reading errors under the prescribed source and phase model.

Run **`python3 ch39-retarded-unknown-gain.py`** from this directory.

## Common positive energy for the conserved stress pair

At each point of the flat background take \(T_\pm^{00}=\rho(\mathbf x)\), \(T_\pm^{0i}=0\), and \(T_\pm^{ij}=\pm S_{ij}\), with \(S\) the conserved stress from the sheared potential above. The common density is static, so its divergence vanishes independently. The two branches obey the dominant energy condition exactly when \(\rho\ge\|S\|_{\mathrm{op}}\). Diagonalizing the symmetric spatial stress gives the usual type-I bounds \(\rho\ge |p_i|\) for each principal pressure \(p_i\). For either stress sign the same density also ensures the weak energy condition. [Maeda and Martínez, Proposition 5](https://doi.org/10.1093/ptep/ptaa009)

Let \(\rho=A\prod_i(1-x_i^2)_+^5\). Every spatial derivative of the potential has at most order three in each variable. In a derivative of the spatial bump, each factor of \(1-x_i^2\) therefore retains exponent at least five. After removing the density profile, bound each remaining monomial \(|x|^\ell(1-x^2)^r\) on \([-1,1]\). For positive \(\ell,r\), its squared maximum is \((\ell/(\ell+2r))^\ell(2r/(\ell+2r))^{2r}\). The replay takes an outward rational square-root bound and uses the cubic stress symbols and the longitudinal chain factors to bound every entry. For \(|\epsilon|\le1/1000\), the three row sums divided by the profile are bounded by \(4740\), \(5836\), and \(8160\). Their maximum bounds the operator norm because \(S\) is symmetric. Thus \(A=8160\) suffices on the whole cube, including its boundary where the stress and density vanish.

A single rational control gives a lower bound on the least possible \(A\) for this profile. At \(\epsilon=1/1000\), \(\mathbf x=(3/4,0,0)\), and temporal bump argument \(-1/4\), exact evaluation gives \(|S_{23}|/\prod_i(1-x_i^2)^5=2490661981220829381/2748779069440000>906\). The norm of the full stress is at least the magnitude of this entry.

In linearized gravity with the same boundary condition for both branches, the static source contribution cancels in the branch difference. It also has zero cross tide on the \(x_1\) axis by itself. Its mixed tidal kernel on that axis is proportional to \(x_2x_3/|R e_1-\mathbf x|^5\), which changes sign under \(x_2\mapsto-x_2\) while the density and domain are invariant. For \(R=40\), \(u=-5/16\), and \(\epsilon=1/1000\), the earlier continuum certificate gives a normalized branch contrast strictly between \(538.80270109908\) and \(538.80270109910\). The replay checks the static reflection and compares the completed branch values by midpoint quadrature. The density and both stresses can be rescaled together to set the overall perturbation amplitude. This is a flat-background conserved source model with a compatible energy condition. It leaves the matter dynamics and the nonlinear Einstein solution open.

Run **`python3 ch39-retarded-dominant-energy.py`** from this directory.

## Collisionless streams with traveling shear on a flat torus

Use a flat spatial three-torus with coordinate period \(2\pi\) and set the speed of light to one. Take four streams with velocities \((c,sa,ra)\), \(s,r\in\{-1,1\}\), where \(c=a=1/3\). For command \(q\in\{-1,1\}\), give them lab energy densities \((1+qsr\cos(x_1-ct))/4\). Add a fifth stream of constant lab energy density one and velocity \((-c,0,0)\). The streams are nonnegative and timelike. For a stream of fixed momentum, its lab energy density is its particle number density times a constant particle energy, so each density obeys the same free transport equation. The active densities are constant along their stream trajectories. The resulting stress has the dominant energy condition because it sums positive particle stress tensors. [Andréasson, The Einstein–Vlasov System](https://arxiv.org/abs/1106.1367)

Each stream contributes \(w(1,\mathbf v)^\mu(1,\mathbf v)^\nu\) with lab energy density \(w\). In both commands the sum gives \(T^{00}=2\), \(T^{0i}=0\), and \((T^{11},T^{22},T^{33})=(2,1,1)/9\). The \(23\) and \(32\) entries are \(q\cos(x_1-t/3)/9\), and the remaining off-diagonal entries vanish. The branch difference thus has zero density, flux, trace, and spatial Fourier mean. A mode with wave vector along \(x_1\) has both stress indices transverse to the wave vector.

In the linearized comparison the normalized metric difference \(H=\Delta h_{23}/(16\pi G)\) solves
\[
(\partial_t^2-\partial_1^2)H=\tfrac29\cos(x_1-t/3).
\]
A particular solution is \(H=\tfrac14\cos(x_1-t/3)\). Adding \(-\tfrac16\cos(x_1-t)-\tfrac1{12}\cos(x_1+t)\) gives the solution with zero field and time derivative at \(t=0\). The two choices give normalized cross tide \(\Delta R_{0203}/(16\pi G)=-\partial_t^2H/2\) equal to \(1/72\) and \(-1/9\), respectively, at \(t=x_1=0\). These are prescriptions for the difference field. The common positive density is an external background for this comparison. Its nonzero spatial integral would enter the linearized Hamiltonian constraint for the individual metrics. The spatial derivative terms in that constraint integrate to zero on the flat torus.

At a point, streams with nonnegative lab weights, rest-frame flux zero and speeds at most \(v_*\in(0,1)\) give a spatial stress \(P\) that is positive semidefinite with \(\operatorname{tr}P\le\rho v_*^2\). Conversely, diagonalize such a \(P\). For eigenvalue \(p_i\) and unit eigenvector \(e_i\), put streams at velocities \(\pm v_*e_i\) with energy weight \(p_i/(2v_*^2)\) each. A zero-velocity stream carries the remaining energy \(\rho-\operatorname{tr}P/v_*^2\). The replay checks a rational rotated frame that attains the trace bound. This characterization concerns local kinetic moments. A spacetime realization must also satisfy transport, as the traveling example does.

For a pair with common pressure trace \(p\) and a prescribed traceless difference \(D=P_+-P_-\), the least \(p\) is \(\tfrac12\sum_i|\lambda_i(D)|\). To get the lower bound, use the eigenbasis of \(D\). The nonnegative diagonal entries of \(P_+\) and \(P_-\) in that basis differ by \(\lambda_i(D)\). Their sum therefore bounds \(|\lambda_i(D)|\) in each coordinate. The positive and negative spectral parts of \(D\) attain the lower bound. Adding the same isotropic pressure to both realizes every higher trace permitted by \(\rho v_*^2\). The replay checks attainment in the rational rotated frame with eigenvalue differences \(0,1/4,-1/4\), density \(2\), and maximum speed \(1/2\).

On \(\mathbb R^3\), a spatially compact stationary collisionless stress obeys \(\partial_iP^{ij}=0\) and \(P\succeq0\). Summing \(\partial_i(x^jP^{ij})=\operatorname{tr}P\) over the contracted indices and integrating gives zero by compact support. The nonnegative trace then vanishes, forcing \(P=0\). The same argument applies on any time slice of a smooth spatially compact kinetic source with flux identically zero throughout its evolution. The periodic stream example uses the torus to allow a common nonzero pressure.

Run **`python3 ch39-vlasov-torus-shear.py`** from this directory.

## Compact free-streaming branches with the same density and flux

Write \(\phi_m(z)=(1-z^2)_+^m\) and set \(F(x,v)=\prod_i\phi_8(x_i)\phi_8(4v_i)\). Its velocity support satisfies \(|v|\le\sqrt{3}/4<1\). Use lab energy density in velocity space as the distribution, so the flat free transport equation is \((\partial_t+v\cdot\nabla_x)f=0\) and its stress tensor consists of the velocity moments of \((1,v)^\mu(1,v)^\nu\). The lab energy factor of each momentum is constant along these trajectories. [Andréasson, The Einstein–Vlasov System](https://arxiv.org/abs/1106.1367)

For the spatial operators \(A=(D_2,-D_1,0)\) and \(B=(D_1D_3,D_2D_3,-D_1^2-D_2^2)\), take
\[
g=(A\cdot\nabla_v)(B\cdot\nabla_v)F,\qquad
E=60948480\prod_i\phi_5(x_i)\phi_6(4v_i),\qquad
f_\pm(0,x,v)=E(x,v)\pm g(x,v)/2.
\]
The cubic stress symbol gives \(g=\tfrac12\sum_{i,j}(A_iB_j+B_iA_j)\partial_{v_i}\partial_{v_j}F\). Every term has at most three derivatives per spatial bump and at most two per velocity bump, keeping factors of powers five and six respectively. Bounding the remaining factored monomials by coefficient sums gives \(|g|/2\le E\), including the factor \(4^2\) from the velocity derivatives. Each branch is therefore nonnegative at every time by free transport. Its spatial support at time \(t\) is contained in the cube with radius \(1+|t|/4\).

At \((t,x,v)\), put \(F_t(x,v)=F(x-tv,v)\). Transport replaces each original velocity derivative \(\partial_{v_i}\) by \(\partial_{v_i}+tD_i\) acting on \(F_t\). The added terms cancel after contraction because \(A\cdot\nabla_x=B\cdot\nabla_x=0\). Consequently the transported difference still has two velocity derivatives acting on \(F_t\). Twice integrating by parts transfers them to the velocity moment. Constants and linear moments give zero, and \(\partial_{v_i}\partial_{v_j}(v_k v_l)=\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}\) gives
\[
\Delta T^{00}=\Delta T^{0i}=0,\qquad
\Delta T^{ij}=(A_iB_j+B_iA_j)W,\qquad
W(t,x)=\int F(x-tv,v)\,d^3v.
\]
Thus the stress difference is spatially divergence-free and trace-free. At \(t=0\) and \(x=(1/2,0,0)\) its \(23\) component is exactly \(-17179869184/1795828623875\).

The replay integrates the velocity moments as rational polynomials on the overlap of the two bump supports in each coordinate. It checks the moving support edge at \(t=\pm1\), \(x=(1,0,0)\), where both branches have the same nonzero longitudinal flux with sign \(\operatorname{sgn}(t)\). A branch can thus have compact spatial support and positive kinetic pressure while evolving with the common flux. This construction uses collisionless transport on a fixed flat background.

For finitely many distinct velocities \(v_j\) with integrable initial spatial profiles on \(\mathbb R^3\), equality of the whole density over an open time interval fixes all the profiles. At spatial wave vector \(k\), the density difference is \(\sum_j \widehat{g_j}(k)e^{-it k\cdot v_j}\). Outside the finite union of hyperplanes \(k\cdot(v_j-v_\ell)=0\), the temporal frequencies are distinct. Differentiating at an interior time gives a Vandermonde system, so every \(\widehat{g_j}(k)\) vanishes there. Continuity extends this to all \(k\), and Fourier uniqueness gives \(g_j=0\) almost everywhere. The torus example above uses a single allowed spatial mode whose projections on the four modulated velocities coincide. The continuous-velocity construction uses cancellations within the planes of velocity having the same projection.

Run **`python3 ch39-compact-vlasov-shear.py`** from this directory.

## A nonzero finite-distance tide from compact ballistic branches

Apply the compact transport construction to a nonnegative phase-space profile \(F(z,v)\), where \(z\) is the initial position and \(v\) the fixed velocity. For \(r=x-tv-z\), the retarded scalar potential is the integral of \(F\) against
\[
\widetilde K(r,v)=\big((v\cdot r)^2+(1-|v|^2)|r|^2\big)^{-1/2}.
\]
Indeed, the time delay \(\tau>0\) on the straight trajectory solves \(\tau=|r+v\tau|\). The factor \(\tau-v\cdot(r+v\tau)\) from the retarded Green function is the positive square root in the kernel. This is the moving-source expression for straight trajectories with subluminal speeds. [Kopeikin and Schäfer](https://doi.org/10.1103/PhysRevD.60.124002)

The two branch moments have zero density and flux difference and trace-free spatial stress difference. For their pure retarded linearized metric difference, the cross tide with \(c=1\) is
\[
\frac{\Delta R_{0203}}{4G}
=-\frac12\int F(z,v)(v\cdot\nabla_r)^2
 \partial_{r_1}(\partial_{r_1}^2+\partial_{r_2}^2)\widetilde K(r,v)\,d^3z\,d^3v .
\]
The spatial operator comes from the compact stress symbol. The two time derivatives act through \(r=x-tv-z\). At \(r=R e_1\), \(v=w e_1\), the fifth derivative inside the integral equals \(-60w^2(1+w^2)/R^6\).

Take \(w=1/4\) and a half-width \(\ell=1/4000\) in each component of \(z\) and \(v-we_1\). The replay evaluates the coefficients of \(a^3c^2\) and \(ab^2c^2\) in the kernel at \(r+ae_1+be_2+cv\). It factors the constant square root, uses the degree-five binomial expansion of the remaining quadratic, and encloses each coefficient by rational intervals. On the entire box at observer \(x=R e_1\), \(R=40\), \(t=0\), the negative half of the fifth derivative lies between \(R^{-6}\) and \(3R^{-6}\). Thus any nonzero nonnegative smooth \(F\) supported inside the box gives a strictly positive tide. For an explicit polynomial bump, use
\[
F=\prod_i\phi_8(z_i/\ell)\phi_8((v_i-we_{1i})/\ell).
\]
The earlier compact branch envelope rescales by the three spatial derivatives and the two velocity derivatives. For \(f_\pm=E\pm g/2\), the sufficient envelope has amplitude \(3809280/\ell^5\) times the product of the corresponding \(\phi_5\) spatial and \(\phi_6\) velocity factors. A smooth bump supported strictly inside the box can use a larger finite multiple of the same envelope. The script computes the polynomial bump mass \(M=(65536\ell/109395)^6\), so the normalized tide is greater than \(M/40^6\) at \(t=0\).

At null times \(t=R+u\), the scaled argument is \(r/R=e_1-v-(uv+z)/R\). For each fixed \(u\), strict subluminality keeps this scaled argument a uniform distance from zero for large \(R\). The differentiated kernel is homogeneous of degree \(-6\) in \(r\), so the normalized tide is \(O(R^{-6})\). For \(u=0\) and every \(R\ge40\), the same rational box certificate applies to \(r/((1-w)R)\). It gives lower and upper bounds \(M/((1-w)R)^6\) and \(3M/((1-w)R)^6\) for this profile. This comparison uses fixed flat transport and the linearized retarded response. Multiplying both branch distributions by a common positive factor scales the stress and tide by that factor and allows an arbitrarily small source amplitude.

Run **`python3 ch39-ballistic-retarded-tide.py`** from this directory.

## A causal elastic source with equal energy and momentum densities

A record at \((0,\mathbf 0)\) selects one of two angular laws for elastic pair scattering. Set \(c=1\) and use the same apparatus frame in both commands. In the conditioned mean sources, energy density and momentum density agree at every spacetime point. Nevertheless, the difference of the retarded cross tides has a nonzero outgoing \(1/R\) term.

Use the spatial operators \(A=(D_2,-D_1,0)\), \(B=(D_1D_3,D_2D_3,-D_1^2-D_2^2)\) defined above, with \(D_i=\partial_i\). For a spacetime potential \(W(\tau,\mathbf z)\) write \(S_{ij}=(A_iB_j+B_iA_j)W\). The tensor \(S\) is symmetric, spatially divergence-free and trace-free. Let \(d\sigma\) be the normalized angular measure on \(|v|=s=1/2\), and let \(g=v^{\mathsf T}Sv\). Define the two lab energy emission rates per spacetime volume and normalized solid angle by
\[
Q_\pm(\tau,\mathbf z,v)=H(\tau,\mathbf z)\pm \tfrac12 g(\tau,\mathbf z,v).
\]
The common envelope \(H\) dominates \(|g|/2\). Both rates are even under \(v\mapsto-v\). The integral of \(g\) over the sphere is \((s^2/3)\operatorname{tr}S=0\), so both branches have the same total emitted energy rate \(H\) at each vertex.

In each trial use two identical masses with lab energy \(E\) per particle and opposite incoming velocities of magnitude \(s\). At a common scheduled event \((\tau,\mathbf z)\), sample an outgoing direction from \(Q_\pm/H\) and send the pair out at velocities \(v,-v\). Evenness makes \(Q_\pm/H\) the marginal angular law for both labels. For an ensemble of pairs with intensity \(H/(2E)\) per spacetime volume, the outgoing one-particle lab energy measure is \(Q_\pm\,d\sigma\,d\tau\,d^3z\). One can instead sample one event per trial from the normalized schedule proportional to \(H\). That choice divides the mean source by the integral of the pair intensity. Each collision has total four-momentum \((2E,0,0,0)\) on both sides, so the incoming and outgoing endpoint terms in the distributional stress divergence cancel. Every leg contributes the positive stress tensor of a massive particle. The incoming legs, schedule and intensity are common to both commands.

### Why the density and current still agree after transport

With \(\widehat S\) the spatial Fourier transform at wave vector \(k\ne0\), align the first coordinate of an orthonormal frame with \(k\). Write \(v=(w,y,z)\) in this frame. Symmetry, \(\widehat S k=0\) and zero trace give
\[
\widehat g(v)=a(y^2-z^2)+2b yz .
\]
A quarter-turn around \(k\) reverses the sign of this expression. The four points of such an orbit have the same \(k\cdot v\). The sum of their signed weights is zero, and the weighted transverse velocity cancels in each pair of opposite transverse points. The identities are linear in \(a,b\) and extend to complex Fourier coefficients by applying them to the real and imaginary parts. The complex transport factor \(\exp[-i(t-\tau)k\cdot v]\) is common to the orbit, so it preserves the cancellations. Integrate over the invariant sphere and over all earlier collision times. Both the zeroth and first velocity moments vanish for the transported difference. At \(k=0\) the whole cubic spatial symbol vanishes. Fourier uniqueness then gives \(\Delta T^{00}=\Delta T^{0i}=0\). The spatial trace difference also vanishes because every outgoing leg has the same \(s^2\). These cancellations concern the conditioned means. The density and current of an individual realization follow its two sampled trajectories.

### Retarded cross tide

For an outgoing leg starting at \((\tau,\mathbf z)\), the retarded field uses the straight-trajectory kernel above with \(r=x-\mathbf z-v(t-\tau)\), multiplied by the step at \(t-\tau=|x-\mathbf z|\). At elapsed emission time \(\sigma\ge0\) along the leg, a signal reaches \(x\) at \(t=\tau+\sigma+|x-\mathbf z-v\sigma|\). The function \(\sigma+|x-\mathbf z-v\sigma|\) is strictly increasing because \(s<1\), so an outgoing leg contributes precisely on or after the stated step. Take \(x=R e_1\) and \(u=t-R\). At fixed \(u\) the denominator divided by \(R\) tends to \(1-v_1\), and the step becomes \(\tau\le u+z_1\). Integrating first in \(\tau\) gives a moving endpoint independent of \(v\). On compact intervals of \(u\), the denominator limit and this endpoint give convergence through two \(u\) derivatives for the pulse below.

In the \(1/R\) coefficient, every transverse derivative in \(S\) integrates to zero by spatial compact support. The surviving entry is \(S_{23}=S_{32}=\partial_1^3W\) after that integration. In the cross metric component the surviving angular integral is \(2C_s\), where
\[
C_s=\int \frac{(v_2v_3)^2}{1-v_1}\,d\sigma(v)
=\frac{s^4}{16}\int_{-1}^{1}\frac{(1-\mu^2)^2}{1-s\mu}\,d\mu>0 .
\]
Put \(F(u)=\int W(u+z_1,\mathbf z)\,d^3z\). Three spatial integrations by parts against the retarded step give \(\lim_{R\to\infty}R\Delta h_{23}/(4G)=-2C_s F''(u)\). The density, current and trace differences vanish, so the retarded harmonic gauge solution has \(\Delta h_{00}=\Delta h_{0i}=0\) and the gauge-invariant cross tide is \(-\tfrac12\partial_t^2\Delta h_{23}\). Thus
\[
\lim_{R\to\infty}\frac{R\,\Delta R_{0203}}{4G}=C_s F^{(4)}(u).
\]

Use \(\phi(x)=(1-x^2)_+^6\), \(W=\phi(16(\tau-4))\prod_i\phi(z_i)\) and \(H=1297\phi(16(\tau-4))\prod_i(1-z_i^2)_+^3\). Bounding the coefficients of the first three bump derivatives gives \(|g|/2\le(1296/1297)H\). The vertices satisfy \(\tau\ge63/16>\sqrt3\ge|\mathbf z|\), so the record can reach every scheduled event. For an observer at \(R e_1\) with \(R>1\), the distance to the cube is at least \(R-1\). The branch difference is exactly zero for \(u<47/16\).

At \(u=4\) the longitudinal integral gives \(F^{(4)}(4)=20700996900005/2915729723907\). Expand \(C_s\) in even powers by pairing \(\mu,-\mu\). Its series is \(s^4\sum_{j\ge0}s^{2j}/[(2j+1)(2j+3)(2j+5)]\). The first twelve terms and the geometric upper bound on the tail give the outgoing normalized cross tide in \([0.0307385042828,\,0.0307385042847]\).

The calculation fixes the schedule, angular laws and no-incoming-wave condition on a flat background. A material realization needs a local control implementing those angular laws after the record, and the stress of the controller and the record carrier must be included or independently bounded. The outgoing coefficient describes the linearized retarded response to the stated pair ensemble. At that order it also describes the mean of the individual trial fields. If the same local apparatus is reset for both preparations of the [single-bit calibration](#detector-laws-for-a-single-bit-feedback-model), assigning \(B=1\) to \(+\) multiplies the branch mean tide contrast by \(p_H-p_L=36/169\) in the preparation comparison.

Run **`python3 ch39-causal-elastic-shear.py`** from this directory. The replay checks the compact stress symbol, the finite polynomial orbit identities, vertex kinematics, source support, the positive envelope, and the rational enclosure of the outgoing coefficient.

## Rotor coherence with both energy and angular momentum conserved

Use a pair with an incoming mode \(m=0\) and two outgoing modes \(m=\pm1\) of the same pair energy as the incoming mode. The mode label is the pair's axial angular momentum in units of \(\hbar\). In the chosen energy units the rotor state \(n\in\mathbb Z\) has energy \(n^2\), and the energy-store level \(e\ge0\) has energy \(e\) and axial angular momentum zero. Take a local record \(b=\pm1\) with degenerate record energies and zero axial angular momentum. For each admissible input, use the equal-amplitude scattering isometry
\[
|0,n,e\rangle\longmapsto
\frac{1}{\sqrt2}\sum_{m=\pm1}\chi_b(m)
   |m,n-m,e+n^2-(n-m)^2\rangle ,
\qquad \chi_b(1)=1,\quad \chi_b(-1)=b .
\]
Admissibility requires both output store energies to be nonnegative. The sum of the outgoing mode and rotor angular momenta is \(n\). The new rotor energy plus the new store energy is \(n^2+e\). For fixed \(m\) the map of the two reference labels has an inverse, and the two \(m\) outputs are orthogonal. Thus the input columns are orthonormal within joint charge sectors. The isometry specifies transitions on those columns. A realization also needs a local interaction implementing them and the assumed mode degeneracy.

Let \(\rho\) be the input rotor–store density matrix. After tracing out the rotor and store, each outgoing population equals \(1/2\). The outgoing off-diagonal element satisfies
\[
2(\rho_{\mathrm{out}})_{1,-1}
=b\sum_{n,e}\rho_{(n+2,e-4(n+1)),(n,e)} .
\]
Indeed, the two amplitudes contribute to this element when their final rotor and store labels coincide. Define visibility \(V\) as twice the magnitude of this off-diagonal element. The following real preparations give nonnegative sums, so the record selects their sign.

| Rotor–store preparation | Total reference energy | Visibility \(V\) |
| --- | --- | --- |
| Equal superposition of \((n,e)=(-3,7),(-1,15),(1,15),(3,7)\) | \(16\) | \(3/4\) |
| Product of its actual rotor and store marginals | \(8,16,24\) | \(1/4\) |
| Same superposition dephased between the \(n^2=1\) and \(n^2=9\) sectors | \(16\) | \(1/4\) |

The last preparation is an equal mixture of two product states. They pair the symmetric rotor states on \(n=\pm3\) and \(n=\pm1\) with store levels 7 and 15 respectively. All three preparations have the same two reduced states. The dephased comparison also fixes the sharp total energy.

In the balanced map, an independent stationary store with a density matrix diagonal in the energy basis requires \(4(n+1)=0\) in the off-diagonal sum. Only the rotor coherence between \(n=-1\) and \(n=1\) contributes. Positivity bounds its modulus by \(\sqrt{p_{-1}p_1}\le1/2\). A separable state supported on a single exact total energy is a mixture of product states with sharp rotor energy and sharp store energy. Each product component must lie in the support of the mixture, and a product of two independent energy distributions has a sharp sum only if both are sharp. Thus the same \(V\le1/2\) bound holds for such separable inputs. The symmetric \(n=\pm1\) rotor at store level 7 reaches the bound. The balance restriction is essential. On this last input, sending each occupied \(n=\pm1\) entirely into mode \(m=n\) leaves the same final labels \(n-m=0\) and \(e+1=8\) in both amplitudes and gives \(V=1\).

### Conditional transfer to the elastic cross tide

Use the covariant angle readout on the two outgoing modes relative to a calibrated apparatus orientation. The angular amplitudes proportional to \(e^{\pm i\theta}\) give the probability density \(p_b(\theta)=(1+bV\cos 2\theta)/(2\pi)\) on \([0,2\pi)\). Supply a causal controller that receives this angle and actively rotates the entire signed perturbation \(g/2\) of the preceding elastic source about \(e_1\). It rotates both the spatial profile and the outgoing velocities. Fix all incoming pair preparations and scheduled collision events independently of the readout. A common envelope that dominates every rotated cube is
\[
H_* =1297\,\phi(16(\tau-4))(1-z_1^2)_+^3
       \bigl(1-(z_2^2+z_3^2)/2\bigr)_+^6 .
\]
Within the rotated cube, \((1-z_2^2)(1-z_3^2)\le[1-(z_2^2+z_3^2)/2]^2\), with equality when the squared transverse coordinates agree. This gives the pointwise supremum of the original envelope over rotations. The common pair intensity \(H_* /(2E)\) is therefore fixed before the readout while the outgoing angular law stays positive for every angle. The envelope is supported in \(|\mathbf z|\le\sqrt3\) and \(\tau\ge63/16\). The controller must deliver the angle to each event by its scheduled time.

For every angle the rotated perturbation has zero energy-density, momentum-density and trace moments after transport by the earlier cancellation. The common envelope produces the same background in both commands. Their conditional mean lower moments agree everywhere. On the axis, write \(C_{ab}=R_{0a0b}\) for the cross-tidal tensor before rotation. Rotation through \(\theta\) sends \(C_{23}\) to \(C_{23}\cos2\theta+\tfrac12(C_{22}-C_{33})\sin2\theta\). The mean cosine in command \(b\) is \(bV/2\) and the mean sine is zero. Consequently the difference of the two command means at any on-axis point is \(V/2\) times the original elastic branch difference. It is zero for \(R>1\) and \(u<47/16\). At fixed source intensity the large-\(R\) coefficient at \(u=4\), normalized by \(R/(4G)\), is enclosed as follows.

| Rotor–store preparation | Tide factor | Outgoing coefficient |
| --- | --- | --- |
| Fixed-energy correlated | \(3/8\) | \([0.0115269391060,\,0.0115269391068]\) |
| Product of marginals | \(1/8\) | \([0.0038423130353,\,0.0038423130357]\) |
| Fixed-energy separable | \(1/8\) | \([0.0038423130353,\,0.0038423130357]\) |

For a comparison normalized to one collision per trial in each apparatus, the change from the cube envelope to \(H_*\) also changes the total pair intensity by \(1225\pi/3584\). Divide the factors relative to the original one-collision experiment by this ratio. The scattering calculation establishes the outgoing angle law for the stated conserving isometry and referenced readout. The orientation transmission and conditional matter actuation are supplied physical operations. A gravitational interpretation of measured data also requires including or independently bounding the stress of the rotor, store, record carrier and controls.

Run **`python3 ch39-angular-recoil-store.py`** from this directory. The replay traces the two reference degrees of freedom using rational density matrices, checks the charge-preserving transitions, and reuses the causal elastic pulse enclosure for the scaled tide.

## Reusing the rotor and store

Fix a nonnegative integer energy shell \(L^2\) with \(L\ge2\), and abbreviate the reference state \(|n,L^2-n^2\rangle\) by \(|n\rangle\), with \(-L\le n\le L\). In every round, inject a fresh mode \(m=0\). Apply the same equal-amplitude scattering map on \(|n|<L\) with the chosen command \(b\), and use \(|0,\pm L\rangle\mapsto |0,\pm L\rangle\) at the two endpoints. The outgoing \(m=0\) flags a round with no pulse. Each column keeps the total energy and axial angular momentum. Within the active part either outgoing \(m\) identifies its input from its final recoil. The endpoint columns occupy the orthogonal flag mode. Thus the extended map is an isometry. Each block with fixed total charges can be completed to a unitary and reused with fresh incoming modes. The following marginal calculation traces earlier outputs and uses open-loop commands without feedback on the reference.

Let \(\rho_t\) denote the reference density before round \(t\), starting at \(t=0\). For \(-L+1\le n\le L-3\) put \(q_t(n)=(\rho_t)_{n+2,n}\). Both input levels contributing to this difference-two band must be interior to produce an active outgoing coherence. Tracing the fresh outgoing mode matches the two mode labels in each term. The shared label shifts both reference indices by the same step and cancels its command phase. On the readout band one obtains
\[
q_{t+1}(n)=\tfrac12[q_t(n-1)+q_t(n+1)],
\qquad q_t(-L)=q_t(L-2)=0
\]
where the zero values specify the extension of the readout band. Reference coherences with an endpoint index cannot supply another term on the band. A term with one interior index and one endpoint index is lost under the outgoing-mode trace. Thus the readout acts as a symmetric nearest-neighbor walk killed on leaving the band. The fresh outgoing off-diagonal element is \(b\sum_n q_t(n)/2\), because the amplitudes for \(m=1,-1\) agree in final reference state when their starting indices differ by two. The unconditional spin-two visibility is \(V_t=|\sum_n q_t(n)|\). If the active probability is \(a_t\), the visibility conditional on an active mode is \(V_t/a_t\) for \(a_t>0\). Multiplying by \(a_t\) recovers the unconditional coefficient.

The potential \(w(n)=(n+L)(L-2-n)\) vanishes at the two killed sites and satisfies \(w(n)-[w(n-1)+w(n+1)]/2=1\). The killed walk eventually exits with probability one. In any block of \(2L\) steps, the path that always moves up exits from every interior site, giving an exit probability of at least \(2^{-2L}\). The potential equation then gives \(w(n)\) as the mean number of visits before exit from site \(n\), including the starting visit. Apply the walk to \(|q_0|\) and use the triangle inequality at every round. This gives the exact cumulative upper bound
\[
\sum_{t\ge0}V_t\le\sum_{n=-L+1}^{L-3}(n+L)(L-2-n)\,|q_0(n)|.
\]
The weight is at most \((L-1)^2\), attained at \(n=-1\). The reference \((|-1\rangle+|1\rangle)/\sqrt2\) concentrates its difference-two coherence at that site and saturates the bound in terms of \(\sum_n|q_0(n)|\). Equality holds whenever the nonzero \(q_0(n)\) share a complex phase, since the walk propagates their common phase with nonnegative coefficients. The reference populations use the larger walk on \([-L,L]\) with parked endpoints. Its expected number of active rounds from \(n\) is \(L^2-n^2\), obtained from the same potential equation on \((-L,L)\).

For \(L=4\), take the equal superposition of \(n=-3,-1,1,3\) on the energy shell. The first four unconditional visibilities are \(3/4,1/2,1/2,3/8\). The three starting band entries are \(1/4\) at \(n=-3,-1,1\), where the respective visit potentials are \(5,9,5\). The total visibility is \(19/4\) and the expected number of active rounds is \(11\).

Supply the same causal orientation control and translation of the elastic pulse profile for each active round. In this real fixture the signed spin-two coefficient is \(bV_t\), so the round's on-axis tide contrast has factor \(V_t/2\) relative to the unrotated elastic branch difference. The no-pulse probability is command independent. Use the same baseline and source-intensity convention for both commands, with the angle delivered before the collisions in each round. The conditional mean energy density and momentum density agree for the compared matter sources. The sum of their per-round tide factors is \(19/8\). The corresponding sum of normalized outgoing coefficients, each evaluated at \(u=4\) in its own translated pulse, lies in \([0.0730039476716,\,0.0730039476762]\). This sum refers to separately assigned pulse coefficients. A detector comparison sampling several rounds must account for overlap of earlier fields, timing and detector response. The apparatus contributions and the selection and delivery of orientation remain inputs to the physical model.

### A joint readout after three uses

On the same \(L=4\) shell, start the reference in \((|-3\rangle+|3\rangle)/\sqrt2\). Here every initial difference-two entry vanishes, so every outgoing marginal has zero spin-two contrast. Retain three outgoing records coherently and use the same command \(b\) for all three uses. The all-plus history from \(n=3\) and the all-minus history from \(n=-3\) end at the same recoil \(n=0\) and store energy \(16\). Their amplitudes are \(1/4\) and \(b/4\). The three-record reduced density has off-diagonal entry \(b/16\) between \(|+++\rangle\) and \(|---\rangle\). Each has diagonal \(1/16\). A projector onto \((|+++\rangle+|---\rangle)/\sqrt2\) clicks with probability \(1/8\) for \(b=1\) and zero for \(b=-1\), unconditioned on the flags. This joint projection requires a calibrated angular reference for the relative phase of two histories whose total output angular momenta differ by six units.


### Three local angle measurements

On each active round let \(C_j=\cos(2\theta_j)\), with \(C_j=0\) on the flag. This moment is represented by \(X/2\) on the active two-mode block, where \(X\) interchanges the modes. Measuring earlier outgoing modes after they decouple gives the same joint law as measuring at the end, provided the angle record supplies no feedback to the rotor. A product of three cosine operators connects each all-active history to its complement. The signed sum of three modes is odd. A history and its complement can leave the same rotor label only when they start at opposite ends of the initial superposition and all three modes have the same sign. The two off-diagonal elements \(b/16\) give \(\mathbb E_b[C_1C_2C_3]=b/64\), with a command contrast of \(1/32\).

Let \(A>0\) be the normalized on-axis outgoing cross-tidal coefficient of the original elastic branch difference at \(u=4\). Only the cross polarization of the unrotated perturbation survives on the axis at this order. An active pulse with angle \(\theta_j\) thus contributes the centered coefficient \(Z_j=(A/2)C_j\). Translate the three pulse profiles by three time units between rounds. Each leading signed waveform is supported in its own translated interval \([47/16,81/16]\), and the three intervals are disjoint. The difference of the command means of \(Z_1Z_2Z_3\) is \(A^3/256\). Its rational enclosure is \([1.1345097385,1.1345097388]\times10^{-7}\). The individual mean coefficients are all zero.

This calculation uses the ideal conditional mean fields of the controlled sources. At finite radius, earlier pulses can have tails. The next section treats their contribution to the same contrast. Random source actuation or detector noise can contribute to the product of readings. Its conditional mixed moments must be calibrated or controlled to test the ideal contrast.

Run **`python3 ch39-rotor-contrast-lifetime.py`** from this directory. It traces the full reference transitions with rational entries, checks the finite-prefix sums and remaining visit potentials, and evaluates the three-record projection, the local angle product and the associated tidal coefficients.

## Three-slot contrast with finite-radius tails

Use the same three-round reference preparation \((|-3\rangle+|3\rangle)/\sqrt2\) and command \(b\) in each round. The angle measurement distinguishes a flag from an active output. On the active block it uses the angular amplitudes \(e^{\pm i\theta}\), with uniform angle measure \(d\theta/(2\pi)\). Put \(X_j=\cos(2\theta_j)\) on an active output and zero on a flag.

Within any one flag pattern and fixed initial recoil, two histories with the same final recoil have the same number of minus modes. Their relative phase is independent of the command. Interference between different initial recoils requires a difference of six units in the total outgoing modes. The only contributing histories are \(+++\) and \(---\), with off-diagonal elements \(b/16\). Thus the plus-minus probability difference vanishes on any pattern containing a flag. On the all-active pattern its density relative to the product of uniform angle measures is
\[
\frac14\cos\bigl(2(\theta_1+\theta_2+\theta_3)\bigr).
\]
Integrating any one angle makes that density zero. The two commands therefore agree on every proper marginal of the full flagged law. The expectation difference for \(X_1X_2X_3\) is \(1/32\).

Suppose each reading has a constant own-slot gain and a common function of the earlier readings' underlying angle scores or flags,
\[
Y_j=a_jX_j+f_j(X_{<j},\text{flags}_{<j}),\qquad j=1,2,3.
\]
The functions \(f_j\) may include offsets and nonlinear dependence on earlier slots. Assume the product moments exist. In any term of the expanded product that uses a tail \(f_j\), take the largest such \(j\). Earlier factors cannot depend on slot \(j\), and later factors use only their own slots. That term therefore depends on a proper subset and has the same expectation in both commands. The remaining term gives
\[
\mathbb E_+[Y_1Y_2Y_3]-\mathbb E_-[Y_1Y_2Y_3]
=\frac{a_1 a_2 a_3}{32}.
\]

For three translated elastic pulses observed at \(x=R e_1\), \(R>1\), reflection of either transverse position and velocity coordinate reverses the signed source perturbation. The detector and retarded kernel are invariant under this reflection. The unrotated perturbation therefore gives zero transverse diagonal tide on the axis, and rotation produces a pure cosine response there at finite radius. Sample each slot at its translated \(u=4\), with three time units between slots. Every later pulse has relative \(u\le1<47/16\) at an earlier sample, so its contribution is exactly zero. Earlier finite-radius tails enter through the common functions \(f_j\). If the calibrated finite-radius branch difference at \(u=4\) is \(A_R\) in the normalization \(R/(4G)\), the own-slot gain is \(A_R/2\) and the cubic contrast is \(A_R^3/256\). For the specified elastic source, the [finite-distance calibration](finite-radius-diagonal.md) proves \(|A_R-A_\infty|\le354/R^2\) at \(u=4\) for \(R\ge8\). The contrast is therefore strictly positive for \(R\ge108\).

For additive noise, a sufficient condition is that the conditional expectation of every product of distinct-slot noise components be a constant common to the two commands, given the full angle and flag data. Expansion then reduces each term containing noise to an expectation over a proper subset. This includes a fixed joint noise law independent of the angle data, with correlated components and nonzero means allowed. Zero conditional means alone are insufficient. With unit gains, let \(U=\pm1\) be an independent symmetric draw and add \(U\) to slot 2 and \(UX_2X_3\) to slot 3. Both noises have zero means given the angles, but their conditional cross moment doubles the gap from \(1/32\) to \(1/16\). A detector with angle-dependent noise requires control of the mixed contribution to the product contrast.

Run **`python3 ch39-finite-radius-cubic-tails.py`** from this directory. The replay reconstructs the flagged law from the scattering histories, integrates the cosine moments exactly, and checks linear and nonlinear earlier-slot tails and both noise cases.

## Resolving opposite orbital recoil at two elastic vertices

A spinless collision on the \(e_1\) axis cannot transfer orbital angular momentum about that same axis. Its point of contact has \(z_2=z_3=0\), so every leg has \(J_1=z_2p_3-z_3p_2=0\) at the collision. Straight legs preserve their orbital angular momentum. At a vertex away from the axis, each participant can acquire orbital angular momentum through a momentum change, and the sum of the changes is zero when the incoming and outgoing four-momenta balance. Two transverse offsets let the target acquire a net axial recoil with zero net linear momentum. The actuator receives the complementary recoil.

Use \(c=1\). Put the two sites at \(\mathbf z_\epsilon=\epsilon d e_2\) with \(\epsilon=\pm1\), and synchronize their collisions at lab time \(T>d\). At each site a target and actuator approach with momenta \(\epsilon P e_1\) and \(-\epsilon P e_1\). Both have energy \(E>P>0\). A classical record \(b=\pm1\) selects the outgoing target momentum \(\epsilon(0,p,bq)\), and the actuator receives its negative. Keep their energies \(E\) and impose \(p^2+q^2=P^2\). Thus each particle keeps its mass \(m=(E^2-P^2)^{1/2}\). The target acquires \(J_1=bdq\) at each site and the actuator acquires \(-bdq\). Each target and actuator subsystem has zero net spatial momentum. Their axial charges sum to \(2bdq\) and \(-2bdq\), respectively.

Include a stationary record carrier at the origin and two pre-existing passive command carriers with velocities \(\epsilon(d/T)e_2\). At \(t=0\) the carriers copy the classical record into degenerate internal labels. The record and carriers keep their four-momenta. The carriers reach the collision sites at \(t=T\), supply the copied label at contact, and continue on their trajectories with the same momenta. All three vertices satisfy four-momentum balance including the modeled carriers. Every trajectory segment contributes \(p^\mu p^\nu/E_{\mathrm{lab}}\) times its spatial delta function on each time slice. This is a positive massive-particle stress tensor. Its distributional divergence at a vertex has coefficient \(\sum p^\nu_{\mathrm{out}}-\sum p^\nu_{\mathrm{in}}\), which vanishes. The orbital angular momentum flux at a vertex balances by the same identity multiplied by the common vertex position. The copied label controls the effective local scattering rule. The stress includes target, actuator, record and command carrier worldlines.

### Retarded cross response and angular tradeoff

Use the retarded linearized field on Minkowski space. At \(x=R e_1\), write \(u=t-R\). A straight leg emitted at \(T,\mathbf z\) enters the retarded response at \(t=T+|R e_1-\mathbf z|\). The elapsed time \(\sigma\ge0\) along a timelike outgoing leg enters as \(\sigma+|R e_1-\mathbf z-v\sigma|\), a strictly increasing function. Consequently the branch difference vanishes before the shared first arrival \(u=T+\sqrt{R^2+d^2}-R\). [Moving straight-leg kernel](#a-nonzero-finite-distance-tide-from-compact-ballistic-branches)

In the outgoing limit at fixed \(u\), a leg after arrival contributes \(p_2p_3/(E_{\mathrm{lab}}-p_1)\) to \(R\bar h_{23}/(4G)\). This is also the on-axis transverse-traceless cross coefficient at order \(1/R\). The incoming legs, record and command carriers give zero to this component. Each of the four outgoing target or actuator legs contributes \(bpq/E\). Reversing both transverse momentum components on an actuator preserves their product, so the actuator's cross terms add to the target's. The single-branch normalized strain step is \(4bpq/E\), and the \(+\) minus \(-\) step is \(A=8pq/E\). [Scattering memory from point-particle sources](https://arxiv.org/abs/1702.00095)

For a resolved example take \(E=1\), \(P=1/2\), \(p=3/10\), \(q=2/5\), \(d=5/4\) and \(T=2\). The target and actuator have opposite axial transfers of magnitude one, and \(A=24/25\). At \(R=3\) both sites have distance \(13/4\), so the first arrival has \(u=9/4\). The two outgoing retarded denominators at the wavefront are \(13/4\pm dp/E\). Summing all legs gives the right-limit finite-radius strain gap \(R\,\Delta\bar h_{23}/(4G)=14976/16675\) at that arrival. This last value is the cross component of the finite harmonic-gauge metric. Finite-radius curvature also contains spatial derivatives of the time-indexed components.

For a compact pulse choose one common collision time per trial with density
\[
\kappa(T)=\frac{15}{4}\bigl(1-16(T-2)^2\bigr)_+^2 .
\]
The support lies in \([7/4,9/4]\), so each trial admits the two timelike command carriers. The collision schedule and carrier speeds can be prepared from that common time before the record is copied. In each trial the carrier mass is positive. The linear ensemble mean retains the outgoing strain coefficient \(A\int_{-\infty}^{u}\kappa(T)\,dT\). On the axis the outgoing normalized cross curvature is its second derivative times \(-1/2\), hence \(-A\kappa'(u)/2\). At \(u=17/8\), \(\kappa'=-45/2\) and the normalized cross tide gap is \(54/5\). The retarded signal and its sign come from the resolved branch velocities and their local recoil balance.

For the kinematic family define \(j=J_1^{\mathrm{target}}/(2d)=bq\), where the numerator is the two-site sum. Let \(s\) be \(E/4\) times the single-branch normalized strain step, so \(s=bpq\), and put \(k=P^2\). The exact tradeoff is
\[
j^2\le k,\qquad s^2=j^2(k-j^2).
\]
Every \(j\) in the allowed interval is realized by choosing \(q=|j|\), the sign of \(b\) to match \(j\), and \(p^2=k-j^2\). The largest \(|s|\) is \(k/2\) at \(j^2=k/2\), by \(k^2-4s^2=(p^2-q^2)^2\). In the replay \((s,j,k)=(3/25,2/5,1/4)\) for \(b=1\).

This source uses classical labels and a stipulated local anisotropic elastic scattering law. The two branches share the incoming stress, and their outgoing trajectories give different pointwise densities in general. The earlier angular mixture establishes a separate same-density comparison. Extending this effective collision vertex to a coherent quantum reference that implements the local interaction, and solving the nonlinear Einstein and matter equations for such an interaction, remain open. [Matched lower moments](#a-causal-elastic-source-with-equal-energy-and-momentum-densities) · [Conserved rotor and store](#rotor-coherence-with-both-energy-and-angular-momentum-conserved)

Run **`python3 ch39-resolved-angular-recoil.py`** from this directory. It replays the modeled legs and three local conservation equations with rational arithmetic, and checks the arrival, strain, pulse derivative and angular tradeoff.

## Fixed-charge phase in additive means and connected covariance

Let the target and recoil each have two distinct local charge levels. Use units in which the total charge is \(Q=Z\otimes I+I\otimes Z\), and restrict the preparation exactly to its zero sector \(u=|01\rangle\), \(v=|10\rangle\). The supported density matrix is
\[
\rho\big|_{u,v}=\begin{pmatrix}p&\bar c\\c&1-p\end{pmatrix},\qquad
0\le p\le1,\quad |c|^2\le p(1-p).
\]
Here \(c=\rho[v,u]\); for a pure preparation \(\sqrt p\,u+e^{i\phi}\sqrt{1-p}\,v\), it is \(e^{i\phi}\sqrt{p(1-p)}\). Dephasing means setting \(c=0\) at the same populations. Every Hermitian additive observable
\(K_f=A_f\otimes I+I\otimes B_f\) has the same mean in these two states: either local term has zero matrix element between \(u\) and \(v\). Explicitly the common mean is \(p[(A_f)_{00}+(B_f)_{11}]+(1-p)[(A_f)_{11}+(B_f)_{00}]\).

Use the connected symmetrized covariance
\[
C_\rho(f,g)=\tfrac12\operatorname{tr}\rho(K_fK_g+K_gK_f)
-\operatorname{tr}(\rho K_f)\operatorname{tr}(\rho K_g).
\]
The trace is real for the Hermitian expressions above. Products of the two local terms can exchange both indices even though neither term alone can do so. In particular,
\((K_fK_g)_{u,v}=(A_f)_{01}(B_g)_{10}+(A_g)_{01}(B_f)_{10}\). Pairing the reverse element with its conjugate, and cancelling the identical first-moment products, gives
\[
C_\rho(f,g)-C_{\rm deph}(f,g)
=2\operatorname{Re}\!\left(c[(A_f)_{01}(B_g)_{10}+(A_g)_{01}(B_f)_{10}]\right).
\]
Thus \(\operatorname{Var}_\rho K_f-\operatorname{Var}_{\rm deph}K_f
=4\operatorname{Re}(c(A_f)_{01}(B_f)_{10})\). This includes a zero contrast when either side has zero transfer, when \(c=0\), or when the measured real quadrature vanishes. A zero variance contrast in one quadrature does not imply zero coherence. Conversely every nonzero c admits a positive variance contrast: choose zero local diagonals, target upper entry conjugate to c and actuator upper entry one. The contrast is then four times the squared modulus of c. Thus zero coherence is exactly the boundary at which all these phase-aligned tests vanish; implementing the choice requires the stated phase reference and calibration.

For \(p=1/2\), \(A=X\), and unit actuator gain, the exact scans are:

| Actuator observable | \(\phi=0\) | \(\phi=\pi\) | \(\phi=+\pi/2\) | \(\phi=-\pi/2\) | Dephased variance |
|---|---:|---:|---:|---:|---:|
| \(B=X\) | 4 | 0 | 2 | 2 | 2 |
| \(B=Y\) | 2 | 2 | 0 | 4 | 2 |
| \(B=-X\) | 0 | 4 | 2 | 2 | 2 |
| \(B=-Y\) | 2 | 2 | 4 | 0 | 2 |

The local off-diagonal convention is \(Y_{01}=-i\). The replay also uses the mixed state \(p=2/5\), \(c=1/5+i/10\), with squared coherence \(1/20<6/25=p(1-p)\), and distinct smearings
\[
A_f=\begin{pmatrix}1&2+i\\2-i&-1\end{pmatrix},\quad
B_f=\begin{pmatrix}2&-1+2i\\-1-2i&3\end{pmatrix},\quad
A_g=\begin{pmatrix}-2&1-3i\\1+3i&4\end{pmatrix},\quad
B_g=\begin{pmatrix}1&2-i\\2+i&-3\end{pmatrix}.
\]
Both states give means \(11/5\) and \(1\); the connected covariance contrast is \(-13/5\), and the variance contrast for \(f\) is \(2\). Setting both actuator smearings to zero leaves the target means \(-1/5,8/5\) and gives zero covariance and variance contrast. The script computes full matrices and traces independently of the reduced contrast formula, then compares them with exact rational complex arithmetic.

The dephased comparator is the unique separable state with the same populations and exact support. Indeed, partial transpose puts \(c\) in the \(|00\rangle,|11\rangle\) block with zero diagonal, giving principal determinant \(-|c|^2\). A separable state's partial transpose is positive because transposition preserves positivity of each local product factor; hence \(c=0\). Conversely the resulting diagonal mixture is separable. Exact support and distinct local charge levels are essential to this statement. Neither equality of additive means nor total charge conservation by itself forces dephasing: the joint exchange \(J=|u\rangle\langle v|+|v\rangle\langle u|\) commutes with \(Q\), stays in the sector, and has mean \(2\operatorname{Re}c\). Its mean contrast in the complex fixture is \(2/5\).

### Full second moments and a joint measurement assumption

Let \(P=|u\rangle\langle u|+|v\rangle\langle v|\). Full products must be taken before compression: \(P M^2P\) generally differs from \((PMP)^2\). For \(M=X\otimes I+I\otimes X\), \(PMP=0\), while \(PM^2P\) is twice the matrix with every entry one on the sector. The full eigenvalues are \(2,0,-2\), with effects \(E_+=P_{X+}\otimes P_{X+}\), \(E_-=P_{X-}\otimes P_{X-}\), and \(E_0=I-E_+-E_-\). The compressed effects \(PE_mP\) are positive and sum to \(P\). Their second outcome moment is \(\sum_m m^2 PE_mP=PM^2P\), even though their first moment is zero. For the balanced phase-zero state the outcome probabilities are \(1/2,0,1/2\), with variance 4; for its dephased comparator they are \(1/4,1/2,1/4\), with variance 2.

This joint POVM on the sector has its own calibration requirement. A device restricted to spectral measurements of the compressed first-moment operator has a different second moment. For distinct smearings the connected symmetrized covariance can be reconstructed from variances of the full \(K_f+K_g\), \(K_f\), and \(K_g\), since \(2C(f,g)=\operatorname{Var}(K_f+K_g)-\operatorname{Var}(K_f)-\operatorname{Var}(K_g)\). That reconstruction also needs the corresponding calibrated joint measurements and a common preparation; no simultaneous sharp measurement of noncommuting smearings is assumed.

### Conditional retarded profile and physical scope

A stress interpretation assumes that every matrix-valued target and recoil profile is separately conserved, entry by entry, in the chosen background. A linear conserved operator-valued source can then be formed by tensoring target profiles with the recoil identity and recoil profiles with the target identity. Apply the same retarded linear map and the specified detector smearings to obtain \(A_f,B_f,A_g,B_g\). Separate conservation is an input here; fixed charge alone does not supply it. Local off-diagonal entries may change local charge while the joint products exchange opposite charges.

The [compact conserved transverse trace-free pulse](#retarded-wave-at-fixed-density-current-and-trace) above supplies a conditional profile with known nonzero outgoing retarded transfer. In its units \(c_{\rm light}=1\), \(F(u)=M^3\phi(u)\) and the normalized leading strain coefficient is \(-M^3\phi'''(u)\); it is nonzero at \(u=1/8\). A calibrated linear transfer may multiply any local matrix coefficient by this profile and its detector response. Before arrival that transfer coefficient is exactly zero, so the pulse contribution to both means and the covariance contrast is zero. The moment replay independently evaluates the bump polynomial and its third derivative with rational arithmetic at u = 1/8 and u = 1/4, obtaining two nonzero transfer coefficients. Scaling the two smearings by these coefficients scales the covariance contrast by their product and the variance contrast by the first coefficient squared. It also checks the exact zero coefficient at u = -9/8; the separate retarded-profile replay establishes the causal profile. Other apparatus backgrounds and noise need their own accounting.

These are model-level predictions conditional on separately conserved profiles, a shared phase reference, calibrated linear transfer, and the full second-moment measurement. They derive no matter interaction implementing the assigned profiles. This phase experiment differs from the [classical resolved recoil source](#resolving-opposite-orbital-recoil-at-two-elastic-vertices), associated with experiments PR #2022, and from the angle-conditioned actuator ensembles above: the equal additive means here coexist with a joint moment contrast in one fixed-charge coherent preparation. A classical stochastic model can reproduce these symmetrized moments, so the scan distinguishes the stated coherent and dephased response models under their premises, without by itself distinguishing every classical theory. Nonlinear Einstein and matter dynamics remain open.

Run **`python3 ch39-fixed-charge-phase-moments.py`** from this directory. It has no external dependencies and checks the phase scans, gain reversal, the complex unequal-population fixture, zero transfer, pre-arrival coefficients, compressed spectral effects, and the same-charge joint exchange counterexample. The Lean issue records the independently checked matrix calculation and its repository review. The physical transfer remains an input. [Lean verification record](https://github.com/the-omega-institute/trureturing/issues/41628)

## A conserved bound rotor source for fixed-charge phase variance

Place two equal endpoint masses \(m\) at \(q_\pm(\theta)=\pm a(\cos\theta,\sin\theta,0)\) about a fixed center. On the rotor Hilbert space let \(L=-i\hbar\partial_\theta\), \(I=2ma^2\), and \(H=L^2/(2I)\). The endpoint and rod operators are invariant under a half-turn, which preserves the even angular-momentum sector used below. The Hamiltonian generates the rotation of every smooth angular multiplier \(F\) through \(\dot F=\{L,F'\}/(2I)\), where braces denote the anticommutator and the prime is an angular derivative. Use smooth periodic states as a common domain for these distributional source identities.

### Local conservation with the rod

For a spatial test function \(f\), write the mass and momentum pairings as
\[
\rho[f]=m\sum_{\sigma=\pm}f(q_\sigma),\qquad
g_i[f]=\frac{m}{2I}\left\{L,\sum_{\sigma=\pm}q'_{\sigma i}f(q_\sigma)\right\}.
\]
The stress pairs with the same test function through
\[
\begin{split}
\tau_{ij}[f]=\frac{m}{4I^2}\bigg\{L,\bigg\{L,\
&\sum_{\sigma=\pm}q'_{\sigma i}q'_{\sigma j} f(q_\sigma)\\
&-2 q_{+i}q_{+j}\int_0^1 f(q_-+2s q_+)\,ds\bigg\}\bigg\}.
\end{split}
\]
The first term is the endpoint momentum flux, with the indicated ordering. The second is the constraint stress along the rod. Both tensors are symmetric in \(i,j\), and all spatial pairings sample the closed rotor disk. The chain rule gives \(\dot\rho[f]=\sum_j g_j[\partial_j f]\). Differentiating the multiplier in \(g_i[f]\) produces the endpoint flux and the radial acceleration term because \(q''_\sigma=-q_\sigma\). Use
\[
 f(q_+)-f(q_-)=2\sum_j q_{+j}\int_0^1(\partial_jf)(q_-+2s q_+)\,ds
\]
to turn the radial term into the bond flux. This proves \(\dot g_i[f]=\sum_j \tau_{ij}[\partial_j f]\). Testing the momentum equation with \(f=x\) in a neighborhood of the disk detects the missing bond term. Integrated over the disk the mass is \(2m\), the total momentum vanishes, and the axial angular momentum \(\int(xg_y-yg_x)\,d^3x\) equals \(L\).

With \(x^0=c_{\rm light}t\), the effective source sets \(T^{00}=c_{\rm light}^2\rho\), \(T^{0i}=T^{i0}=c_{\rm light}g_i\), and \(T^{ij}=\tau_{ij}\). The two identities give \(\partial_\mu T^{\mu\nu}=0\) exactly for this prescribed tensor. Its energy density uses the leading rest-mass term. The ideal rod carries tension along the segment, where the assigned rest density vanishes. A material model would have to supply the rod energy and satisfy its corresponding local energy bounds. The rotor Hamiltonian conserves the mechanical energy of the stated effective system.

### Axial transfer and the harmonics of a real readout

Let \(Q_{ij}=\rho[x_i x_j]\) and take an observer on the normal to the rotor plane at distance \(R\). The two continuity identities give \(\tau_{ij}[1]=\ddot Q_{ij}/2\). At leading order in \(1/R\) the retarded kernel samples a common retarded time \(u=t-R/c_{\rm light}\) across the disk, including the rod. In particular the leading axial coefficient requires no expansion of an internal spatial phase in \(a\Omega/c_{\rm light}\). With no incident radiation and the convention \(R_{0x0y}=-\ddot h_{xy}^{\rm TT}/(2c_{\rm light}^2)\) for the outgoing wave, the leading cross strain and tide are
\[
 h_{xy}^{\rm TT}=\frac{2G}{Rc_{\rm light}^4}\ddot Q_{xy},\qquad
 R_{0x0y}=-\frac{G}{Rc_{\rm light}^6}Q_{xy}^{(4)} .
\]
These are the on-axis coefficients of the retarded linearized source. The weak-field, low-speed model applies to the occupied and probed levels with \(|m_L|\hbar a/I\ll c_{\rm light}\), where \(m_L\) is the integer angular-momentum label. [Linearized retarded quadrupole and quantum transitions](https://arxiv.org/abs/1806.07471)

The eigenstates \(|m_L\rangle\) have \(L=m_L\hbar\) and \(E_{m_L}=m_L^2\hbar^2/(2I)\). Since \(Q_{xy}=(I/2)\sin2\theta\), its matrix element \(\langle m_L|Q_{xy}|m_L+2\rangle=iI/4\) has angular frequency \(\Omega(m_L+1)\), where \(\Omega=2\hbar/I\). The \(0\) to \(2\) level gap is \(\hbar\Omega\). Direct integration at this transition gives \(-i\hbar^2/(4I)\) from each of the two stress terms, for total \(-i\hbar^2/(2I)\). The real tide at \(u=0\) includes the reverse transition as well. Normalize it by \(G I\Omega^4/(4Rc_{\rm light}^6)\). One can rephase the even angular basis by \(i^{m_L/2}\), so the normalized real readout has off-diagonal entries \((m_L+1)^4\) between \(m_L\) and \(m_L+2\), with the same entries in reverse. Using the same rephasing on both rotors preserves their relative branch phase.

The two fixed centers can be displaced in the same plane, and their leading axial readings can be added with the same phase calibration. Use the prepared branches \(u_0=|0,2\rangle\) and \(v_0=|2,0\rangle\). They share exact total axial angular momentum \(2\hbar\) and rotor energy \(2\hbar^2/I\). The constraints \(m_L+n_L=2\) and \(m_L^2+n_L^2=4\) imply \(m_L n_L=0\), so these two branches span the joint sector. A product vector supported in that sector must be one of the branches. Otherwise both local factors have nonzero \(0\) and \(2\) components, and their product has unwanted amplitudes on \(|0,0\rangle\) and \(|2,2\rangle\). Thus within this exact sector a separable state with equal branch populations is the dephased mixture. The product of the coherent state's marginals instead puts half of its probability outside the sector.

For \((u_0+e^{i\phi}v_0)/\sqrt2\) and its dephased mixture, the additive tide has zero mean. Compute its second moment on the full output of the two local real readouts. From \(|0\rangle\) a local tide accesses both \(|2\rangle\) and \(|-2\rangle\) at unit amplitude. From \(|2\rangle\) it accesses \(|0\rangle\) at unit amplitude and \(|4\rangle\) at amplitude \(3^4=81\). The shared output states from the two branches are \(|0,0\rangle\) and \(|2,2\rangle\). Their interference gives \(2\cos\phi\) in the normalized variance. The first-harmonic links of the full rotor include both \(0\leftrightarrow2\) and \(0\leftrightarrow-2\), so projecting the local tide onto \(\{|0\rangle,|2\rangle\}\) before computing the second moment removes a physical source contribution of this model.

A real time smearing with weights \(1/2,1/4,1/4\) at offsets \(0,\pi/(3\Omega),-\pi/(3\Omega)\) has gain \((1+\cos(\nu\pi/(3\Omega)))/2\) at angular frequency \(\nu\). Divide by the gain \(3/4\) at \(\Omega\). The normalized smearing suppresses the third harmonic and retains both first-harmonic links. The resulting phase scan is

| Source readout | Dephased variance | \(\phi=0\) | \(\phi=\pi\) | \(\phi=\pi/2\) | \(\phi=-\pi/2\) |
|---|---:|---:|---:|---:|---:|
| Unfiltered | \(6564\) | \(6566\) | \(6562\) | \(6564\) | \(6564\) |
| Filtered | \(3\) | \(5\) | \(1\) | \(3\) | \(3\) |
| Filtered, reversed recoil gain | \(3\) | \(1\) | \(5\) | \(3\) | \(3\) |

Zero recoil gain leaves phase-independent variance \(3/2\) with the same smearing. The second moment here is the variance of a single time-smeared observable, including both transition directions. A detector would have to implement that observable with calibrated axes and phase. The diagonal response can include other noise, and the preparation and apparatus for its readout remain outside the source model. The model prescribes the fixed centers, instantaneous nonrelativistic constraint, and linearized response to free rotor evolution. Spatial compactness holds at every time, and the calculation describes a prepared oscillatory source. Preparation, gravitational backreaction, and a derivation of the coupling from the world operator remain open.

Run **`python3 ch39-bound-rotor-radiation.py`** from this directory. The replay checks the distributional mass and momentum equalities against all planar monomials through degree six with rational Laurent coefficients. It independently verifies the axial matrix elements and computes the normalized variances by applying the full real readout to each branch.

## A relativistic rotating line source with massive endpoints

Use \(c_{\rm light}=1\). The rigid rotor models above assign rest energy to the endpoints and put tension along the rod. The following classical source makes the line carry its own energy. Take two equal endpoint masses \(m>0\), a half-length \(a>0\), and angular speed \(\Omega>0\), with \(v=\Omega a<1\). Write
\[
X(t,s)=s n(t),\qquad -a\le s\le a,\qquad
n(t)=(\cos\Omega t,\sin\Omega t,0),\qquad
e_\theta=\dot n/\Omega,\quad w(s)=\sqrt{1-\Omega^2s^2}.
\]
The induced metric of the worldsheet has diagonal entries \(-w(s)^2,1\). A Nambu–Goto string with tension \(\tau>0\) has worldsheet action \(-\tau\int w(s)\,dt\,ds\). Add the relativistic point mass action at both boundaries. This is the rotating straight-string solution with massive endpoints of the classical action. [Sonnenschein and Weissman, preparation for the semiclassical expansion](https://arxiv.org/abs/1801.00798)

### Conservation and the energy condition

At each fixed time the spatial source is a measure on the rotating segment plus atoms at its ends. Each string density below is per unit \(ds\), paired with a spatial test function evaluated at \(X(t,s)\). The point masses contribute the ordinary positive-energy particle tensors at \(X(t,\pm a)\). A general line with comoving energy per unit length \(\varepsilon(s)\) and tension \(T(s)\) has
\[
T_{\rm line}^{00}=\frac{\varepsilon}{w},\qquad
T_{\rm line}^{0i}=\frac{\varepsilon}{w}\Omega s e_{\theta i},
\qquad
T_{\rm line}^{ij}=\frac{\varepsilon}{w}\Omega^2s^2 e_{\theta i} e_{\theta j}
 - T w n_i n_j.
\]
For the Nambu–Goto action one has \(\varepsilon=T=\tau\). The endpoint laboratory energy is \(m/w(a)\) each, with velocity \(\pm v e_\theta\).

The continuity equations follow by differentiating the pairings. The energy density is transported with the local velocity \(\dot X\). Differentiating momentum adds the inward force density \(-(\varepsilon/w)\Omega^2 s n_i\). The tension term contributes \(-T w n_i\,\partial_s f(X)\) in the weak momentum equation. Integration by parts matches the force density when
\[
(Tw)'=-\frac{\varepsilon\Omega^2s}{w}.
\]
It also matches the accelerations at both boundaries when
\[
T(a)w(a)=\frac{m\Omega^2a}{w(a)},\qquad T(-s)=T(s).
\]
These conditions yield exact distributional conservation \(\partial_\mu T^{\mu\nu}=0\) on the Minkowski background. Thus the massive ends select \(T(a)=\tau=m\Omega^2a/(1-v^2)\). For the Nambu–Goto string this fixes the constant tension and the bulk condition holds identically.

In a local orthonormal frame of the line its proper tensor is \(\operatorname{diag}(\varepsilon,-T,0,0)\). If \(\varepsilon\ge T>0\), contraction with any future causal test observer gives a future causal energy flux, since the energy component bounds the magnitude of the spatial component in that frame. This verifies the dominant energy condition, which is invariant under the transverse boost. The positive massive endpoint tensors satisfy the same condition. The boosted line times its positive spatial integration density, and the positive point contributions, preserve the future causal cone in this distributional formulation.

### Minimum energy and axial response at fixed endpoint motion

For a symmetric continuous \(\varepsilon\) and symmetric continuously differentiable \(T\) satisfying the conditions above, use the normalized longitudinal coordinate \(x=s/a\) on \([0,1]\). The conservation law becomes
\[
(1-v^2x^2)\frac{dT}{dx}=-v^2x(\varepsilon-T).
\]
Consequently \(T'\le0\) on this interval and \(\varepsilon(x)\ge T(x)\ge T(1)=\tau\). Define the conserved energy and the energy-weighted second moment by
\[
\begin{split}
E&=\frac{2m}{w(a)}+\int_{-a}^{a}\frac{\varepsilon(s)}{w(s)}\,ds,\\
I_E&=\frac{2ma^2}{w(a)}+\int_{-a}^{a}\frac{s^2\varepsilon(s)}{w(s)}\,ds,
\qquad J=\Omega I_E .
\end{split}
\]
The last identity follows from the angular momentum density of the rotating plane. Both integrals have nonnegative weights, with the energy weight strictly positive and the second-moment weight strictly positive off the center. They are minimized by the constant Nambu–Goto profile, \(\varepsilon=T=\tau\). Equality of either integral with its minimum forces \(\varepsilon\equiv\tau\), since a strict excess anywhere gives a positive excess on an interval by continuity. A strict excess at the center extends to neighboring nonzero radii and contributes to \(I_E\). The bound on \(T\) and \(\varepsilon\ge T\) then force \(T\equiv\tau\).

Integrating \((sTw)'=Tw-\varepsilon\Omega^2s^2/w\) and using the endpoint force shows
\[
\int_{-a}^{a}T(s)w(s)\,ds=\Omega J.
\]
The coefficient of the integrated tangential kinetic stress also equals \(\Omega J\), including the endpoints. The integrated spatial tensor is therefore \(\Omega J(e_\theta e_\theta^{\mathsf T}-nn^{\mathsf T})\). Directly, \(Q_{ij}=\int T^{00}x_i x_j\,d^3x=I_E n_i n_j\), so this tensor equals \(\ddot Q_{ij}/2\). For the Nambu–Goto solution the integrals give
\[
E_{\rm NG}=\frac{2m}{\sqrt{1-v^2}}+\frac{2\tau}{\Omega}\arcsin v,\qquad
J_{\rm NG}=\frac{\tau}{\Omega^2}\left[\arcsin v+v\sqrt{1-v^2}\right].
\]
Here the tension magnitude equals the entire tangential kinetic stress, including both the string and endpoints.

On the normal to the plane, the leading \(1/R\) retarded transverse-traceless field samples the common time \(u=t-R\). Using the sign convention of the ideal rotor calculation, its cross strain is \(-4G\Omega J\sin(2\Omega u)/R\), and its cross tide is \(-8G\Omega^3 J\sin(2\Omega u)/R\). The amplitude of each is minimized by \(J_{\rm NG}\) at fixed \(m,a,\Omega\). The ratio of their minimal amplitudes to the amplitudes of the classical ideal rotor with inertia \(2ma^2\) is
\[
\frac{J_{\rm NG}}{2ma^2\Omega}
 =\frac{\arcsin v+v\sqrt{1-v^2}}{2v(1-v^2)}
 =\frac{\int_0^1\sqrt{1-v^2 x^2}\,dx}{1-v^2}
 =1+\frac56v^2+O(v^4).
\]
The ratio increases strictly with \(v\), as the derivative of the integrand \(\sqrt{1-v^2x^2}/(1-v^2)\) with respect to \(z=v^2\) equals
\((2-(1+z)x^2)/(2(1-z)^2\sqrt{1-zx^2})>0\) for \(0<z<1\). This amplitude comparison uses the same endpoint motion for both sources.

There is also an exact relation between the two excess charges. On the normalized half segment set \(k=v^2\), \(w=\sqrt{1-kx^2}\), and define
\[
\mathsf E=\int_0^1\frac{\varepsilon-\tau}{w}\,dx,\qquad
\mathsf I=\int_0^1\frac{x^2(\varepsilon-\tau)}{w}\,dx.
\]
The physical excess energy is \(2a\mathsf E\), and the excess energy-weighted second moment is \(2a^3\mathsf I\). Subtracting the constant Nambu–Goto tension from the conservation equation gives
\([(T-\tau)w]'=-kx(\varepsilon-\tau)/w\).
Integration after multiplying by \(x\) yields \(\int_0^1 w(T-\tau)\,dx=k\mathsf I\), with vanishing end terms. Since \(\int_0^1 w(\varepsilon-\tau)\,dx=\mathsf E-k\mathsf I\),
\[
\mathsf E-2k\mathsf I=\int_0^1 w(\varepsilon-T)\,dx\ge0.
\]
Equality implies \(\varepsilon=T\) everywhere by continuity, then the conservation equation and the boundary value give the Nambu–Goto profile. Equivalently, the physical excess energy bounds twice \(\Omega\) times the excess angular momentum.

A nonconstant positive line stress with the same boundary force can be constructed for each \(d>0\) by setting
\[
\varepsilon-T=d(1-v^2x^2),\qquad
T(x)=\tau+\frac{v^2d}{2}(1-x^2).
\]
The normalized conservation equation is then a polynomial identity. Since the energy density exceeds the minimum everywhere, \(E\), \(I_E\), \(J\) and the magnitude of the integrated tension all strictly increase. This construction prescribes an equilibrium stress profile subject to the energy condition. The Nambu–Goto solution is a specific variational matter model within the comparison class.

The replay evaluates the line tensors and massive endpoints against all planar monomials up to degree six, with quadrature in \(s=\sin\alpha/\Omega\). It independently checks the closed-form charges, the integrated tension and excess-energy relations, and the nonconstant family using exact rational samples of the normalized conservation and boundary equations and numerical quadrature of the tensor pairings. It also exercises finite timelike and null observer fluxes for the dominant energy condition, and the failure of the local momentum tests when the line tension is omitted. For \(m=2\), \(a=1\), and \(v=3/5\), the minimum axial amplitude ratio is approximately \(1.462892069\). With \(d=3/7\) the additional energy is about \(0.909579253\) and the additional angular momentum about \(0.164991144\).

This classical periodic matter source is spatially compact and solves the flat-background Nambu–Goto equations with massive ends. The retarded waveform is a leading weak-field prediction at fixed motion. Emission of positive radiative energy entails backreaction on an isolated gravitating system at higher order, so indefinite fixed rotation would require an appropriate energy balance. The comparison for arbitrary \(\varepsilon,T\) assumes only the equilibrium equation and energy bound in this straight rotating geometry. A causal constitutive dynamics for general line profiles is an additional physical requirement. The covariant gravitational dynamics of the material, the quantum spectrum and stress-transition matrix elements of a rotating string, and their derivation from the world operator remain open.

Run **`python3 ch39-rotating-relativistic-string.py`** from this directory.

## A single shared rotor excitation and collective graviton emission

The bound-rotor source above supplies an effective quadrupole transition. Couple it to the quantized transverse-traceless (TT) field in linearized gravity. Take identical planar rotors with a common normal \(\hat z\), fixed nominal centers \(z_j\hat z\), a moment of inertia \(I\), and angular momentum labels \(m=0,2\). In the even rotor sector \(H=L_z^2/(2I)\), the excitation energy is \(\hbar\omega=2\hbar^2/I\). Prepare one excitation with amplitudes \(c_j\), so that

\[
|\psi\rangle=\sum_{j=0}^{N-1}c_j|0,\ldots,2_j,\ldots,0\rangle,\qquad
\sum_j |c_j|^2=1 .
\]

All branches have the same free internal energy and axial angular momentum \(2\hbar\). The radiative transition \(2\to0\) reaches the common internal ground state \(|0,\ldots,0\rangle\), so amplitudes from different sites can interfere. Translational, gravitational and support contributions must be accounted for in the full conserved system. The classical massive-endpoint string derived above has additional degrees of freedom. Here the matrix elements belong to the effective quantum rotor.

### Angular weight and the emitted count

The conserved rotor quadrupole has transition matrix \(Q_{ge}=(I/4)(\hat x+i\hat y)\otimes(\hat x+i\hat y)\). For an observation direction with inclination cosine \(\mu=\hat{\mathbf k}\cdot\hat z\) and azimuth \(\varphi\), use the polarization tensors \(\mathbf e_\theta\otimes\mathbf e_\theta-\mathbf e_\varphi\otimes\mathbf e_\varphi\) and \(\mathbf e_\theta\otimes\mathbf e_\varphi+\mathbf e_\varphi\otimes\mathbf e_\theta\), each of squared norm two. Their contractions with \(Q_{ge}\) are \((I/4)(1+\mu^2)e^{2i\varphi}\) and \((iI/2)\mu e^{2i\varphi}\). The angular probability density for one emitter, with respect to solid angle, is therefore

\[
\frac{p(\mu)}{2\pi},\qquad p(\mu)=\frac{5}{32}(1+6\mu^2+\mu^4),\quad
\int_{-1}^1 p(\mu)\,d\mu=1 .
\]

The long-wavelength quadrupole interaction gives the spontaneous emission rate \(\Gamma_0=2G\omega^5\|Q_{ge}\|^2/(5\hbar c^5)=GI^2\omega^5/(10\hbar c^5)\). The factor \(2/5\) is for the reduced mass quadrupole matrix of a transition. The emitted quantum carries energy \(\hbar\omega\) to leading order without recoil energy. This coupling assumes a resolved narrow line and \(\omega a/c\ll1\) for the size \(a\) of each rotor. [Quadrupole transition rate and field-theoretic derivation](https://arxiv.org/abs/gr-qc/0605052)

Put \(k=\omega/c\). The final translational and apparatus record at a given wave vector can be a unit vector \(|r_j(\mathbf k)\rangle\) that depends on the emitting site. To first order in the emission amplitude, the differential rate into the common internal ground state is

\[
\frac{d\Gamma}{d\Omega}
=\Gamma_0\,\frac{p(\mu)}{2\pi}
\left\|\sum_j c_j e^{-ikz_j\mu}|r_j(\mathbf k)\rangle\right\|^2 .
\]

For a common record the square is the absolute square of a scalar sum. With two emitters at \(0,D\) in the balanced excitation \((|2,0\rangle+e^{i\phi}|0,2\rangle)/\sqrt2\), put \(y=kD\). Assume the two records have a real direction-independent overlap \(\eta\in[0,1]\). The azimuth-integrated differential rate is \(\Gamma_0p(\mu)[1+\eta\cos(\phi-y\mu)]\). Its total rate and its signed difference between hemispheres are

\[
\frac{\Gamma}{\Gamma_0}=1+\eta A(y)\cos\phi,\qquad
\frac{\Gamma_{\mu>0}-\Gamma_{\mu<0}}{\Gamma_0}=\eta B(y)\sin\phi,
\]
\[
A(y)=\int_{-1}^1p(\mu)\cos(y\mu)\,d\mu,\qquad
B(y)=2\int_0^1p(\mu)\sin(y\mu)\,d\mu .
\]

The normalized angular overlap \(A\) is the same integral as for the free quadrupole packets, with \(A=j_0-10j_2/7+j_4/14\). For nonzero \(y\), positivity of \(p\) throughout the interval and the varying cosine imply \(|A(y)|<1\). For \(0<y\le\pi\), \(B(y)>0\) since the sine is positive in the open half interval. In particular,
\[
\left|B(y)-\frac{65}{96}y\right|\le\frac{55}{768}|y|^3 .
\]
Thus the count and direction imbalance read the two phase quadratures with separately calibrated factors. A direction distribution conditioned on exactly one graviton is normalized by \(\Gamma\). The dephased one-excitation mixture gives \(\Gamma_0\) and zero imbalance. [Existing quadrupole overlap and transfer](../interior-clock-mass/tt-retarded-tidal.md)

### Recoil records and an exact finite-separation obstruction

For independent center-of-mass packets, the translation \(e^{-i\mathbf k\cdot\delta\mathbf X_j}\) kicks packet \(j\) on emission. Write \(\chi_j(\mathbf k)\) for its expectation in the initial packet. The remaining recoil overlap between distinct emission sites factors into \(\overline{\chi_i(\mathbf k)}\chi_j(\mathbf k)\). The angular intensity then has the exact decomposition

\[
\sum_j|c_j|^2(1-|\chi_j|^2)+\left|\sum_j c_j\chi_j e^{-ikz_j\mu}\right|^2 .
\]

For identical isotropic Gaussian packets with coordinate variance \(\sigma^2\), \(\chi_j=e^{-\sigma^2k^2/2}\), and the angular Gram becomes \((1-\eta)\mathbf1+\eta G\) with \(\eta=e^{-\sigma^2k^2}\). Thus even a common-ground transition acquires a rate floor \((1-\eta)\Gamma_0\) from unobserved motional records in this model.

For the common-record Gram \(G_{ij}=A(k(z_i-z_j))\), a zero rate would force the continuous function \(\sum_j c_j e^{-ik z_j\mu}\) to vanish on the whole interval. Its derivatives at zero through order \(N-1\) give a Vandermonde linear system. Distinct \(z_j\) and \(k>0\) make this system invertible, so all \(c_j=0\). Consequently the common-record Gram is positive definite at any finite nonzero separation of distinct collinear centers and all nonzero normalized excitations have strictly positive total rates. The same derivative argument applies to fixed unit vectors \(r_j\) independent of direction by taking scalar projections. Direction-dependent records in general require their own overlap model.

### Small separation and the best collective suppression

For equally spaced centers \(z_j=jD\), take \(N=n+1\) and \(n\ge1\). The alternating binomial amplitudes \(c_j=(-1)^j\binom nj/\sqrt{\binom{2n}n}\) are normalized by Vandermonde's binomial identity. Their amplitude is proportional to \((1-e^{-iy\mu})^n\). Their normalized total rate \(R_n=\Gamma/\Gamma_0\) has the exact expression and uniform bracket

\[
R_n(y)=\frac{4^n}{\binom{2n}n}\int_{-1}^1p(\mu)\sin^{2n}(y\mu/2)\,d\mu,
\qquad
0\le\frac{M_{2n}y^{2n}}{\binom{2n}n}-R_n(y)
 \le\frac{n M_{2n+2} y^{2n+2}}{12\binom{2n}n},
\]
\[
M_{2n}=\frac5{16}\left(\frac1{2n+1}+\frac6{2n+3}+\frac1{2n+5}\right).
\]

Indeed \(0\le x^2-\sin^2 x\le x^4/3\). The difference of the \(n\)-th powers is at most \(n(x^2)^{n-1}x^4/3\), by factoring the difference and bounding each term by \((x^2)^{n-1}\). This gives the bracket after angular integration. For these prescribed amplitudes the surviving rate has exact leading order \(y^{2n}\). Independent Gaussian recoil changes the rate to \(1-\eta+\eta R_n\) in units of \(\Gamma_0\).

The best small-separation rate permits amplitudes that depend on separation. For arbitrary distinct dimensionless centers \(x_j\) and \(N=n+1\), write the dimensionless positions \(kz_j=\epsilon x_j\), and set
\[
V_{rj}=x_j^r,\quad
\beta=V^{-1}e_n,\quad
h_n=\min_{\deg q<n}\int_{-1}^1p(\mu)|\mu^n-q(\mu)|^2\,d\mu .
\]
Here \(r,j=0,\ldots,n\) and \(e_n\) is the last standard coordinate vector. The monic orthogonal polynomial norm \(h_n>0\) is determined by the positive angular weight. For the common-record matrix \(G_\epsilon=[A(\epsilon(x_i-x_j))]_{ij}\), the sharp smallest-eigenvalue limit is
\[
\lim_{\epsilon\to0,\ \epsilon\ne0}
\frac{\lambda_{\min}(G_\epsilon)}{\epsilon^{2n}}
=\frac{h_n}{(n!)^2\|\beta\|^2}.
\]

To see the limit, put \(f_j(\mu)=e^{i\epsilon x_j\mu}\) and
\(g_r=\epsilon^{-r}\sum_j (V^{-1})_{jr} f_j\).
Taylor expansion through order \(n\) and the equations \(V V^{-1}=\mathbf1\) give uniform convergence to \((i\mu)^r/r!\) on the angular interval. The matrix \(C_\epsilon=V^{-1}\operatorname{diag}(\epsilon^{-r})\) transforms the Gram to \(K_\epsilon=C_\epsilon^*G_\epsilon C_\epsilon\). This converges to the positive definite weighted polynomial Gram \(K_0\). The last diagonal entry of \(K_0^{-1}\) is \((n!)^2/h_n\), since the orthogonal residual of its last basis function has squared norm \(h_n/(n!)^2\). It follows that
\[
\epsilon^{2n}G_\epsilon^{-1}
=(\epsilon^n C_\epsilon)K_\epsilon^{-1}(\epsilon^n C_\epsilon)^*
\ \longrightarrow\ \frac{(n!)^2}{h_n}\,\beta\beta^* .
\]
The largest eigenvalue of this limit equals \((n!)^2\|\beta\|^2/h_n\), and reciprocation yields the claimed smallest eigenvalue asymptotic. For independent identical Gaussian packets the minimum of the recoil-modified Gram is exactly \(1-\eta+\eta\lambda_{\min}(G_\epsilon)\).

For example, \(N=3\) and \(x_j=j\) give \(\beta=(1/2,-1,1/2)\). The even weight yields \(h_2=M_4-M_2^2=40/441\), since \(M_2=11/21\) and \(M_4=23/63\). The sharp coefficient is \(20/1323\) of \(\epsilon^4\). The fixed binomial state's coefficient is \(M_4/6=23/378\), larger because it leaves a component along the constant polynomial.

### Model conditions and replay

This is a one-graviton emission probability in a specified bound-source model, which uses the quantized linear TT interaction and a common final internal state. The first-order count law needs a weak transition probability over the effective observation interval, and the frequency must be resolved on the scale of the transition. Matched line shapes and sufficiently small recoil-energy and Doppler corrections are required for the monochromatic angular factors. A finite common bandwidth averages these factors over the emitted spectrum, and any unresolved, site-dependent apparatus motion enters the record overlap. Finite-time preparation and readout require their own conserved dynamics. An exponential collective lifetime or a Markovian master equation requires additional assumptions beyond the initial emission rate. A complete relativistic quantization of the rotating string and the gravitational backreaction remain open. [Collective gravitational radiance and weak-field open dynamics](https://arxiv.org/abs/1701.04122)

The coalescent limit compares dimensionless positions relative to the wavelength. In a physical family the rotors must remain distinct localized emitters with sizes small relative to their separation and wavelength. To preserve the leading common-record suppression, the recoil floor must also be below the intended order in \(\epsilon\). For example, at fixed \(n\) the Gaussian floor is of order \((\sigma k)^2\) for small \(\sigma k\), and preserving the leading coefficient requires \(\sigma k=o(|\epsilon|^n)\).

The replay contracts both TT polarizations explicitly, integrates the two-emitter direction and count laws, tests thirty binomial configurations, and rebuilds ninety recoil-record vectors. Four sets of distinct centers use rational polynomial moments and a 90-digit cosine-moment series to evaluate and invert the full Gram at three small separations. The Rayleigh quotient in the \(\beta\) direction and the trace bound the largest scaled inverse eigenvalue from below and above. This brackets the rescaled smallest eigenvalue, with a separate closed-form eigenvalue check in the three-site reflection-symmetric case.

Run **`python3 ch39-collective-graviton-emission.py`** from this directory.

The [retarded exchange and detuning replay](collective-graviton-exchange.md) extends this initial-rate calculation to collective exponential decay in a common-carrier Markov model. It quantifies the untuned quadratic modal rate and the calibrated middle-frequency shift that recovers the quartic rate.

The [finite radiation dilation replay](finite-radiation-dilation.md) gives the minimum closed unitary dimension for matching the complex survival amplitudes at successive times. A strict three-emitter contraction needs ten states including the vacuum over two intervals, and an eight-state model necessarily exhibits a quantitative return or amplitude discrepancy.

The [sharp finite return replay](sharp-finite-return.md) gives a two-time realizability criterion, sharp return bounds for every record-space dimension and individual singular-value floors. The tuned three-emitter return scales quadratically, cubically or quartically with spacing for total dimensions seven, eight or nine, respectively.

The [finite-band survival amplitude replay](survival-bandwidth.md) determines the sharp two-hold Markov discrepancy under a calibrated spectral bandwidth, finds the optimal small-rate phase, and constructs finite spectra with matching order of uniform approximation over finite horizons. It applies the bound to the odd and frequency-tuned dark radiation modes.

The [short-window minimax replay](short-window-minimax.md) gives the exact optimum over an entire time window of normalized length at most π. It identifies a symmetric three-slot minimizing spectrum, its one- or two-hold variational certificate and the half-period weak-rate coefficient, with a full-period counterexample to edge optimality.

The [survival-probability minimax replay](survival-probability-minimax.md) determines the exact phase-independent population discrepancy on the doubled-time short window. It realizes the optimum by two frequencies and bounds independent Bernoulli trial complexity with ideal or imperfect calibrated readout.

The [rate-independent survival replay](rate-free-survival.md) constructs fixed-time statistical certificates with a lower rate bound and an affine readout contrast that cancels unknown constant preparation and measurement offsets. It verifies conditional-label optimality, adaptive sample bounds and exact overlap for some hold geometries.

The [post-transient survival replay](late-window-survival.md) compares adjacent loss increments at three holds in a validated decay window. It gives the sharp affine distance, identifies exact overlap geometries, and verifies the weak-rate measurement powers and the calibrated local survival bound.

The [four-hold survival replay](four-hold-survival.md) gives a linear weak-rate contrast on any fixed short phase window, including late windows with exact three-hold overlap. It verifies a fourth-hold separation and inverse-square measurement scaling under affine readout with an interior noise floor.

The [sharp late four-hold replay](sharp-four-hold.md) optimizes the normalized contrast, gives an exact relaxed fit under its positivity conditions, and realizes the optimal weak-rate coefficient with three physical spectral frequencies.

The [physical four-hold remainder replay](four-hold-physical-remainder.md) proves that the finite-spectrum four-hold error exceeds the relaxed fit by order \(\alpha^{5/3}\) at weak decay. It verifies a three-frequency construction and the positivity cutoff of the relaxed fit.

The [four-hold timing replay](four-hold-timing.md) tunes the sharp contrast for a common uncertain start and gives an exact small-error bound for setting-specific timing uncertainty. It verifies a single-setting advance that raises the closed contrast and a larger delay where the band-edge envelope fails.

The [finite-hold overlap replay](unbounded-spectrum.md) constructs a closed spectrum with at most twice the number of prescribed holds when the class has no common spectral width bound. An exact eight-slot example matches four exponential probabilities and returns at the next hold.

The [half-hold minimum band replay](half-hold-minimum-band.md) gives the least spectral width for matching the exponential survival probabilities at a half hold and a full hold. It verifies the transition from two edge frequencies to an occupied center and two edges, and compares both single-hold width bounds.

The [phase-resolved half-hold replay](half-hold-phase-band.md) gives the exact spectral width for a fixed complex half-hold amplitude and its square at the full hold. It verifies the unique three-slot spectrum, the free-phase optimum and a robust mismatch bound for probability-matching spectra.

The [exact phase-arc residual replay](phase-arc-exact-residual.md) gives the full set of second-moment residuals at fixed half-hold amplitude as an intersection of two disks. It verifies the exact nearest residual and constructs spectra on the arc with at most three slots.

The [phase-resolved hold horizon replay](phase-hold-horizon.md) determines the sharp calibrated band for a sequence of exponential complex returns. It constructs finite spectra at the boundary and checks separation with finite amplitude errors.

[Paired finite-radius polarization calibration](paired-tidal-polarizations.md) gives the simultaneous cross and plus tide, its common causal source completion, and the covariance allowance for record-linked angular error.

[Local curvature interaction](ward-curvature-coupling.md) derives this stress from an electric and magnetic Weyl coupling at linear order. It gives an exactly silent exterior control for compact Ricci couplings and checks a restriction on interpreting the pulse as a canonical scalar.

[Free radial scalar collision](radial-scalar-ward-packet.md) generates the compact Ward coefficient with finite-energy matter fields and a local dynamical frame. It gives a signed two-pulse exterior tide with a zero interval between the pulses.

[Compensated scalar rotation](compensated-scalar-rotation.md) moves branch dependence to a causal finite-energy pointer. Including its stress gives a common scalar kinetic tensor and an independently calibrated Ward readout.

[Coherent scalar pointer write](coherent-scalar-pointer-write.md) starts from a common quantum state, computes the smeared sine response, and gives the optimal joint guessing rate when the same pointer must retain that response.

[Retarded scalar donor and pointer](retarded-scalar-donor-pointer.md) propagates both fields, certifies a cubic correction to the single-pass signal, and computes the energy exchanged with the prescribed switch.

[A dynamical scalar switch in flat FLRW](dynamical-switch-flrw.md) includes the switch in the matter equations and recomputes the fourth-order pointer and seventh-order expansion-rate response with exact rational coefficients.

[Kinetic-energy labels and Ramsey coherence](stress-labelled-ramsey.md) checks when parity-even stress labels preserve the quantum phase information in a sign-controlled pointer.

[Two retarded couplings with a common three-cell input](two-source-couplings.md) compares conserved-source laws at fixed scale and gives a finite-radius tidal calibration.
