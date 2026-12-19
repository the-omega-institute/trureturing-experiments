# Smoothness and the Hadamard out state on the coupled radiation branch

Take the positive small fixed coupling and the exact homogeneous solution of the massive Friedmann constraint with the repaired finite signed species list. Use the same physical fourth-order adiabatic subtraction and the boundary condition at future infinity. Time \(t\) is conformal. On the open late ray the metric is smooth, its late Laurent expansion holds with every finite number of derivatives, and the individual massive out states are Hadamard. The signed expectation and the smooth FLRW geometry solve the homogeneous equations in this fixed subtraction convention. [Existence at fixed coupling](../massive-friedmann-nonlinear/README.md) · [Laurent matching through the third derivative](../massive-friedmann-asymptotics/README.md)

## One smooth comparison

Set \(z=t^{-4}\). Let \(F(z)\) be a smooth realization of the formal series \(\sum_{j\ge4}b_jz^j\) of the fixed-coupling Laurent matching. One construction sums \(b_jz^j\chi(z/\delta_j)\), with \(\chi=1\) around zero and compact support. Choose each \(\delta_j\) small enough that the supremum norms of derivatives through order \(j-1\) of that summand are at most \(2^{-j}\). Put \(a_*=a_0+a_0'tF(t^{-4})\). The known matching makes \(\partial_t^l(a-a_*)=O_N(t^{-N})\) for \(0\le l\le3\) and every \(N\). Each symbol estimate can be extended back over compact subsets of a fixed late open ray by increasing its constant.

The exact normalized residual of \(a_*\) is rapidly decreasing together with every derivative. To see this, use the adiabatic expansion in the Laurent comparison with the smooth scaled jets \(t^{l-1}a_*^{(l)}\) as smooth functions of \(z\). Taylor coefficients of the integrated terms through any given order depend on those jets to finite Taylor order and agree with the Laurent construction. For differentiated remainder estimates take the trial frequency to higher order before taking observation derivatives. With \(Q=t+k\), a trial of order \(2n\) has a relative frequency-squared residual bounded by \(C_n(tQ)^{-2n-2}\). Its time derivatives of order \(l\) are bounded by the same estimate times \(t^{-l}\). The outgoing Volterra comparison bounds the first-jet errors by a relative \(O((tQ)^{-2n-1})\), in the units \(Q^{-1/2},Q^{1/2}\) for the two jets. Observation derivatives of these errors follow from the exact and trial oscillator equations. Each further derivative costs at most \(Q\), with residual forcing obeying the displayed trial bound. These bounds allow any fixed number of derivatives under the radial integral by increasing \(n\). The differentiated adiabatic terms have Taylor coefficients equal to the derivatives of the original formal series. The formal normalized constraint for \(a_*\) vanishes at all orders by the recursion for \(b_j\).

## Outgoing endpoints with a finite number of jets

For one species write \(U[a]=m_{\mathrm{field}}^2 a^2+\alpha a''/a\), \(q=U[a]-U[a_0]\), and use
\[
 Q_s=s+k,\qquad W^2=W_0^2+q,\qquad
 B_0=W_0'/(2W_0),\qquad d=(q'-4 B_0q)/(4W^2).
\]
Here \(W_0\) is the exact background phase frequency and \(A_k,B_k\) are the two normalized outgoing amplitudes of the exact basis. Write \(S=e^{2i\theta}B_k/A_k\), with \(\theta'=W\). Then
\[
 S'=2iWS+d(1-S^2),\qquad
 n=\frac{|S|^2}{1-|S|^2},\qquad C=\frac{S}{1-|S|^2}.
\]
In particular \(n=|B_k|^2\). The outgoing solution has \(|S|\le1/2\) on the late ray by the small integral of \(|d|\). Its crude bound is \(O(s^pQ_s^{-2})\) if \(|q^{(l)}|\le C_l s^{p-l}\) for \(l\le m\), where we use \(p=-14\) and \(m\ge1\). These are exactly the finite-jet bounds obtained if \(a\) matches \(a_*\) rapidly through derivative \(m+2\). Every derivative of \(a_*-a_0\) has order \(O(t^{-15-l})\).

For \(0\le j\le m-1\), initialize \(P_0=0\) and define
\[
 F_j=P_j'-2iWP_j-d+dP_j^2,\qquad P_{j+1}=P_j+\frac{F_j}{2iW}.
\]
Use \(P_{j+1}\) only when its defining jets exist. Algebra gives
\[
 F_{j+1}=\left(\frac{F_j}{2iW}\right)'
   +d(P_{j+1}+P_j)\frac{F_j}{2iW}.
\]
The remainder \(R_j=S-P_j\) therefore has the exact formula
\[
 R_j(t)=\int_t^\infty
  \exp\!\left(-2i\int_t^s W+\int_t^s d(S+P_j)\right)F_j(s)\,ds .
 \tag{1}
\]
The coefficients of \(P_j,F_j\) use at most \(q^{(j)},q^{(j+1)}\), respectively. The branch at infinity removes the homogeneous integration constant.

The symbol bounds, also with any fixed finite number of rescaled radial derivatives, are
\[
 |F_j(s)|\lesssim s^{p-j-1}Q_s^{-j-2},\qquad
 |P_j(s)|\lesssim s^{p-1}Q_s^{-3}\quad(j\ge1).
\]
For \(k\ge s\) the leading coefficient satisfies
\[
 k^{j+2}F_j(s,k)=-\frac{q^{(j+1)}(s)}{4(2i)^j}
                       +O(s^{p-j+1}k^{-2}).
 \tag{2}
\]
Indeed \(W-k=O(s^2/k)\), \(B_0=O(s/k^2)\), \(W\asymp Q_s\), and each iteration either differentiates the leading coefficient and adds \(1/(2ik)\), or gives terms at least two powers better in \(k\). For the unexpanded bound use \(\partial_s^l W=O(Q_s s^{-l})\) and \(\partial_s^l B_0=O(s^{-1-l})\) to the required orders. The first correction and its defect give \(|S|\lesssim s^{p-1}Q_s^{-3}\) when \(m\ge2\), while (1) gives \(|R_j|\lesssim s^{p-j}Q_s^{-j-2}\). In (1) the attenuation differs from one by \(O(t^{2p}k^{-4})\) for \(k\ge t\), using the crude bound on \(S\).

One radial norm gained from oscillation will be used below:
\[
 \|k^{j+2}R_j(t,k)\|_{L^2(k\ge t)}\lesssim t^{p-j+7/2}.
 \tag{3}
\]
Over \(t\le s\le k\), compare (1) with the free Fourier integral of the coefficient in (2). The phase difference is bounded by \(Cs^3/k\). The integrated errors from the amplitude and phase are bounded by \(C(t^{p-j+2}k^{-2}+t^{p-j+3}k^{-1})\), and the attenuation contributes at most \(Ct^{3p-j}k^{-4}\). The actual and free tails over \(s\ge k\) contribute \(O(k^{p-j})\). The full free Fourier integral has radial \(L^2\) norm at most \(C\|q^{(j+1)}\|_{L^2(s\ge t)}\) by Plancherel. These bounds give (3).

For two profiles with \(\partial_s^l(q_1-q_2)=O_N(s^{-N})\) through order \(m\), both the pointwise remainder and (3) have rapid bounds for their differences. More precisely the pointwise difference retains \(Q_s^{-j-2}\), and the norm retains \(k^{j+2}\). One can first put \(|\partial_s^l(q_1-q_2)|\le D s^{-L-l}\) for \(l\le m\), with \(L\) arbitrarily large. Local symbol differences follow by differentiating the formulas for \(W,d,P_j,F_j\). In (1) the phase difference on \(s\le k\) is bounded by \(C D t^{1-L}/k\). For the attenuation, the difference of crude outgoing amplitudes obeys \(|S_1-S_2|\le CD t^{-L}Q_t^{-2}\) by applying the Volterra integral inequality to the difference Riccati equation. Its source is bounded by \(|d_1-d_2|+2|W_1-W_2||S_2|\), and \(\int_t^\infty |d_1|(|S_1|+|S_2|)\) is bounded. In the free comparison, the difference of the amplitude or the defect phase has the same \(k\)-order as before and a rapid factor. On \(s\ge k\) one can bound the individual phase difference using \(\int_t^\infty|\Delta q|/Q_s\) and the original integrable tail. The result loses at most fixed powers of \(t\) depending on \(j\), which can be absorbed in \(L\). The same pointwise argument works for \(k\le t\). [First two endpoint terms and sharp occupation logarithm](../massive-occupation-endpoints/README.md)

## Observation derivatives of the occupation

For each observation time \(t_0\) form an auxiliary potential
\[
 q_{\mathrm{loc}}(s)=\chi(s-t_0)\sum_{l=0}^m
                     \frac{q^{(l)}(t_0)}{l!}(s-t_0)^l ,
\]
where \(\chi=1\) close to zero and has support in \((-2,2)\). It shares the point jets of \(W,d\) needed to evaluate \(\partial_t^r n(t_0)\) for \(0\le r\le m\). The higher-order symbol bounds for this auxiliary potential may grow polynomially in \(t_0\). Its support in the future variable has length two. Equations (1)–(3) still apply at \(t_0\) with polynomial bounds. Two auxiliary potentials constructed from the two profiles have rapid differences in every required jet on their common support. At observation the values of \(P_{m-1}\) for each actual potential and its auxiliary potential agree. Thus the difference of their exact \(S\) values at \(t_0\) has the \(k^{m+1}L^2(k\ge t_0)\) bound, and the difference of those errors between two profiles has the rapid version of that bound.

With the local jets fixed, \(n^{(r)}(t_0)\) is a smooth function of \((S,\bar S)\) obtained by the Riccati equation. For \(1\le r\le m\), its first two derivatives with respect to the real and imaginary parts of \(S\) are bounded by \(C_m\operatorname{poly}(t_0)k^{r-3}\) on \(|S|\le1/2\). The formula \(n'=2d\,\operatorname{Re}S/(1-|S|^2)\) exhibits one factor \(d\). Each further derivative preserves a factor \(d\) or one of its time derivatives at order \(k^{-2}\) and adds at most one factor of \(W=O(k)\). The coefficients for two sets of local jets differ rapidly with the same radial powers. For \(r=0\) the first derivative is \(O(\operatorname{poly}(t_0)k^{-2})\) on the segments joining the actual and auxiliary amplitudes by the crude bound on \(S\). The second derivative there is bounded, so changing the segment by a rapidly small difference of amplitudes also gives the factor \(k^{-2}\).

The auxiliary occupation and all its needed observation derivatives are \(O(\operatorname{poly}(t_0)k^{-6})\), with rapid differences at the same radial order. Indeed one can use \(P_{m+2}\) for that potential. Equation (1) bounds its remainder, and differentiating the remainder equation costs at most \(k\) per derivative through order \(m\). All derivatives of \(P_{m+2}\) start at \(k^{-3}\). The same bounds for a difference use the pointwise comparison following (3). The mean value formula applied to the map for \(n^{(r)}\) now gives
\[
 \int_{t_0}^\infty k^3 |n^{(r)}(t_0,k)|\,dk
       \le C_m\operatorname{poly}(t_0),\qquad
 \int_{t_0}^\infty k^3 |\Delta n^{(r)}(t_0,k)|\,dk=O_N(t_0^{-N})
 \quad (0\le r\le m).
 \tag{4}
\]
For example, multiply the error for \(r\ge1\) by \(k^3\) and use Cauchy–Schwarz with \(k^{m+1}\) times the remainder and the square-integrable multiplier \(k^{r-m-1}\). For \(r=0\) the multiplier is \(k^{-m}\). Low momenta satisfy the analogous polynomial and rapid bounds after integration over \(0\le k\le t_0\), by the pointwise outgoing equation. The high-cutoff tails in (4) tend to zero uniformly on compact observation intervals. The bounds follow from (3) and the explicit square-integrable multipliers, whose tail norms tend to zero.

## Derivative gain for the normalized energy

Remove the local third-derivative term from the exact normalized energy. Its remaining radial integrands consist of the terms with no mixing, the occupation with weight \(k^2P_{\mathrm{st}}(t,k)\), and the real part of the mixed term with weight \(k^2 M(t,k)\), summed over the species. Here \(P_{\mathrm{st}}\) denotes the standing energy bracket, of order \(Q_t\). The normalization contributes smooth bounded prefactors depending on the local metric. The terms without mixing are smooth radial-symbol functions of the first two metric jets after the subtractions described in the existence result. Their high-momentum cancellations are identities in these jets, so differentiating any finite number of times preserves radial integrability. Their \(m\)-th derivative needs only \(a^{(l)}\) for \(l\le m+2\) and obeys the rapid bound for a two-profile difference. The same derivative of the occupation energy follows directly from (4), since each of the needed derivatives of \(P_{\mathrm{st}}\) is bounded by a polynomial in \(t\) times \(Q_t\). [Exact standing bracket and local subtraction](../massive-friedmann-nonlinear/README.md#the-renormalized-energy-estimate)

In the mixed term write \(C=C_1+C_3\) using the future integrals
\[
 C_1=-\int_t^\infty d(s)e^{-2i\int_t^s W}\,ds,\qquad
 C_3=-2\int_t^\infty d(s)n(s)e^{-2i\int_t^s W}\,ds .
\]
Fix \(t_0\) and use a smooth future cutoff equal to one for \(s\le2t_0\) and zero for \(s\ge3t_0\). Keep the cutoff as a function of \(s\) fixed while differentiating. For the near part take \(m-1\) derivatives at fixed \(s-t\), then one at fixed \(s\). Only the first \(m-1\) derivatives can land on \(d(s)\), so at most \(q^{(m)}\) is required. If they land on the phase, the resulting \(W^{(l-1)}(s)-W^{(l-1)}(t)\) costs \(O(\operatorname{poly}(t_0)(s-t)/K)\) on \(k\asymp K\ge t_0\), also with finitely many rescaled radial derivatives. The last fixed-\(s\) derivative of the exponential costs \(K\).

For \(C_1\), use the free mixed coefficients
\[
 M_I=\alpha\mathcal H+O(\operatorname{poly}(t_0)K^{-2}),\quad
 M_R=-\frac{\alpha(X+\mathcal H^2)}{2k}
           +O(\operatorname{poly}(t_0)K^{-3}),\quad
 d(s)=\frac{q'(s)}{4k^2}+O(\operatorname{poly}(t_0)K^{-4}),
 \qquad X=a''/a .
\]
These expansions hold with the needed derivatives on the near triangle. At the free phase \(2k(s-t)\) both free products vanish in the signed sum, because \(\sum c_i\alpha_i m_i^2=\sum c_i\alpha_i^2=0\). The identities hold after the indicated derivatives, since \(q=m_{\mathrm{field}}^2(a^2-a_0^2)+\alpha(a''/a-a_0''/a_0)\). The relative phase defect is \(O(\operatorname{poly}(t_0)(s-t)/K)\). The near radial integrand after the final time derivative has bound \(C\operatorname{poly}(t_0)(K^{-1}+(s-t))\), before \(dk\), with the same radial-symbol bounds. Interpolate the phase for the defect term. Radial integration on smooth annuli supplies arbitrary factors \((1+K(s-t))^{-1}\), up to the explicit polynomial factors already displayed. Consequently the integrated shell is \(O(\operatorname{poly}(t_0)K^{-1})\). The moving endpoint is real after taking the real part. Its free imaginary term contributes zero and its free real term vanishes by the signed moments. Its remainder before \(dk\) has order at most \(K^{-2}\). For the two-profile difference, perform the free subtraction for each profile. Differences of local amplitudes and near phase defects obey the same estimates with a rapid factor. A derivative on the phase interpolation weight contributes at most a fixed polynomial in \(1+K(s-t)\), absorbed by more radial integrations.

The near \(C_3\) integral uses (4) for \(n^{(r)}(s)\), \(r\le m-1\). Here \(k^2M d^{(l)}\) is of order \(k^0\) on the triangle, the final phase derivative adds at most \(k\), and the fixed-lag phase derivatives are bounded by a polynomial in \(t_0\). Thus the interior and moving terms converge absolutely. The compact length of the lag range is \(O(t_0)\). Estimate (4), the local symbol differences, and \(\int_t^s|\Delta W|\le C\int_t^s |\Delta q|/Q_u\) give a rapid bound for the difference on this region.

In the separated future region keep \(s\) fixed for all observation derivatives. For \(C_1\), integrate repeatedly in the radial variable on high annuli. The derivative in \(k/K\) of the phase has size at least \(cK^2\log((s+K)/(t+K))\), and its higher rescaled radial derivatives are bounded by constants times this scale. For \(K\ge t\) and \(s\ge2t_0\) this scale is at least \(cKt_0\) near the observation point. The amplitude has \(d=O(s^{p-1}Q_s^{-2})\) before time differentiation, while the observation derivatives cost at most \(\operatorname{poly}(t_0)K^m\). This gives summable shells while retaining an integrable power of \(s\). Specieswise radial phase interpolation gives the same gradient and higher-derivative bounds for the difference, and all differentiated phase differences have the rapid bound by integrating \(\Delta W\). Low momenta are bounded directly over \(0\le k\lesssim t_0\) and have integrable time decay.

For separated \(C_3\) use the split
\[
 n_{\mathrm{app}}=\frac{|P_j|^2}{1-|P_j|^2},\qquad
 n_{\mathrm{res}}=n-n_{\mathrm{app}},\qquad j=m-1 .
\]
For each finite \(m\) use this split only for \(k\ge K_m\), where the endpoint symbol estimate makes \(|P_j|\le1/2\) uniformly on the fixed late ray. On the bounded momentum interval below \(K_m\) the outgoing equation gives direct integrable future bounds with constants depending on \(K_m\). Here \(n_{\mathrm{app}}\) is a radial symbol with decay \(O(s^{2p-2}Q_s^{-6})\) when \(j\ge1\) and is zero when \(j=0\). Radial integration for its contribution is the same as for separated \(C_1\). For \(j\ge1\),
\[
 |n_{\mathrm{res}}|\lesssim (|P_j|+|R_j|)|R_j|,
 \qquad
 \int_s^\infty k^m |n_{\mathrm{res}}(s,k)|\,dk\lesssim s^{2p-j-1}.
 \tag{5}
\]
On \(k\ge s\) the second bound follows from (3) with \(k^{m+1}R_j\), after bounding \(P_j,R_j\) pointwise by \(Cs^{p-1}k^{-3}\). The remaining radial multiplier is \(k^{-4}\). For \(k\le s\) use the pointwise bound \(C s^{2p-2j-6}\) for \(n_{\mathrm{res}}\). After \(m\) fixed-\(s\) derivatives, the contribution before \(ds\) for \(k\ge s\) is bounded by a polynomial in \(t_0\) times \(s^{3p-j-2}\), since \(k^2d(s)=O(s^{p-1})\) there. For \(t_0\lesssim k\le s\) it is bounded by that polynomial times \(s^{3p-j-5}\), by integrating \(k^{m+2}s^{p-3}|n_{\mathrm{res}}|\). For \(k\lesssim t_0\) use the same pointwise bound and the finite momentum volume. If \(j=0\), then \(m=1\) and the crude \(n=O(s^{2p}Q_s^{-4})\) gives absolute integrability in all regions. The two-profile bounds for (1)–(3) yield arbitrarily fast decay in \(s\) in the differences in (5), without a loss of radial order. Differences coming from observation coefficients and propagating phases instead provide a rapid factor in \(t_0\) with the original integrable future weight.

All these differentiated integrals converge locally uniformly with smooth radial partitions. Their zeroth-order limit equals the sharp-cutoff energy by the exact weighted existence argument. The extracted noncontact energy therefore has \(m\) continuous derivatives and its \(m\)-th derivative differs rapidly for the two profiles. The same proof applies at each compact observation interval on the late ray with constants adjusted there.

## Closing the bootstrap

Write the normalized Friedmann equation with the extracted local term as
\[
 \mathcal G[a]-\epsilon\lambda[a]a'''-\epsilon\mathcal R[a]=0 .
\]
Here \(\mathcal G\) uses the first metric jet, \(\mathcal R\) is the remaining energy just estimated, and \(\lambda[a]\) is smooth in the first metric jet with \(\lambda[a]\asymp t^{-2}>0\). The lower-jet part of \(X'\) is included in \(\mathcal R\). For \(a_*\) the left side is a smooth rapidly decreasing residual. Suppose \(a\) is \(C^{m+2}\) and matches \(a_*\) rapidly through this order. The constraint solved for \(a'''\) has a \(C^m\) right-hand side, so \(a\) is \(C^{m+3}\). On subtracting the comparison equation and differentiating \(m\) times, the coefficient of the new difference \(a^{(m+3)}-a_*^{(m+3)}\) is \(-\epsilon\lambda[a]\). All other terms are rapidly decreasing. For the coefficient terms this follows from the lower-jet matching and the symbol bounds of the smooth comparison. For \(\mathcal R\) it follows from the two-profile estimate. Division by the coefficient loses only a fixed power of \(t\) for this fixed positive \(\epsilon\). Starting at \(m=1\) gives rapid matching through each finite derivative order. This proves the smooth differentiated expansion for the particular coupled branch. [Non-Hadamard histories in the ambient finite-weight class](../massive-friedmann-regularity/README.md)

## Exact state and stress

For one massive species set \(\Omega=(k^2+U[a])^{1/2}\), \(\zeta=(t\Omega)^{-1}\). On one fixed sufficiently late open ray \(\Omega\asymp t+k\), \(\Omega'\ge0\), and \(|\partial_t^l\Omega|\le C_l\Omega t^{-l}\) for each finite \(l\). The symbol estimates hold on that same open ray by choosing its left endpoint inside the smooth region and extending each finite estimate over the compact bridge. Positivity and monotonicity follow from the leading positive mass term and the matched metric derivatives.

Use Pirk's adiabatic iteration starting at \(V_0=\Omega\):
\[
 V_{n+1}^{2}=\Omega^2-\frac{V_n''}{2V_n}
                          +\frac34\left(\frac{V_n'}{V_n}\right)^2 .
\]
Inductively \((V_n-V_{n-1})/\Omega=O(\zeta^{2n})\), with derivative \(l\) bounded by the same expression times \(t^{-l}\). In the recursion two new derivatives contribute \(t^{-2}\) and division by \(\Omega^2\) gives the extra \(\zeta^2\). For each fixed \(n\), sufficiently large \(k\) gives positive iterates on the same ray. The trial normalized mode \(v_n=(2V_n)^{-1/2}e^{-i\int V_n}\) has relative frequency-squared residual \(O(\zeta^{2n+2})\). Its absolute residual divided by \(V_n\), the Volterra weight, has future integral bounded by
\[
 C_n\int_t^\infty s^{-2n-2}\Omega(s,k)^{-2n-1}ds
 \le C_n'\zeta(t,k)^{2n+1}.
\]
The last inequality uses monotonicity of \(\Omega\). The sine and cosine kernels in the trial basis give the two first-jet errors \(O(\Omega^{-1/2}\zeta^{2n+1})\) and \(O(\Omega^{1/2}\zeta^{2n+1})\). The Volterra solution is the exact mode already used in the constraint. The trial and exact-basis phases have integrable discrepancy at infinity, and the outgoing normalization fixes both amplitudes there. This follows from \(V_n-\sqrt{W_0^2+q}=O(t^{-2}/(t+k))\) and the corresponding first-jet bounds. Higher time derivatives of the first-jet errors follow from the oscillator and its trial defect, at the cost of at most \(\Omega\) per derivative.

In phase-invariant form, \(v(t_1,k)\overline{v(t_0,k)}\) has the asymptotic series represented by the trial products \(e^{-i\int_{t_0}^{t_1}V_n}/[2\sqrt{V_n(t_0)V_n(t_1)}]\), with all fixed finite time derivatives to any required ultraviolet order by increasing \(n\). This is the infinite-order criterion in Pirk's Eq. (12a) for the spatially flat Robertson–Walker state on \(\mathbb R^3\). It gives the Hadamard property for each positively normalized species state. [Pirk, *Hadamard states and adiabatic vacua*](https://arxiv.org/abs/gr-qc/9211003)

The stress still uses the prescribed subtraction based on \((k^2+m_{\mathrm{field}}^2a^2)^{1/2}\), with the curvature potential counted at degree two. Expanding the frequency recursion in this degree gives the degree-zero, -two and -four terms of the original stress. The same Volterra estimates with arbitrarily high trial order prove locally uniform ultraviolet convergence of both subtracted components and their differentiated integrals. The retained symbols start at degree six. The exact mode stress conserves at each fixed momentum and each of the three subtracted orders conserves separately. To see the latter directly, the off-shell divergence is proportional to the oscillator residual multiplied by \(\operatorname{Re}[v_n(\bar v_n'-\mathcal H\bar v_n)]\), which has adiabatic degree one. Taking high enough residual order gives zero through degree five and yields the three conservation identities. Thus the subtracted energy is the same sharp- and Abel-cutoff energy used in the constraint, and the exact subtracted pressure is its conserved partner. Differentiating the Friedmann constraint gives the homogeneous spatial equation with that pressure, since the scale factor is expanding and the radiation and conformal-anomaly background sector is conserved. Stability under inhomogeneous perturbations and a positive realization of the signed total stress remain open.

## Replay

Run `python3 ch39-massive-friedmann-hadamard.py`. For the auxiliary model \(W=k\), \(d=e^{-t}/k^2\), the script substitutes a convergent power series in \(e^{-t}\) directly into the Riccati equation and independently evaluates the differential-defect iteration for the endpoints. It checks the leading coefficients and the successive inverse-momentum orders through four iterations. This replay tests the endpoint recurrence. The full coupled estimates use the physical \(W,d\) above.
