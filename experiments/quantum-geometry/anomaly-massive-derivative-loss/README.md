# Derivative loss in the massive Friedmann update

Use the expanding low-curvature conformal-anomaly radiation branch of flat FLRW as the background. Prepare each massive scalar in its exact future out state. Take a finite signed list with weights \(c_i\), masses \(m_i>0\), and \(\alpha_i=6\xi_i-1\) satisfying
\[
 \sum_i c_i=\sum_i c_i m_i^2=\sum_i c_i\alpha_i
 =\sum_i c_i\alpha_i^2=\sum_i c_i m_i^2\alpha_i=\sum_i c_i m_i^2\alpha_i^2=0.
\]
These identities hold for the translated lists that preserve the two mass sums and the mixed heat moments. The fourth mass moment can be nonzero. Keep the physical-mass fourth-order adiabatic subtraction for the massive stress and the pre-existing anomaly sector and local gravitational couplings fixed. Assume the signed flat scalar cut \(\rho_{\rm S}\) is nonnegative and nonzero. The repaired list satisfies these assumptions. [Anomaly branch](../anomaly-radiation-tt-return/README.md#a-shared-semiclassical-background) · [Retuned stencils](../anomaly-stencil-midpoints/README.md#finite-construction-with-additional-stencils)

Use conformal time, \(\mathcal H=a'/a\), and \(X=a''/a\). For smooth time-compact homogeneous variations \(f=\delta a\) in a fixed compact late interval, the signed exact out energy has first variation
\[
 D\rho_{\rm out}[a]f
    =3\hbar C_0\,\frac{\mathcal H}{a^5}\,f'''
       +\mathcal R f,\qquad
 \|\mathcal R f\|_{C^0}\le C\|f\|_{C^2},\qquad
 C_0=\int_0^\infty\frac{\rho_{\rm S}(s)}{s^3}\,ds>0 .
 \tag{1}
\]
The variation uses the out vacuum for each perturbed scale factor. The highest derivative term persists arbitrarily late. On any standard \(C^r\) tail space with norm locally equivalent to the usual \(C^r\) norm on compactly supported perturbations, the direct Friedmann Picard update obtained by evaluating the massive stress on the previous scale factor and integrating the algebraic root loses two derivatives. This obstructs a direct same-space contraction for every fixed nonzero massive weight. The existence and stability of a coupled solution with the induced differential term included in the principal equation remain open.

## The local coefficient

For one mass and coupling put \(\omega^2=k^2+m^2a^2\), \(r=(ma/\omega)^2\), and \(U=m^2a^2+\alpha X\). The mode satisfies \(v''+(k^2+U)v=0\) with unit Wronskian. Its proper energy integrand has overall radial factor \(\hbar/(4\pi^2a^4)\) and bracket
\[
 |v'|^2+\omega^2|v|^2+\alpha\bigl(\mathcal H(|v|^2)'-\mathcal H^2|v|^2\bigr).
\]
For the local adiabatic comparison write \(W=\omega+w_2+w_4+\cdots\) and insert the first jets of \(v_W=(2W)^{-1/2}e^{-i\int W}\). The only \(X'\) in subtraction orders zero through four comes from the cross term involving \(w_2'\):
\[
 \left(\frac{\omega'}{4\omega^3}-\frac{\alpha\mathcal H}{2\omega^2}\right)
 (w_2')\big|_{X'}
   =-\frac{\mathcal H X'}{4\omega^3}\,(\alpha-r/2)^2 .
 \tag{2}
\]
Indeed \(w_2=(\alpha X-\omega''/(2\omega)+3(\omega'/\omega)^2/4)/(2\omega)\), so \((w_2')|_{X'}=(\alpha-r/2)X'/(2\omega)\). The term linear in \(w_4\) cancels in \((W+\omega^2/W)/2\). The terms with \(r,r^2\) in (2) have finite mass-independent radial integrals on scaling \(k=ma\,x\). Their signed coefficients vanish. The remaining radial integral is \(\int_0^K k^2\omega^{-3}dk=\log(2K/(ma))-1+o(1)\). Its divergent and common parts vanish by \(\sum c_i\alpha_i^2=0\). Subtracting this finite part from the energy contributes
\[
 -\frac{\hbar\,\mathcal H X'}{16\pi^2 a^4}
    \sum_i c_i\alpha_i^2\log m_i
    =3\hbar C_0\,\frac{\mathcal H X'}{a^4}.
 \tag{3}
\]
Any fixed unit can be used inside the logarithm since its signed coefficient sums to zero.

For the last equality put \(x_i=4m_i^2\), \(u_i=-2\alpha_i\). The scalar density is
\[
 \rho_{\rm S}(s)=\frac{1}{384\pi^2}
       \sum_i c_i(x_i+u_i s)^2(1-x_i/s)_+^{1/2}.
\]
On expanding the square, the \(x_i^2\) and \(x_i u_i\) pieces in the \(s^{-3}\) moment integrate to constants times \(c_i\) and \(c_i u_i\). Both sums vanish. The \(u_i^2\) piece has logarithmic finite part \(-u_i^2\log x_i\) up to a constant times \(u_i^2\), whose sum also vanishes. This gives \(C_0=-\sum_i c_i\alpha_i^2\log m_i/(48\pi^2)\). The moment converges since the list is gapped and the heat moments give \(\rho_{\rm S}(s)=O(1)\) at infinity. Strict positivity follows from continuity of the cut and positivity somewhere. This is the same constant by which the zero-momentum-subtracted flat scalar response approaches its ultraviolet limit. The finite local \(R^2\) coupling associated with that constant would change the subtraction convention of (1). [Flat scalar dispersion, Eqs. (2.1), (2.3) and (2.4)](https://arxiv.org/pdf/0907.0823#page=11)

## The finite mode response

Fix a compact time interval \([t_-,t_+]\) within the smooth branch. Variations vanish near its endpoints. The perturbed out state agrees with the unperturbed out state after the support, since the metrics there agree. Use a common ultraviolet cutoff and define the radial integrals
\[
 J=\int_0^\infty k^2 |v|^2dk,\qquad
 K=\int_0^\infty k^2(|v'|^2+(k^2+U)|v|^2)dk .
\]
Their finite parts at Abel cutoff \(\varepsilon>0\) are
\[
 J^{\rm fp}=\lim_{\varepsilon\to0}(J-Q_\varepsilon+U L_\varepsilon/4),\qquad
 K^{\rm fp}=\lim_{\varepsilon\to0}(K-P_\varepsilon-UQ_\varepsilon+U^2L_\varepsilon/8),
\]
where \(P_\varepsilon=\int_0^\infty k^3 e^{-\varepsilon k}dk\), \(Q_\varepsilon=\int_0^\infty (k/2)e^{-\varepsilon k}dk\) and \(L_\varepsilon=\int_1^\infty k^{-1}e^{-\varepsilon k}dk\). Use the same cutoff in \(J,K\). The asymptotic terms follow from the outgoing WKB expansion on the compact interval. The oscillator gives \((K^{\rm fp})'=U'J^{\rm fp}\), because the identities at cutoff respect both subtractions. The bare energy radial bracket is \(K-\alpha XJ+\alpha(\mathcal H J'-\mathcal H^2J)\). In the signed sum the \(\sum c_i\) term vanishes, as do the \(Q_\varepsilon\) and all \(L_\varepsilon\) terms except \(-a^4(\sum c_i m_i^4)L_\varepsilon/8\). The proper \(a^{-4}\) prefactor makes that remaining divergence metric independent. The adiabatic subtraction removes it. Thus the finite parts and the finite local difference from adiabatic subtraction give the exact renormalized energy. Equation (2) determines its third-derivative term and all other local terms use at most two derivatives.

For \(F(t)=|v(t)|^2\) and \(g=\delta U\), variation of constants with future data gives
\[
 \delta F(t)=2\int_t^{t_+}\operatorname{Im}
             \bigl(\overline{v(t)}^{\,2}v(s)^2\bigr)g(s)\,ds .
\]
At large \(k\) the uniform outgoing WKB expansion of the kernel on this compact time triangle is
\[
 k^2\overline{v(t)}^{\,2}v(s)^2
  =\tfrac14 e^{-2ik(s-t)}
   \left(1-\frac{i}{k}\int_t^sU(u)\,du
          +\frac{B(t,s)}{k^2}+O(k^{-3})\right).
\]
Here \(B\) is smooth. The error after one \(t\) derivative of the full expression is \(O(k^{-2})\) upon differentiating the displayed trial terms. For these estimates, expand the trial frequency and its phase through inverse cubic order, use the uniform Volterra estimate on the future ray, and transport the first jets across the fixed compact interval. The same estimates for a fixed smooth direction differentiated through first order in its amplitude follow from the compact support of the potential variation. This allows differentiation of the subtracted integrals. [Outgoing WKB estimates](../radiation-glued-massive-born/README.md#uniform-high-momentum-control)

The first term gives a common finite-part operator \(L_+\) on \(g\), with coefficient \(-1/4\) on the kernel \(1/(s-t)\), directed toward future times. In that finite part one subtracts a fixed smooth near-diagonal cutoff times \(g(t)\) from the numerator. The cutoff-dependent diagonal constant is common to all species. The map is bounded from compactly supported \(C^1\) to \(C^0\). After removing that term the mode remainder \(R_i\) is bounded from \(C^0\) to \(C^1\). Indeed the \(1/k\) integrals are bounded by \(C(1+|\log(s-t)|)\) off the diagonal. When one \(t\) derivative removes the inverse power of \(k\) from the first correction, it leaves the factor \(\int_t^s U=O(s-t)\), which controls the potential \(1/(\varepsilon+2i(s-t))\) singularity. The \(1/k^2\) term and the differentiated remainder give at worst an integrable logarithm. The exact imaginary kernel at the diagonal vanishes, and the subtracted remainder gives no boundary atom. Consequently \(\delta J_i^{\rm fp}=L_+g_i+R_i g_i\), with a uniform remainder bound for the fixed interval and list.

Varying the finite oscillator energy conservation identity and integrating back from \(t_+\) gives
\[
 \delta K_i^{\rm fp}(t)
 =g_i(t)J_i^{\rm fp}(t)+
   \int_t^{t_+}[g_i(J_i^{\rm fp})'-U_i'\delta J_i^{\rm fp}]\,ds .
\]
In the physical bracket the first term's \(\alpha_i\delta X\) factor cancels with the variation of \(-\alpha_i XJ_i^{\rm fp}\). All universal terms in \(\sum c_i\alpha_i\delta J_i^{\rm fp}\) and its time derivative cancel because \(g_i=m_i^2\delta(a^2)+\alpha_i\delta X\) and both \(\sum c_i\alpha_i m_i^2\) and \(\sum c_i\alpha_i^2\) vanish. In \(\sum c_iU_i' L_+g_i\), the residual universal term is exactly
\[
 (\sum c_i m_i^4)(a^2)'\,L_+\bigl(\delta(a^2)\bigr).
\]
It is bounded from \(C^1\) to \(C^0\) in the tested variation. The \(R_i\) terms and all remaining local first-jet terms are bounded from \(C^2\) to \(C^0\) in \(\delta a\). Combining (3) with \(\delta X'=f'''/a+\) terms of order at most two proves (1). The calculation retains the nonzero fourth mass moment of the base triple.

## The direct iteration

Consider the update formed by evaluating the signed massive energy on the input scale factor, inserting it with a fixed nonzero weight into the conformal-sector algebraic Friedmann root, and integrating once for a new scale factor. Linearize where the root is real and smooth on the compact interval. Its derivative with respect to the added energy is smooth and nonzero. If the update were locally Lipschitz into the same \(C^r\) norm, its directional derivatives along smooth compact perturbations with bounded \(C^r\) norm would be uniformly bounded in \(C^r\). Differentiating the integrated equation once and dividing by the smooth nonzero root coefficient would give a \(C^{r-1}\) bound on the energy variation. Lower-order variations from local algebraic factors are also bounded in that norm.

Use \(f_N=N^{-r}\chi(t)\cos(Nt)\) with a smooth compact cutoff \(\chi\) that equals one on the support of a nonnegative smooth test function \(\psi\). Choose the support where \(\mathcal H>0\). Pair the energy variation with \(\psi(t)e^{-iNt}\). By (1) the leading local derivative gives a nonzero constant times \(N^{3-r}\), with error \(O(N^{2-r})\). The \(C^{r-1}\) bound would instead give \(O(N^{1-r})\) by integration by parts. This is impossible for every finite integer \(r\ge1\). The result applies on a compact subinterval of any late ray and is insensitive to the endpoint used to match the conformal-time translation.

## Replay

Run the companion with Python 3. It checks the signed logarithmic spectral coefficient in a positive-cut fixture, the subtraction bracket, and the high-frequency scaling of the local response.
