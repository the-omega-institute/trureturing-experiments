# Equally spaced samples of the first winding coefficient

Use the #3349 bare massless oscillator with \(S=v_*=a_*=\hbar=P_\perp=1\), \(\kappa=1/2\), \(A=3\), \(\mu=0\), ray transverse momentum \((1,0)\), and \(p,p_0,\zeta\in[1,2]\). Put \(\ell=p/R\), \(\nu=1-3\ell/2\), \(L=1/\nu\), \(y=\sqrt{L^2+3x^{2/3}}\), \(f=((y+L)/(2L))^\nu\), \(c=1/f(1)\), \(\lambda=c^2/L\), \(\beta=x^\nu/(c^3f^3)\), and \(Q=\lambda^2x^{2\ell}f^4\). The row is \(h=|n_1|\ge1\) and \(M^2=m^2+k^2\). With \(T(1)=0\) and \(dT/d\log x=L/y\), the prepared state obeys
\[
 u_{TT}+Q(h^2+M^2\beta^2)u=0,\qquad
 (u,u_T)(1)=\frac{(1,-i\omega_*)}{\sqrt{2\omega_*}},\qquad
 \omega_*=\frac{\sqrt{h^2+M^2}}{L}.
\]
The zero-origin ray has longitudinal momentum \(\beta(x_c)\), where \(x_c=(\ell/(R\lambda))^{1/\ell}\). Its affine event is \(x_a=x_c v_R\), with \(G(v_R)=\zeta G(1)\) for the primitive \(G(v)=\int_0^v g(w)\,dw\) of the exact density in #3349. At the event, \(b=v_R^\ell\). The raw per-mode readout is \(\pi(|u_T|^2+h^2Q|u|^2)/\ell\). Centering subtracts the #3349 Hankel profile \(F(bh/R)\), and summing with \(R^{-3}\) gives \(D^c\). The derivative fixes \(R,\zeta\) and the mode and follows the charge-dependent preparation, ray and event. [Continuous theorem and exact density and profile](oblique-first-harmonic-rate.md)

The sampling phase is \(\Theta_R(p)=2(\lambda/\ell+(4/9)[3\log(2/3)-\log R])\). Use \(a=4/9\), \(q=\log(2+R)\), \(H_*=\lceil R^{1/4}\rceil\), and the caps \(C_+=\lfloor R^2\rfloor\) and \(C_-=\lceil R^2\rceil-1\). For either cap each admitted mode satisfies \(M^2\le C_\pm-h^2\). The same integer membership is used at every charge in the winding and is held fixed under differentiation.

For an eligible winding from that theorem, set \(p_R(\theta)=\Theta_R^{-1}(2\pi N+\theta)\). Define the sampled coefficient of the exact derivative by
\[
  \mathcal S_K D=\frac1K\sum_{j=0}^{K-1}
    e^{-2\pi i j/K}(\partial_p D)\bigl(p_R(2\pi j/K)\bigr).
\]
The \(K\) sample phases include the first endpoint. The anchor \(p_0\) and the winding have the same eligibility condition as in the continuous theorem. The charge derivative of the affine readout fixes \(R,\zeta\) and the mode and follows the exact ray and event.

Let \(K=\lfloor R-R^{1/3}\rfloor\). For any selection \(J\) of complete signed bottom rows and any charge-independent subset of the high modes,
\[
  \mathcal S_K D^c=\mathbf1_{1\in J}c_1(p_0)+O(R^{-2/3}),\qquad
  c_1(p)=-\frac{4\pi a\overline{S_1}}{p^2(1-ia)},\quad
  S_1=\frac{\Gamma(1-ia)^2(a/2)^{2ia}}{2\pi a}.
\]
The estimate holds for both sharp caps. It gives the raw affine coefficient on the bottom band as well. For the cone \(h\ge1,\ m\ge1,\ 0\le k<m,\ M^2\ge9h^2\), the coefficient is \(c_1(p_0)/16+O(R^{-2/3})\) at the affine event and at the single anchored proper deadline, for the centered and raw readouts. The upper estimates are uniform in the parameters, eligible winding, cap and allowed membership.

## Signed aliases and the upper bound

For any integer rule \(K/R\to1\), write \(A_h(p_0)=R^{-2}\sum U_{h,m,k}(p_0)\), summing the admitted modes with their actual longitudinal signs. Here \(U\) is the divided-by-\(R\) complex fast amplitude from #3349 after extraction of \(e^{ih\Theta_R}\). A missing row has amplitude zero. The signed factors after first-coefficient demodulation have frequencies \(h-1\) and \(-h-1\). The conjugate term uses the conjugate amplitude even when the lattice membership contains just one sign of \(n_1\). The average of a frozen harmonic is one for a frequency divisible by \(K\) and zero otherwise. Since \(h\le R\) and \(2K>R+1\) eventually, the only extra frozen terms are
\[
  \mathcal S_K D^c
  =\mathbf1_{1\in J}c_1(p_0)+\overline{A_{K-1}(p_0)}
     +A_{K+1}(p_0)+O(R^{-2/3}).
\]

To bound slow variation, let \(f_j\) be the amplitude at the \(j\)th charge, \(z=e^{2\pi i n/K}\), and \(d_n=\operatorname{dist}(n,K\mathbb Z)\). Cyclic summation gives
\[
  (1-z)\sum_{j=0}^{K-1} f_j z^j
    =\sum_{j=0}^{K-1}(f_j-f_{j-1})z^j,\qquad f_{-1}=f_{K-1}.
\]
The inverse winding is monotone and lies within \(O(R^{-1})\) of \(p_0\). The variation across successive nodes, including the closing jump, is \(O(L_h/R)\) for a \(p\)-Lipschitz bound \(L_h\). For \(d_n>0\), \(|1-z|\ge4d_n/K\), so the grid average is \(O(L_h/(R d_n))\). At residue zero freezing costs \(O(L_h/R)\). Row one uses the uniform first-row estimate and the disk or sector moment in #3349. Its leading term varies by \(O(R^{-1})\) and its frozen negative-frequency partner averages to zero for \(K\ge3\).

For the other bottom rows \(L_h=O(hq^3)\) and \(d_n=|n|\) eventually. The high rows have \(L_h=O(q^3)\). Each nonzero distance in the high band has bounded multiplicity because \(h\le R\) and \(K/R\to1\). Thus the sum of their reciprocals is \(O(\log R)\). With \(O(R^2)\) transverse entries per row and the derivative remainders of #3349, the bottom and high costs are respectively \(O(q^3H_*/R)\) and \(O(q^4/R)\). Freezing either alias adds at most \(O(q^3/R)\). These errors are \(o(R^{-2/3})\). The bottom raw profile derivative is \(O(H_*/R^2)\).

For an admitted alias row, \(0\le C_\pm-h^2\le2R(1+\max(R-K,0))\) and its bounding square contains \(O(1+C_\pm-h^2)\) points per sign. The high fast amplitude is bounded per mode. Hence the error from the original affine target is
\[
  O\left(R^{-2/3}+\frac{1+\max(R-K,0)}{R}\right).
\]
For the stated floor rule \(R^{1/3}\le R-K<R^{1/3}+1\). The alias-free threshold in the near-\(R\) range is exactly \(K=h_{\max}+2\) for the full positive-row cap, where \(h_{\max}=\lfloor\sqrt{C_\pm}\rfloor\). In particular \(\lfloor R\rfloor+2\) suffices for both caps. At integer \(R\), the strict cap already has threshold \(R+1\), since it excludes the axial row \(h=R\).

## Exact integer choices

Write \(s=R^2\). The caps satisfy \(0\le s-C_+<1\) and \(0<s-C_-\le1\). The split satisfies \(0\le H_*-R^{1/4}<1\), with \(H_*=\min\{h\ge1:h^8\ge s\}\). The last row of each cap is its integer square root. With an interval enclosure of \(s\), a cap or split is certified when both ends give the same integer. Equality shells use the exact cap membership.

For an exact rational \(R\), binary search for the greatest integer \(k\) satisfying \(0\le k\le R\) and \((R-k)^3\ge R\). If the input is an exact squared radius \(s\ge1\), the same search on \(0\le k\le\lfloor\sqrt s\rfloor\) uses the rational comparison
\[
 s(s+3k^2-1)^2\ \ge\ k^2(3s+k^2)^2 .
\]
Expanding the cubic gives \((s+3k^2-1)\sqrt s\ge k(3s+k^2)\), whose sides are nonnegative on this domain. The error in the number of saved samples is
\[
 R-K=R^{1/3}+\rho,\qquad 0\le\rho<1.
\]
For integer \(R\), this gives \(K=R-\lceil R^{1/3}\rceil\) with equality in the cubic at perfect cubes. Let \(U_{\max}\) bound the affine divided-by-\(R\) fast amplitude on both alias rows. The total magnitude of the two frozen aliases is at most
\[
 \frac{36U_{\max}}{R^2}\bigl[1+2R(1+R^{1/3}+\rho)\bigr].
\]
Each admitted alias row contributes at most \(18(1+C_\pm-h^2)\) signed transverse entries, by bounding each disk by its integer bounding square. An absent row contributes zero. The tick rounding term adds less than \(72U_{\max}/R\) to this bound.

For the winding index, let \(a_\theta=\Theta_R(2)/(2\pi)\), \(b_\theta=\Theta_R(1)/(2\pi)\), and \(x_\theta=\Theta_R(p_0)/(2\pi)\), measured in turns. The phase eventually decreases strictly. With exact phases, clamp \(\lfloor x_\theta\rfloor\) to \([\lceil a_\theta\rceil,\lfloor b_\theta\rfloor-1]\) whenever that integer interval is nonempty. An unclamped anchor lies in the chosen turn. If an endpoint forces clamping, the anchor is within one turn of the nearer endpoint and within two of the farther endpoint. For phase enclosures \(a_\theta\le a_+\), \(b_\theta\ge b_-\) and \(x_-\le x_\theta\le x_+\), every integer in
\[
 \left[\left\lceil\max(a_+,x_+-2)\right\rceil,\
       \left\lfloor\min(b_-,x_-+2)\right\rfloor-1\right]
\]
certifies a full winding and the original \(4\pi\) anchor tolerance. Use any certified index in that interval. The integral index makes \(e^{ih\Theta_R(p_R(\theta))}=e^{ih\theta}\) for every integer row \(h\).

## Error from rounded sample coordinates

The exact result uses \(j/K\) turns with the exact demodulation weights at those phases. A dyadic implementation can take \(B\) to be the least power of two at least \((1+\lfloor R\rfloor)^3\) and set \(\widehat t_j=\lfloor Bj/K+1/2\rfloor/B\). This fixes the first endpoint, preserves the strict order and excludes the last endpoint since \(B>K\) for the large radii under consideration. It incurs at most \(1/(2B)\) turns or \(\pi/B\) radians of phase error. Invert \(\Theta_R\) at \(2\pi(N+\widehat t_j)\). A certified inverse charge with absolute error at most \(\eta\) increases the phase error bound to \(\Delta=\pi/B+M_\Theta\eta\), where \(M_\Theta=\sup_{[1,2]}|\Theta_R'|\). Keep the charges within the chosen winding. Taking \(\eta\le\pi/(B M_\Theta)\) gives \(\Delta\le 2\pi/B\).

For the affine readouts and the anchored proper cone, write the charge derivative on the winding as
\[
 b_0+2\operatorname{Re}\sum_{h=1}^{h_{\max}} A_h(p)e^{ih\Theta_R(p)}+e(p).
\]
The proper cone includes the transported fast term derived below, and its raw readout can include the constant \(b_0\) from the profile change. The first row uses its smooth leading coefficient and may also include the transported fast term. The bounds from #3349 and the transport estimate give \(\|e\|_\infty\le E=O(R^{-2/3})\). Let \(M_h\) bound \(|A_h|\) and \(L_h\) be its charge Lipschitz bound on the winding. The estimates give \(M_h=O(h)\), \(L_h=O(hq^3)\) on the bottom band and \(M_h=O(1)\), \(L_h=O(q^3)\) on the high band. For \(m_\Theta=\inf_{[1,2]}|\Theta_R'|>0\), the perturbation of the coefficient with the original demodulation weights is at most
\[
 2\Delta\sum_h\left(hM_h+\frac{L_h}{m_\Theta}\right)+2E .
\]
The phase term uses \(|e^{ih\alpha}-e^{ih\beta}|\le h|\alpha-\beta|\), and the charge term uses inverse Lipschitz continuity. The last \(2E\) accounts for two evaluations of the pointwise remainder. Since \(m_\Theta\asymp R\), the sum is \(O(R^2)\). The smooth part of the perturbation under the stated dyadic choice is \(O(R^{-1})\), and the rounded coefficient keeps the \(O(R^{-2/3})\) rate.

If each derivative evaluation has absolute error at most \(\epsilon_D\) and each computed weight differs from the original weight by at most \(\epsilon_w\), add
\[
 \epsilon_D+\epsilon_w\bigl(|b_0|+2\textstyle\sum_h M_h+E+\epsilon_D\bigr).
\]
Add any error in the final average separately. Using the weights at the rounded dyadic phases has \(\epsilon_w\le\pi/B\) before further arithmetic error. The displayed budget gives a conditional precision requirement for an oscillator solver. The replay certifies the rational grid arithmetic.

## Sharpness for arbitrary affine high-mode subsets

Along any near-\(R\) integer rule with \(d=R-K\ge0\) and \(d=o(R)\), take \(p_0=3/2,\ \zeta=1,\ J=\varnothing\), and \(h=K-1\). For large \(R\), this is a high row. Use one longitudinal sign and consider the square
\[
  |m|,|k|\le\left\lfloor\sqrt{R(d+1)/8}\right\rfloor .
\]
Since \(R^2-h^2=(d+1)(R+h)\), this entire square lies in both caps and has \(\asymp R(d+1)\) points. Uniformly on it, \(h/R\to1\) and \(M/h\to0\). In the exact affine frequency, at preparation \(T=0\),
\[
  (\partial_T\log\omega)_*
    =\ell+\frac{4z_1}{3(1-z_1)}+\frac{\nu M^2}{h^2+M^2}
    \longrightarrow\frac23,\qquad \omega_*/h\longrightarrow1 .
\]
The corrected optical preparation therefore gives \(|A|\to1\) and \(h|B|\to1/6\) uniformly. Indeed \(B_*=-i(\partial_T\log\omega)_*/(4\omega_*)+O(h^{-2})\), and the transfer error is \(o(h^{-1})\) on this row. At \(\zeta=1\) the affine \(b\) equals one. The normalized fast amplitude has limiting modulus \(a|C_L^0(1)|/(3p_0^2)>0\), using \(\Theta_R'/R\to-2a/p_0^2\) and the Hankel slice form from #3220. [Exact frequency](oblique-common-affine-plane.md) · [Preparation and slice estimates](oblique-resonant-low-potential-estimates.md)

For \(H=H_0^{(2)}\), the bilinear is \(C_L^0(t)=(\pi^2/4)t^2(H'(t)^2+H(t)^2)\). If it vanished at one, then \(H'(1)=\pm i H(1)\), which by the Bessel Wronskian gives \(J_0(1)^2+J_1(1)^2=2/\pi\). The alternating series give \(J_0(1)\ge3/4\) and \(J_1(1)\ge7/16\), yielding \(J_0(1)^2+J_1(1)^2\ge193/256>2/\pi\).

At the anchor choose a quadrant containing at least a quarter of these amplitudes and fix those modes for the entire winding. Projection onto the quadrant's central ray bounds the modulus of their sum below by \(1/\sqrt{2}\) times the sum of their moduli. This gives a conjugate alias of size \(\gtrsim(d+1)/R\) against a zero target. The other frequency has nonzero residue. On this single row, the per-mode freezing error, nonaliased leakage and normalized derivative remainder are \(o(1)\), so their sum is \(o((d+1)/R)\) with the same retained cardinality. This proves a worst-case error of order \(R^{-2/3}\) at the stated floor rule. More generally, nonnegative near-\(R\) savings must satisfy \(R-K=O(R^{1/3})\) for the uniform rate in this membership class. On integer radii the exact rule is \(K=R-\lceil R^{1/3}\rceil\), including off-cube radii. The lower bound concerns the equispaced first-coefficient estimator and arbitrary allowed affine high-mode subsets.

## The single anchored proper deadline on the cone

The cone has \(h\le R/\sqrt{10}\), so only the positive first harmonic can have zero residue for \(K/R\to1\). The affine sector moment and longitudinal sign count give the factor \(1/16\) from #3349. For the proper sample hold \(\tau_*=\int_0^{x_a(p_0)}du/y(p_0,u)\) fixed throughout. Let \(b_a,b_\tau\) be the affine and proper values of \(b\), and \(s_a,s_\tau\) the logarithms of the event locations. The identities for the two events in #3349 give, along the winding,
\[
  \Delta_b=\log b_\tau-\log b_a=O(q/R),\qquad
  \Delta_b'=s_a(p_0)/R-1/p_0+O(R^{-1}).
\]
Here the prime differentiates in \(p\). In particular \(s_{\tau,p}=O(R^{-1})\), while the affine identity \(\ell s_a=\log(\ell/(R\lambda))+\ell\log v_R\) gives the stated jet of \(\Delta_b\). The interval in \(\log b\) between the two events lies at exponentially small \(x\).

Transport the same affine-matched Hankel basis in \(\log b\) for \(X=(\sqrt\ell\,u,u_T/\sqrt\ell)\). With \(t=h/R\) its generator is \((X_2,-(bt)^2 X_1)\) up to superpolynomial errors, including one charge derivative. The exact generator is \((L/y)\bigl(X_2,-Q(h^2+M^2\beta^2)X_1/\ell^2\bigr)\). Here \(x^\ell=b\ell/(\lambda R)\), and the remaining geometric corrections contain positive powers of \(x\). Differentiation, including the moving endpoints, gives at most polynomial factors multiplying these powers. The affine initialization agrees with the current-one Hankel data to the same precision. Variation of constants on this short interval gives the fixed-deadline slice forms from the same Hankel column at \(b_\tau t\), to arbitrary inverse powers in \(C_p^1\). The uniform small-argument Hankel bounds suffice since \(1/R\le t\le1/\sqrt{10}\), \(b_a,b_\tau=1+O(q/R)\), and the logarithmic endpoint jets are \(O(q)\).

Let \(\Delta F\) and \(\Delta C\) be the changes of the diagonal and complex bilinear Hankel forms. In the variable \(v=\log b\), the \(v\)-derivatives of the forms are respectively \(2\pi(bt)^2|X_1|^2\) and \(2\pi(bt)^2X_1^2\) evaluated on the Hankel column. One further \(v\)-derivative of each obeys the same \(O(W(t))\) bound for \(W(t)=t^2(1+|\log t|)^2\), since \(X_1=O(1+|\log t|)\) and \(\partial_v X_1=X_2=O(1)\). Thus \(\Delta F,\Delta C=O(W(t)q/R)\) and their total charge derivatives are \(O(W(t)q)\).

With the affine coefficients \(A,B\) and \(|A|^2-|B|^2=1\), the centered energy change is
\[
  2|B|^2\Delta F+2\operatorname{Re}(A\overline B\,\Delta C)
\]
up to superpolynomial errors in \(C^1_p\). Write \(P=e^{-ih\Theta_R}A\overline B\) and let \(\alpha_h=1\) on the bottom band and \(1/h\) on the high band. The gauged coefficient bounds in #3349 give \(|P|,|B|^2=O(\alpha_h)\) and \(|P'|,|(|B|^2)'|=O(q^3\alpha_h)\). For the bottom bound use the common Hankel gauge for both coefficients and \(\Lambda_R'-\Theta_R'=O(R^{-1})\). The derivative terms with the phase held fixed sum after normalization to
\[
  O\bigl((q+q^4/R)\,R^{-3}\textstyle\sum W(t)\alpha_h\bigr)
    = O(q/R+q^4/R^2).
\]
The weighted sum is \(O(1/R)\) by \(W(h/R)\le C h/R\), the row count and \(H_*^2=O(R^{1/2})\). The remaining fast amplitude after division by \(R\) is \(ih(\Theta_R'/R)P\Delta C\). Its \(p\)-Lipschitz bound is \(O(hq^3)\) below \(H_*\) and \(O(q^3)\) above, by the two bounds on \(\Delta C\), the gauged jets and \(\Theta_R''=O(R)\). Its first-row contribution is \(O(q/R)\) by absolute summation. The cyclic variation estimate controls the other fast terms with no extra alias on the cone.

For the raw readout the additional profile derivative equals
\[
  \left(s_a(p_0)/R-1/p_0\right)R^{-3}
      \sum_{\rm cone}G(h/R)+O(q^2/R),\qquad G(z)=zF'(z).
\]
This follows from the endpoint jet, bounded logarithmic derivative of \(G\), and \(b_a,b_\tau=1+O(q/R)\). Its constant term has zero sampled coefficient. The fixed-deadline argument uses derivative bounds on the transported slice forms, since the continuous integration-by-parts estimate alone gives a bound on an integral of the derivative.

## Cap comparison and replay

At noninteger \(R^2\) the caps agree. For \(R^2=N\) integer, their difference for complete signed affine rows is the exact shell
\[
  2R^{-3}\sum_{h\in J_{\rm rows},\ h^2\le N}
     d(N-h^2)\,\partial_p E^c_{h,N-h^2},\qquad
  d(j)=\#\{(m,k):m^2+k^2=j\},\quad d(0)=1 .
\]
For selected modes use their actual selected signed shell multiplicities in place of \(2d\). The shell costs \(O_\epsilon(R^{-1+\epsilon})\) for the centered affine positive rows. On the bottom band it costs \(O_\epsilon(R^{-2+\epsilon})\). Indeed \(\omega_*\asymp R\) there on the shell and #3263 gives \(|B|=O(h^{-3}+(hR)^{-2}+R^{-15}+\omega_*^{-1})\), giving \(|\partial_p E^c|=O(R/h^2+h+q^3)\) on that shell. Summation over \(h<H_*\) and the sum-of-two-squares divisor bound give the bottom estimate. Above \(H_*\), the per-mode derivative is \(O(R)\), and there are at most \(R\) rows, giving the full estimate. These bounds apply to either projection by averaging terms of unit-modulus weight. The first-row shell is empty at even integer \(R\) by reduction modulo four. For even \(k\ge4\), \(R=k^2+2\) has the bottom shell point \((2,R-2,2k)\). [Bottom-row derivative and preparation bound](oblique-low-longitudinal-derivation.md)

The experiment lab is `trureturing-experiments/experiments/quantum-geometry/radiation-bare-spherical-cutoff`. The #3349 head is `3eab90729e772a867dce8bff3d86c934a66631df` and the continuous files at merge `e6ed9921b41de2612993a698472369b31d29c9dd` have the same bytes. Run the following with standard-library Python from the lab directory, or give an absolute path to the script.

~~~sh
python3 -IBS oblique-sampled-winding-check.py
~~~

The checker runs the pinned continuous checker, which verifies and replays the supplier programs against their recorded transcripts. Integers, fractions and polynomial identities check the caps, signed residues, cyclic variation, exact floor rule, interior witness, winding enclosures and dyadic phase rounding. The first 747 bytes of stdout are this arithmetic replay and have SHA-256 `3addfb6f37d93dcf7e81e3f24dd07a63044e39da33101e5a7e181f819c747358`. A successful run prints the finite fixture next and exits zero with empty stderr.

### Finite affine fixture

Use \(R=64,\ p_0=1,\ \zeta=3/2,\ (h,m,k)=(1,3,0)\). The mode lies in both caps and on the included ray of the cone. The arithmetic gives \(K=60\) and \(B=524288\). Directed phase evaluations with a rational Machin enclosure of \(\pi\) put the phase image near \([3.927575832587,8.460400870817]\) turns. They certify \(N=7\) as the last eligible full turn. On \([1,2]\), \(\Theta_R\) decreases and \(|\Theta_R'|<160\) for this fixture. Indeed, with \(m_1=\sqrt{1+3\nu^2}\),
\[
 \partial_\nu\log\lambda=\nu^{-1}-2\log((1+m_1)/2)-2(m_1-1)/m_1.
\]
Since \(61/64\le\nu<1\) and \(1<m_1\le2\), this gives \(|\partial_p\log\lambda|<5/R\). Then \(\Theta_R'=2(\lambda/\ell)(\partial_p\log\lambda-1/p)\) has the stated sign and bound.

The replay brackets the 60 exact sample charges, the excluded upper-phase endpoint and the 60 rounded sample charges to widths \(2^{-43}\). The first and final exact samples are near \(1.192147221794\) and \(1.055583046812\). The excluded endpoint is near \(1.053537329930\). With \(\eta=2^{-43}\), the rounded grid bound uses \(\pi/B+160\eta<2\pi/B\).

The measurement uses the represented midpoint of the rounded inverse bracket at node \(17\), at \(p\simeq1.149307602514\). The exact target angle is \(2\pi(17/60)\simeq1.780235837034\) rad, with weight \(e^{-2\pi i(17/60)}\simeq-0.207911690818-0.978147600734 i\). Direct phase bounds put the absolute residual relative to \(2\pi(7+17/60)\) below \(3.196\times10^{-6}\) rad. The affine ray angle \(\arctan(\beta(x_a)/\beta(x_c))\) is about \(0.903705630542\) rad, and the longitudinal carrier in #3349 has \(\Lambda_R-\Theta_R\simeq4.85792845\) rad at this charge.

The checker solves the rescaled affine integral by Simpson quadrature and uses RK4 on the oscillator and its fixed-\(T\) charge tangent. Central differences of the event supply \(T_{a,p}\) and \((\log b)_p\). The readout applies the prefactor and fixed-time state derivatives, the moving kinetic and longitudinal state terms, the fixed and moving longitudinal potential terms, and the Hankel centering derivative \(-[zF'(z)](\log b)_p\) at \(z=bh/R\). It compares the raw and centered derivatives with central differences of energies recomputed at the two displaced charges, each with its own preparation and affine event.

The fine run gives raw and centered derivative estimates of \(-21.89599845\) and \(-21.89603781\) per mode before \(R^{-3}\) normalization. The largest observed tangent-to-difference discrepancy is about \(1.10\times10^{-6}\) and the largest change between the two resolutions is about \(6.80\times10^{-5}\). These values describe one floating-point spot check using quadrature, RK4 and finite Bessel series. The analytic estimates give the uniform asymptotic rates for sufficiently large \(R\). A certified numerical coefficient would also need validated derivative, weight and accumulation errors from the budget above and a replay of the chosen mode sum.

### Exact uniform 60-phase rule over the full membership family

At the same parameter values, use exact turns \(j/60\), their inverse charges and
weights \(1/60\). For the centered common-affine derivative, the worst-case
first-harmonic loss lies in \([0.395511737709,0.409267708890]\) over both caps.
Each fixed membership selects complete signed rows 1 and 2 and arbitrary signed
high modes. [Uniform 60-point certificate and replay](uniform60/README.md)

For this same model, two fixed 48-phase layouts have certified lower bounds
on their worst-case loss for every nonnegative normalized set of weights.
[Fixed-layout certificates and replay](fixed48/README.md)
