# The null trace diagonal when the mass-log moment vanishes

Use a finite repaired scalar list, its single-mass cubic correction, and the exact smooth late radiation branch at sufficiently small fixed positive backreaction. There are such lists with vanishing signed mass-log moment for which the unrestricted trace covariance is still negative on compact spacetime tests in arbitrarily short late proper-time windows. The next diagonal coefficient of the compressed null kernel gives one such family. At the value where that coefficient is also tuned to zero, a mixed derivative still gives a negative direction on a mean-zero envelope. [Null limit](../corrected-trace-null-limit/README.md) · [Diagonal at nonzero mass-log moment](../corrected-trace-null-sign/README.md) · [Finite null expansion](https://github.com/the-omega-institute/trureturing-experiments/pull/3636)

## The coefficient at zero mass-log moment

Use stretched time centered at conformal time \(T\) and normalized scale \(b(0)=1\). Write \(H=b'/b\), \(X=b''/b\), \(h=H(0)\asymp T^{-2}\), \(U_i=m_i^2b^2+\alpha_iX\), and \(w_i=c_i\alpha_i^2\). Assume \(\sum_i w_i m_i^2\log m_i=0\), in addition to the matched moments \(\sum_i w_i=\sum_i w_i m_i^2=\sum_i w_i\alpha_i=0\). Define
\[
 I=\sum_i w_i/m_i^2,\qquad J=\sum_i w_i\alpha_i\log m_i .
\]
The compressed null kernel \(K=(-\partial_t+H(t))(-\partial_s+H(s))L\), where \(L\) is normalized as in the null-limit experiment, obeys
\[
 K(0,0)=h^6\left(\frac{149}{630}\,I-28\beta J\right)+O(h^7).
 \tag{1}
\]
The positive anomaly coefficient is \(\beta\). The scale factor has the smooth late symbol of the coupled branch. Within one stretched window, the reference scale \(a(T)\) is fixed. The derivative estimates give \(X(0)/h^4=-2\beta+O(h^2)\), \(X'(0)=-6h X(0)+O(h^7)\), and \(X''(0)=42h^2 X(0)+O(h^8)\). In particular \(X(\tau)=a''(t)/(a(T)^2a(t))\), with conformal derivatives in the numerator on the right, varies to leading order as \(t^{-6}\) inside a window. These estimates follow by differentiating \(a(t)=At-\beta/(6At^3)+O(t^{-7})\) and using \(d/d\tau=a(T)^{-1}d/dt\). [Coupled late expansion](../massive-friedmann-hadamard/README.md)

## Straight segment and Gaussian terms

The finite outgoing expansion on a fixed stretched interval can be evaluated by the polynomial Euclidean resolvent and Gaussian bridge calculation in the mixed-jet proof. Use heat time \(z>0\), \(v\in[0,1]\), the segment \(a(v)=s+v(t-s)\), and Gaussian bridge \(\zeta(v)\) with covariance \(C(v,v')=\min(v,v')-vv'\). The continued time argument of the potential is \(a(v)-i\sqrt{2z}\zeta(v)\). The normalized null heat weight is \(dz/(2z^2)\). All uses below are finite expansions in the time jets of the potential.

The straight segment for species \(i\) gives the effective potential \(\overline U_i=m_i^2\overline{b^2}+\alpha_i\overline X\), with bars denoting segment averages. The integral of the signed exponentials at null separation is \(\tfrac12\sum_i w_i\overline U_i\log\overline U_i\). Expanding around the mass part and using the matched moments leaves \(J\overline X+O_{C^2}(h^8)\), since the signed mass-log moment is zero and \(X=O(h^4)\). At the midpoint diagonal, \(\partial_t\partial_s\overline X=X''/6\) and \((\partial_t+\partial_s)\overline X=X'\). This term contributes
\[
 J(X''/6-hX'+h^2 X) = -28\beta J h^6+O(h^8)
\]
at the center.

The terms with exactly two Gaussian factors, after the heat integral, are
\[
 \frac12\left[
 \frac{\int C(v,v)U_i''(a(v))\,dv}{\overline U_i}
 -
 \frac{\iint C(v,v')U_i'(a(v))U_i'(a(v'))\,dv\,dv'}{\overline U_i^{\,2}}
 \right].
\]
They arise from the quadratic bridge term in a single insertion and the product of the linear terms in two insertions. For \(U_i=m_i^2b^2\), the formula is independent of \(m_i\) and cancels in the signed sum. Restoring \(\alpha_iX\) alters it by \(O(h^6)\) with each additional endpoint derivative costing another factor \(h\), so the compressed effect is \(O(h^8)\).

For the four Gaussian factors it suffices to use \(U_i=M b_\ell^2\), \(M=m_i^2\), \(b_\ell=1+h\tau\). Indeed the \(j\)-th stretched time derivative of \(b-b_\ell\) is \(O(h^{j+2})\) for \(j\ge2\) and \(O(h^4)\) for \(j=0,1\) on the fixed window. The same bounds follow for the difference of the required potential jets after factoring out \(M\). The four-bridge terms have four potential derivatives in total. Replacing any mass jet therefore costs at least two further powers of \(h\), while the curvature jets are smaller. Endpoint derivatives gain another factor of \(h\). The resulting changes, and the contributions with six Gaussian factors, are \(O(h^8)\) after compression.

Write \(B(v)=b_\ell(a(v))\), \(A=\int B^2\), \(F=\langle B,CB\rangle\), \(G=\langle B,C^2B\rangle\), using the real \(L^2[0,1]\) pairing. The Gaussian factor after the straight exponential \(e^{-z M A}\) is obtained by expanding the linear and quadratic insertions
\[
 \exp\!\left(i2\sqrt{2}\,M h z^{3/2}\int B\zeta
                    +2 M h^2 z^2\int\zeta^2\right).
\]
At degree four the expectation yields
\[
 h^4\left(\frac{M^2 z^4}{10}-(16G+4F/3)M^3 z^5+8F^2 M^4 z^6\right).
\]
For example \(\operatorname{tr} C=1/6\) and \(\operatorname{tr} C^2=1/90\) give the first term by the fourth Gaussian moment. In the cross term, one contraction gives \((\operatorname{tr} C)F\) and two give \(2G\). Integrating the three powers against \(e^{-z M A}dz/(2z^2)\) gives
\[
 \frac{h^4}{M}\left[\frac{1}{10A^3}-\frac{48G+4F}{A^4}
                                     +\frac{96F^2}{A^5}\right].
\]
Let \(x=(t+s)/2,\ r=t-s,\ B_0=1+hx,\ \ell=hr\), so \(B=B_0+\ell(v-1/2)\). Direct integration of \(C\), or solving \(-y''=B\) with zero endpoints to compute \(CB\), gives
\[
 A=B_0^2+\ell^2/12,\quad F=B_0^2/12+\ell^2/720,\quad
 G=B_0^2/120+\ell^2/30240.
\]
The bracket expands as \(1/(30B_0^2)-109\ell^2/(2520B_0^4)+O(\ell^4)\). With \(\partial_t\partial_s=\partial_x^2/4-\partial_r^2\) and \(\partial_t+\partial_s=\partial_x\), compression at \(x=r=0\) gives \(h^6[3/20+109/1260]/M\). Summing over the signed weights gives \(149 I h^6/630\).

## Transfer to the exact kernel

For this calculation expand the scaled time jets about the center through total degree six, counting each time derivative of the mass potential at order at least one in \(h\) for each derivative, and each curvature jet \(X^{(j)}=O(h^{4+j})\). On a fixed compact stretched interval Taylor expansion of \(b\) and \(X\) through their required polynomial degrees has \(O(h^7)\) remainder in each fixed time-jet norm. This follows from the differentiated late scale-factor symbol, using additional Taylor orders if a higher norm is taken. The time coefficients of degree two and higher in \(b-b_\ell\) carry the additional factors described above. As in the finite mixed-jet expansion, each polynomial coefficient of the outgoing trial solves the ordered oscillator recursion. The Wick-rotated Euclidean coefficient and its heat representation are the same by the fixed Wronskian jump and the decaying resolvent. Thus the bridge algebra computes the Taylor coefficients of the exact state and entails no assumption of an exact Euclidean state on the curved branch.

Use an eighth-order outgoing trial. Relative mode and first-jet error is \(O(h^9\langle k\rangle^{-9})\), and the exact and trial oscillator equations make its null kernel error integrable with two endpoint derivatives. On high \(k\) the normalized trial is jointly smooth in the required jets and in \(1/k\). After subtracting its finite slow expansion, take the demodulated radial expansion through \(k^{-6}\). Its coefficient norms are \(O(h^7)\), and the remaining \(O(h^7\langle k\rangle^{-7})\) radial error is integrable with two derivatives. The signed leading pole and logarithm cancel. Each remaining radial sine or cosine model has analytic coefficients and a single power times a logarithm, as in the mixed-jet calculation. The combined logarithmic coefficient vanishes through the two derivatives used, since the exact signed kernel and the finite heat coefficients restrict smoothly to null separation. Integrating the regular coefficients and the remainder therefore gives \(O(h^7)\) in the compressed diagonal. This accounts for the cutoff contributions in (1).

## An admissible negative example

Start with the near-ideal midpoint grid realization of the retuned paired list. It can be chosen with strictly negative mass-log moment. To verify this, let \(\mu\) and \(\nu\) be its strength and midpoint tent densities, \(M_{\rm cut}=407/33075\), \(S_{\rm cut}=212669/11576250\), and \(D_{\rm base}=3\log3-4\log2>0\). The stencil tent identity gives
\[
 A_{\log}=\frac{361}{20000}D_{\rm base}+\frac1{32}\int(\mu-\nu)(x)\frac{dx}{x}.
\]
Let \(U_{\rm ref}\) be the scalar cut of the original three midpoint-\(1/4\) stencils and base. For the ideal Abel correction \(\nu_*=(2/\pi)A(U_{\rm ref}/s^{3/2})\), Tonelli gives \(\int\nu_*(x)dx/x=2\int U_{\rm ref}(s)ds/s^2\). The latter scalar integral is \((2261/1250)D_{\rm base}+\tfrac32\int\mu_{\rm ref}(x)dx/x\). For the base, integrate at a finite upper cutoff and expand \((u+x/s)^2\sqrt{1-x/s}\), \(u=-19/25\). The linear coefficient \(2u-u^2/2=-2261/1250\) gives the finite logarithm after the two mass moments cancel the cutoff terms. The \(3/2\)-power stencil term gives its logarithm by the same argument, with linear coefficient \(-3/2\). Its second difference is the tent integral of \(1/x\). Normalize the ideal correction by \(\theta=S_{\rm cut}/(S_{\rm cut}+1/46305)>1/3\). The two resulting coefficients in \(A_{\log}\) are \((361-2261\theta)/20000<0\) and \((1-3\theta)/32<0\). The cutoff and grid approximations converge for both weights \(x^{-1}\) and \(x^{-3}\), by Tonelli and finite integrals, and the small strength retune preserves the strict sign. [Grid construction and reserve](../anomaly-stencil-midpoints/README.md#finite-construction-with-additional-stencils)

Now vary the extra far midpoint-\(1/4\) stencil continuously from zero strength to \(D_Yd^2=\kappa Y\) at a fixed sufficiently large \(Y\), as in the positive mass-log construction. Uniformly along this variation, the retune of the original three stencils is small by the same six-moment inverse Jacobian. The fixed grid keeps its strict cut reserve and the curved coefficient remains zero. The final mass-log moment is positive for sufficiently large fixed \(\kappa\) followed by sufficiently large \(Y\), so the continuous path contains a zero. Along the repaired path
\[
 I=361/1875+6(M_{\rm cut}-S_{\rm cut})=482/3087.
\]
This follows by adding the inverse squared mass moment of the base and the stencil moments \(6(1-v_i)M_i\). The cubic correction at a single mass changes neither \(I\) nor \(A_{\log}\).

Before that correction the paired list has \(\sum_i c_i\alpha_i^3=-3\sum_j D_j^3/128<0\). The correction thus has fixed positive cubic total \(\gamma_{\rm c}\). Varying its chosen mass \(m_{\rm c}>0\) shifts \(J\) by \(\gamma_{\rm c}\log m_{\rm c}\), which ranges over the real line. Choose one finite mass giving \(149 I/630-28\beta J<0\). This changes neither flat cut or repaired coefficient and leaves the other moment constraints in force. The exact branch is taken for this fixed list. Equation (1) gives a negative diagonal at sufficiently late times. A nonnegative bump in a sufficiently small window then gives a negative null form. The high-momentum limit and the compact spatial approximation of the preceding diagonal result give real compact spacetime tests with negative variance on arbitrarily short late windows.

## A mean-zero witness at the second tuning

The same finite-jet expansion determines \(\partial_t\partial_sK\) when the diagonal coefficient in (1) vanishes. Count one power of \(h\) for each endpoint derivative of the explicitly regrouped heat terms. The signed two-bridge term is \(O(h^6)\) and the six- and eight-bridge terms start at \(O(h^6)\). Each therefore first contributes at order \(h^{10}\) after the two compression operators and two derivatives. The four-bridge mass term starts at \(h^4\). Replacing \(b\) by \(b_\ell\) costs two powers of \(h\) in its jets. The deterministic term after cancellation of \(A_{\log}\) is \(J\overline X+O(h^8)\) with its \(d\)-th derivative error \(O(h^{8+d})\). The differentiated scale-factor symbol gives
\[
 \partial_\tau^d\left[X(\tau)-X(0)(1+h\tau)^{-6}\right]=O(h^{6+d})
\]
in each fixed jet norm on the window. Indeed the conformal time ratio is \(1+\tau/[a(T)T]\), where \(1/[a(T)T]=h(1+O(h^2))\), and \(a''/a\) has leading symbol proportional to the inverse sixth power of conformal time. Replacing \(H\) by \(h/(1+h\tau)\) in the differentiated compression costs two powers of \(h\) in the resulting coefficients.

For the exact error, take the slow polynomial expansion through degree eight and retain four endpoint derivatives of the outgoing null pair. The eighth-order trial relative error \(O(h^9\langle k\rangle^{-9})\) gives an integrable majorant even after those derivatives and the radial factor. As in the preceding radial subtraction, the Taylor remainder has six inverse-momentum coefficients of size \(O(h^9)\) in the required jets, followed by an integrable symbol with four derivatives. Smoothness removes the corresponding logarithmic Taylor coefficients through order four. This gives a \(C^4\) error \(O(h^9)\). The regrouping into bridge terms preserves all coefficients through this order, since terms with ten or more Gaussian factors require ten potential derivatives.

Write \(z=ht\), \(w=hs\), \(x=(z+w)/2\), \(y=z-w\), and put \(P_z=-\partial_z^2+\partial_z-1\) at \(z=0\), with the analogous \(P_w\). This is \(h^{-2}\partial_t(-\partial_t+H(t))\) to leading order at the center. The fourth-order bridge bracket through degree four in \(y\) is
\[
 \frac{1}{30(1+x)^2}-\frac{109y^2}{2520(1+x)^4}
                         +\frac{403y^4}{25200(1+x)^6}.
\]
On these three basis functions without their numerical prefactors, \(P_zP_w\) gives \(21,-26,24\), respectively. Their weighted sum is \(13913/6300\). On the curvature profile \(\int_0^1(1+w+v(z-w))^{-6}dv\), the same operators give \(994/5\). In fact its \(a,b\) derivative at the center is \((-1)^{a+b}(6)_{a+b}a!b!/(a+b+1)!\), where \((6)_j\) denotes the rising factorial. It follows that
\[
 \partial_t\partial_s K(t,s)
  = h^8\left[\frac{13913}{6300}I-\frac{1988}{5}\beta J\right]+O(h^9).
\]
The estimate is uniform on each fixed compact stretched square. The leading profiles have bounded derivatives near \(z=w=0\), so their values at center differ from the values on the square by \(O(h)\).

For a list with \(28\beta J=(149/630)I\), this leading coefficient is \(-23I/20\), with \(I=482/3087>0\) in the repaired family. The freedom in \(m_{\rm c}\) also realizes this tuning. Take a nonzero smooth nonnegative bump \(\psi\) supported in the window and choose the envelope \(f=\psi'\). Two integrations by parts give \(-23 I h^8(\int\psi)^2/20+O(h^9)<0\). The compact high-momentum construction transfers this strict sign to the trace covariance. These two witnesses cover the negative and zero values of the diagonal coefficient in (1). A positive diagonal coefficient with positive tested mixed derivative needs another test.

## Replay

The Python companion integrates the bridge covariances with rational arithmetic and checks the heat coefficients, compressed diagonal and mixed derivative, and repaired inverse moment.
