# A positive heavy–light matter cut on the physical spin-one shell

In the flat direct-vertex model, the positive-energy transverse æther mode has a nonzero heavy–light matter cut at an exact on-shell momentum. Its phase speed is \(1/\sqrt2\), within the metric cone. The mixed pair admits a noncollinear equal-radius shell, and the transverse vertex and radial phase-space Jacobian are nonzero there. [Direct tensor and matter action](https://github.com/the-omega-institute/trureturing-experiments/pull/1563) · [Joint matter Ward identity](https://github.com/the-omega-institute/trureturing-experiments/pull/1630) · [Research issue #1637](https://github.com/the-omega-institute/trureturing-experiments/issues/1637)

## Physical transverse mode and vertex

Use \(c_1=c_2=c_4=1/4\), \(c_3=-1/4\) so that \(c_{13}=0\), \(c_{14}=1/2\). In the plane-wave gauge with \(h_{0i}=0\) and \(\partial_i v^i=0\), the transverse Einstein equation sets \(h_{I3}=0\) for a nonzero frequency at \(c_{13}=0\). The transverse vector equation then gives \(s_1^2=c_1/c_{14}=1/2\). The spin-one mode has a pure vector representative. With gravitational action prefactor \(M_P^2/2\), the free transverse quadratic action in this representative has density
\[
 \frac{M_P^2}{2}\big(c_{14}|\dot v|^2-c_1|\nabla v|^2\big).
\]
The divergence coupling and the crossed derivative contraction vanish after restricting to the transverse mode. Its canonical amplitude is \(M_P\sqrt{c_{14}}\,v\), so its matter source is \(e_i J_i/(M_P\sqrt{c_{14}})\) for unit transverse polarization \(e\). A change of representative by a gauge direction contributes zero by the joint on-shell Ward identity. [Jacobson and Mattingly, Eqs. 39 and 44 and Table I](https://arxiv.org/pdf/gr-qc/0402005)

Let \(\mathbf k=k\hat z\) be the incoming vector momentum, with daughter momenta summing to \(\mathbf k\). Denote the heavy and light energies at common magnitude \(r\) by \(E_H(r),E_L(r)\). Choose
\[
 k=\frac{E_H(r)+E_L(r)}{s_1},\qquad
 \mathbf p=(p_\perp,0,k/2),\qquad \mathbf q=(-p_\perp,0,k/2),
 \qquad p_\perp^2=r^2-k^2/4.
\]
For \(s_1 k=E_H+E_L<2s_1 r\), this gives \(p_\perp>0\). The flat current \(J_i=\dot\phi^\mathsf{T}(I-C)\partial_i\phi\) has both field assignments. Its amputated vertex for \(e=\hat x\) becomes
\[
 \frac{(E_H-E_L)p_\perp C_{HL}}{M_P\sqrt{c_{14}}}.
\]
The opposite sign of the two transverse momenta and \(v_H^\mathsf{T}(I-C)v_L=-C_{HL}\) have both been used. The commutator \([M^2,C]\ne0\) and the simple energy gap imply \(C_{HL}\ne0\). Vary \(p_\perp\) at fixed \(k\), keeping \(p_z=q_z=k/2\). The derivative of the daughter energy sum is
\[
 \frac{p_\perp}{r}\big(E_H'(r)+E_L'(r)\big)>0 .
\]
The nonzero derivative gives a smooth shell of positive local phase-space measure, and the vertex remains nonzero on an open part of that shell. Thus the leading transverse-vector decay rate to the mixed pair is positive at the stated momentum. At large \(r\), the equal-radius shell exists whenever \(2s_1>\sqrt{\lambda_{\min}(C)}+\sqrt{\lambda_{\max}(C)}\), using the two-species asymptotic dispersion. The original kinetic entries \(1/4,3/4\) satisfy the strict comparison.

## Exact shell and a lower kinematic threshold

Keep the original mass matrix \(M^2=\tfrac12\bigl(\begin{smallmatrix}5&3\\3&5\end{smallmatrix}\bigr)-(13/16)C\). Set \(X=r^2\), \(A_X=M^2+XC\), \(T_X=\operatorname{tr} A_X\) and \(D_X=\det A_X\). The strict inequality for the equal-radius fixture is \(2X-T_X>2\sqrt{D_X}\). Here \(T_X=X+67/16\) and
\[
 1024\big((2X-T_X)^2-4D_X\big)=256X^2-17568X+9385 .
\]
At \(X=96\), the unsquared margin is \(1469/16>0\) and the squared margin is \(682153/1024>0\). In particular \(p_\perp^2= X-(T_X+2\sqrt{D_X})/2>0\) without rounding an energy. The replay checks these margins and the nonzero commutator entry.

The first collinear equal-radius crossing has \(X_{\rm eq}\in(68,69)\). Each \(E_\alpha(r)/r\) decreases strictly because the radial matrix divided by \(r^2\) is \(C+M^2/r^2\), which decreases in positive-definite order. Consequently there is just one equal-radius crossing. The true kinematic threshold is strictly lower. At \(r=\sqrt{X_{\rm eq}}\), set \(t=r^2-13/16\). Differentiating \(E_\pm^2=5/2+t/2\pm\sqrt{t^2+36}/4\) in \(r^2\) gives a heavy derivative above \(7/10\) and a light derivative below \(3/10\), since \(t>8\). The bounds \(25I/64\preceq M^2\preceq4I\) give \(E_H/E_L<2\) here. Thus \(E_H'(r)>E_L'(r)\), and transferring a small collinear momentum from the heavy daughter to the light one reduces the energy at the same total momentum.

In fact, the mixed kinematic threshold is unique. For total magnitude \(K>0\), the minimum energy is
\[
 F(K)=\min_{0\le a\le1}\big(E_H(aK)+E_L((1-a)K)\big).
\]
Rotational invariance and the increasing radial dispersions let the minimizing momenta be chosen parallel and forward. For each fixed fraction \(a\), the energy sum divided by \(K\) strictly decreases with \(K\), by positive-definite ordering of \(a^2 C+M^2/K^2\) and \((1-a)^2 C+M^2/K^2\). Choosing a minimizing fraction at the smaller total momentum proves strict decrease of \(F(K)/K\). Its small-momentum limit is infinity and its large-momentum limit is the light principal speed \(1/2\). Continuity gives one crossing with \(s_1\). These threshold arguments locate the opening of kinematically allowed energies. The explicit noncollinear fixture supplies the positive matrix element and the finite phase-space Jacobian at its own momentum. The position of the dressed vector pole remains open.

~~~sh
python3 ch39-aether-spin-one-cut.py
~~~
