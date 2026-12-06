# The acceleration limit for Brinkmann null shear

Run `python3 ch39-acceleration-shear.py` from this directory. The replay brackets the optimal shear with rational Taylor bounds and checks a smooth trajectory pair. It uses the matched-tangent paths and proper-time convention of the earlier spin experiment. The background work on bounded proper acceleration treats more general relativistic control problems. Here the objective is the relative Levi-Civita shear for two prescribed types of paths. [Experiment #1180](https://github.com/the-omega-institute/trureturing-experiments/issues/1180) · [Matched-tangent transport #1172](https://github.com/the-omega-institute/trureturing-experiments/pull/1172) · [Henriques and Natário](https://arxiv.org/abs/1105.5235)

## Path constraints and shear

Use the constant vacuum profile \(K=\operatorname{diag}(k,-k)\) with \(k>0\) in the Brinkmann coordinate \(0\le u\le1\). Consider trajectories moving along its defocusing axis, with scalar transverse position \(x\) obeying \(x(0)=x(1)=x'(0)=x'(1)=0\). Each path has fixed proper-time rate \(\tau>0\) with respect to \(u\). The longitudinal lift is fixed up to the starting value of \(v\) by
\[
 v'=(\tau^2+x'^2+kx^2)/2 .
\]
The metric gives norm squared \(-\tau^2\) for the coordinate tangent and the null time orientation makes it future directed. The common longitudinal separation may be chosen with the path pair. In particular, \(x\) and \(-x\) always have the same value of \(\Delta v\) and the same endpoint unit tangents.

The comoving connection of #1172 gives proper-acceleration magnitude \(|w|/\tau^2\), with \(w=x''-kx\). Therefore a proper-acceleration cap \(a_{\max}\) imposes \(|w|\le A=\tau^2a_{\max}\). Piecewise-smooth paths have continuously matching positions and first derivatives and satisfy the acceleration cap on their smooth segments. We also consider paths smooth on the closed interval, with the cap throughout. Let \(\omega=\sqrt{k}\) and \(t=u-1/2\). For the solution with \(x(0)=x'(0)=0\), the final two constraints are equivalent to
\[
 \int_0^1 w(u)\cosh(\omega t)\,du=0,\qquad
 \int_0^1 w(u)\sinh(\omega t)\,du=0 .
\]
Indeed the Green formula for \(x''-kx=w\) at \(u=1\) yields the two moments with \(\sinh(\omega(1-u))\) and \(\cosh(\omega(1-u))\). Hyperbolic addition changes these to the displayed pair by an invertible linear map. Integrating the differential equation and using the matched slopes gives \(k\int x=-\int w\). Thus the signed relative shear in the order path 1 followed by inverse path 2 is \(z=k\int(x_1-x_2)=-\int(w_1-w_2)\). [Null shear from a path #1156](https://github.com/the-omega-institute/trureturing-experiments/pull/1156)

## Sharp control and smooth limits

Define \(r=\omega^{-1}\operatorname{arsinh}\bigl(\sinh(\omega/2)/2\bigr)\). It lies strictly between \(1/4\) and \(1/2\), using \(\sinh(2s)=2\sinh(s)\cosh(s)\). The even control \(w_*(t)=A\) for \(|t|<r\) and \(-A\) for \(r<|t|\le1/2\) has zero hyperbolic-sine moment. Its hyperbolic-cosine moment is proportional to \(2\sinh(\omega r)-\sinh(\omega/2)=0\). The function \(\phi(t)=1-\cosh(\omega t)/\cosh(\omega r)\) has the same sign as \(w_*\) when \(A>0\). For every admissible \(w\),
\[
 \int w=\int\phi w\le A\int|\phi|=\int w_*=A(4r-1).
\]
Equality forces \(w=w_*\) almost everywhere because \(\phi\) vanishes only at the two switching points. Reversing the sign attains the negative extreme. The Green solution for \(w_*\) is continuously differentiable and piecewise smooth, and so is its timelike lift. Pairing the opposite positions gives the sharp maximal magnitude
\[
 |z|_{\max}=2A(4r-1).
\]

For smooth paths and \(A>0\) the two extreme controls have jumps. The maximum magnitude becomes a supremum, with both signs approached by smooth controls. In fact take \(A\tanh((r_\epsilon^2-t^2)/\epsilon)\). Its hyperbolic cosine moment is continuous and strictly increasing in \(r_\epsilon>0\), and for any two fixed radii straddling \(r\) its values have opposite signs for small \(\epsilon\) by dominated convergence. Select the unique zero between them. As \(\epsilon\to0\) the chosen radius tends to \(r\), the hyperbolic cosine moment stays zero, and evenness makes the hyperbolic sine moment zero. The integrals approach the optimum. Scaling the smooth controls and pairing opposite paths realizes every shear strictly between the two extremes. Scaling the piecewise extremizers also realizes the endpoints. If \(A=0\), the central pair gives the only shear, zero. Flat \(k=0\) likewise admits only zero Levi-Civita shear.

For the common tangent clock the Levi-Civita comparison gives \(q_{\rm LC}=z^2/\tau^2\). The Fermi–Walker comparison gives \(q_{\rm FW}=0\) and the signed one-axis rotation angle \(z/\tau\) modulo \(2\pi\), with \(z/\tau\) also giving the unwrapped integral angle. The bounds concern controlled paths at the specified proper-time rate and allow \(\Delta v\) to vary with the pair.

## Rational certificate

At \(k=\tau=a_{\max}=1\), Taylor enclosures for the switch equation give \(0.06149072<|z|_{\max}<0.06149080\) and \(0.0037811<\sup q_{\rm LC}<0.0037812\). The smooth opposite trajectories \(x_\pm=\pm u^2(1-u)^2/2\) have proper acceleration magnitude at most one. They give common \(\Delta v=2533/5040\), relative shear and signed Fermi–Walker angle \(1/30\), and \(q_{\rm LC}=1/900\). The script checks the path energies, acceleration certificate, and the exact clock readout.
