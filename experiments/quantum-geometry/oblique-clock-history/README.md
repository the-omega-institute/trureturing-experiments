# The inverse elliptic term in oblique marked clock transport

The oblique odd marked strain has an exact reconstruction from the instantaneous displacement, conserved momentum and the history of the gravitational tensor. Its history kernel includes the inverse spatial Laplacian of the metric at the integration time. On an anisotropic interval with a changing horizontal-to-vertical scale ratio, no fixed nonzero spatial differential multiplier can turn this kernel into differential history terms in the two tensor configurations. The restriction holds even with spatially varying coefficients. [Research issue #1929](https://github.com/the-omega-institute/trureturing-experiments/issues/1929) · [Exact oblique constraint](https://github.com/the-omega-institute/trureturing-experiments/pull/1928)

## Exact reconstruction in the odd constraint gauge

Use the same aligned positive-density LRS branch and the oblique wave vectors \(k=(k_x,0,k_z)\) with \(k_x k_z\ne0\). In the odd sector let \(q=\delta Z^y\), \(p=\delta\Pi_y\) and \(h_{jy}\) be the tensor configurations in the spatial gauge \(k^x h_{xy}+k^z h_{zy}=0\). Define
\[
 k^j=\bar\gamma^{jj} k_j,\qquad
 \rho_t^2(k)=\bar\gamma^{xx}(t)k_x^2+\bar\gamma^{zz}(t)k_z^2,\qquad
 W=\sum_{j=x,z}H_j k^j h_{jy}.
\]
The exact odd momentum row gives
\[
 \dot q=
 \left(\frac{1}{D_0\mathfrak h\bar\gamma_{yy}}
       +\frac{2}{mv\bar\gamma_{yy}\rho_t^2}\right)p
 -\frac{2iW}{\bar\gamma_{yy}\rho_t^2},\qquad \dot p=0.
\]
The gauge-fixed displacement may equivalently be recovered from the physical planar strain \(A_z=ik_x\rho_t^2q\) on this sector. Fix an anchor \(t_0\). For any fixed spatial multiplier \(P(k)\), an exact reconstruction is
\[
\begin{aligned}
 Pq(t_0)={}&Pq(t)\\
 &+\int_{t_0}^{t}\left[
 \frac{2iP W(u)}{\bar\gamma_{yy}(u)\rho_u^2}
 -P\left(\frac{1}{D_0\mathfrak h(u)\bar\gamma_{yy}(u)}
       +\frac{2}{mv(u)\bar\gamma_{yy}(u)\rho_u^2}\right)p\right]du .
\end{aligned}
\]
For \(P(k)=ik_x\rho_{t_0}^2(k)\) this gives the physical anchor strain. The factors \(1/\rho_u^2\) are the inverse of the spatial elliptic symbol at each integration epoch. The time integral uses the tensor configuration history in the stated gauge.

## A spatial differential history class

Consider reconstructions of a fixed nonzero differential reading of \(q(t_0)\) allowed to use
\[
 L_t q(t)+M_t p+\int_{t_0}^{t}
      \bigl(R_{x,u}h_{xy}(u)+R_{z,u}h_{zy}(u)+S_u p\bigr)\,du.
\]
All symbols in this expression are finite-order spatial differential operators with smooth coefficients, which may depend on the spatial position. The history integrand uses the two tensor configurations and \(p\). It contains neither temporal derivatives of these configurations nor additional endpoint tensor readouts. The formula is required at every time in an open interval and for all smooth odd linear data in the stated oblique sector.

Pure material displacements with \(p=h=0\) solve the constrained equations and have \(q(t)=q(t_0)\) for arbitrary oblique \(q(t_0)\). Hence the symbol of \(L_t\) on these modes must equal that of the fixed anchor operator, denoted \(P(x,z,k)\), at every epoch. Spatially varying coefficients leave this argument valid because applying a differential operator to an individual Fourier exponential gives its polynomial symbol at each spatial point times that exponential.

Now differentiate the proposed identity in time with \(p=0\), and use a solution with an arbitrary odd tensor position at that epoch. The gauge allows \(h_{xy}=k^z Q\), \(h_{zy}=-k^x Q\) for any amplitude \(Q\). Then \(W=(H_x-H_z)k^x k^z Q\). After dropping \(Q\), the differentiated identity becomes
\[
 \rho_t^2(k)\bigl(R_{x,t}(x,z,k)k^z-R_{z,t}(x,z,k)k^x\bigr)
 =\frac{2i(H_x-H_z)}{\bar\gamma_{yy}} P(x,z,k)k^x k^z.
\]
For each spatial point and each fixed time this holds at all integer pairs with both entries nonzero, and therefore as a polynomial in \(k_x,k_z\). This follows by fixing one lattice coordinate and applying the one-variable root criterion twice.

The quadratic \(\rho_t^2(k)\) is coprime to \(k_xk_z\). At epochs of nonzero anisotropy, the polynomial identity forces \(\rho_t^2\) to divide \(P\) at that spatial point. On any open interval where \(H_x-H_z\) is nonzero, the ratio \(\bar\gamma^{xx}/\bar\gamma^{zz}\) is strictly monotone because its logarithmic derivative is \(-2(H_x-H_z)\). The quadratic factors at distinct ratios share no nonconstant factor over the complex numbers. A fixed polynomial of finite degree cannot contain infinitely many of them. Thus \(P\) vanishes on the oblique sector, contrary to retaining a strain reading.

## Configuration endpoints and first time derivatives

The conclusion survives an additional current tensor configuration \(E_t h(t)\) with a spatial differential multiplier, and first time derivatives of the tensor in the history integrand. Integrating the first derivative terms by parts produces a current configuration endpoint, a fixed anchor term and configuration terms in the history. The anchor contribution has zero time derivative.

In the differentiated transport identity the current endpoint is the only term containing the freely specifiable derivative of the independent odd tensor amplitude at that time. The exact shift row contains the tensor position. Holding all current positions and \(p\) fixed while varying that tensor derivative forces the total current endpoint symbol to vanish on the transverse tensor configuration. This holds at each time, so the current endpoint vanishes identically on the gauged solutions, including the evolution of the transverse polarization. The same elliptic divisibility obstruction then applies to the remaining configuration history.

These results apply to exact histories with spatial differential coefficients at their integration time and at most the specified first temporal derivatives. Higher temporal derivatives, an explicitly two-time kernel and additional gravitational observables remain open.

## Replay

The standard-library replay verifies the rational elliptic reconstruction for oblique wave vectors and the distinct-factor test for a finite sequence of metric ratios.

~~~sh
python3 -B ch39-oblique-clock-history.py
~~~
