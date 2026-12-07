# Moving mixed matter threshold on the tensor shell

In the retuned flat clock-and-rod model, the free transverse-traceless tensor shell reaches the heavy–light matter continuum at a unique momentum $K_*\simeq 3.8146694953$. The spectral weight of this matter channel is zero for $0\le K\le K_*$ and strictly positive for every $K>K_*$ at nonzero coupling. For nonzero coupling its leading onset on the shell has power $5/2$ in $K-K_*$. These statements concern the order-$\kappa^2$ cut of the direct tensor vertex evaluated at the free tensor energy. [Tensor pole](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Rest-frame cut](https://github.com/the-omega-institute/trureturing-experiments/pull/1597) · [Research issue #1598](https://github.com/the-omega-institute/trureturing-experiments/issues/1598)

## Threshold energy and its crossing

Use $M^2=\begin{pmatrix}147&96\\96&121\end{pmatrix}/64$, $C=\operatorname{diag}(1/4,3/4)$, and $\omega_T(K)=\sqrt{K^2+9/25}$. The positive heavy and light energies $E_H(r),E_L(r)$ are the square roots of the ordered eigenvalues of $M^2+r^2C$. The eigenvalues are distinct because the off-diagonal entry of this matrix is fixed and nonzero. With normalized eigenvectors $v_\alpha(r)$, differentiation gives
$$
 E_\alpha'(r)=\frac{r c_\alpha(r)}{E_\alpha(r)},\qquad
 c_\alpha(r)=v_\alpha(r)^{\mathsf T}C v_\alpha(r)\in[1/4,3/4].
$$

For $\mathbf K=K\hat z$, write $G_K(\mathbf p)=E_H(|\mathbf p|)+E_L(|\mathbf K-\mathbf p|)$. Both energies are strictly increasing in radius. Removing transverse momentum decreases both radii. If the longitudinal coordinate lies outside $[0,K]$, clamping it to that interval decreases both radii. The threshold is therefore
$$
 F(K)=\min_{0\le p\le K}\{E_H(p)+E_L(K-p)\}.
$$
At $K>0$, the derivative of the objective is negative at $p=0$ and positive at $p=K$, so a minimizer is interior. The light energy has negative radial curvature at $r^2=85/16$. The [curvature certificate](threshold-convexity.md) shows that the combined curvature is nevertheless positive at every stationary split. Thus the minimizer $p=p(K)$ is unique and smooth for $K>0$. At the split $q=K-p$, the velocities agree at $v>0$. Differentiating $F$ gives $F'=v$, so
$$
 F F'=p c_H(p)+q c_L(q)\le\tfrac34 K,\qquad
 \frac{d}{dK}\bigl(F^2-\omega_T^2\bigr)\le-\tfrac12 K.
$$
Since $M^2\succeq (25/64)I$ by its row bounds, the rest threshold is at least $5/4$, above the rest tensor energy $3/5$. The slope inequality proves that the gap in squared energies changes sign once and crosses strictly. The exact replay certifies $381/100<K_*<191/50$. The lower endpoint uses 3810 rational cells with lower bounds from the monotonicity of the two energies. The upper endpoint uses the trial split $p=49/25$. The approximation uses bisection within the certified interval. [Threshold configurations for monotone dispersions](https://doi.org/10.1103/PhysRevD.67.124012)

## Polarization and spectral opening

Use a real spatial polarization $e$ of unit Frobenius norm, with $e\hat z=0$ and $\operatorname{tr}e=0$. For $\kappa\ne0$, the normalized positive-energy density of the mixed channel is
$$
 \rho_{HL}(\Omega,\mathbf K)=\frac{\kappa^2}{16\pi^2}
 \int\frac{|e^{ij}p_i(\mathbf K-\mathbf p)_j|^2
          |v_H(|\mathbf p|)^{\mathsf T}Cv_L(|\mathbf K-\mathbf p|)|^2}
 {E_H(|\mathbf p|)E_L(|\mathbf K-\mathbf p|)}
 \delta(\Omega-G_K(\mathbf p))\,d^3\mathbf p.
$$
The factor uses the same Fourier convention and Wick multiplicities as at $K=0$. Write $t=r^2-13/16$ and $u(r)=(\sqrt{t^2+36}+t)/6>0$. Use eigenvectors proportional to $(1,u$r$)$ and $(-u$r$,1)$ for the heavy and light modes respectively. The cross-gradient factor at separate radii $r,s$ has the sign of $3u(r)-u(s)$.

For fixed $K>0$ and $\Omega>F(K)$, adding a transverse displacement to the minimizing longitudinal split increases $G_K$ strictly from its minimum to infinity. At the resulting noncollinear pair, the radii satisfy the strict triangle inequalities. In an open segment of the energy level one may increase $r$ while decreasing $s$, so $3u(r)-u(s)$ increases strictly. It can vanish for at most one radius pair in the segment. Transversality gives $e^{ij}p_i(\mathbf K-\mathbf p)_j=-e^{ij}p_i p_j$; the latter is nonzero on an open set of transverse angles. The level is everywhere regular above the minimum. Any stationary point at two positive radii must have parallel matter momenta with equal group velocities. The unique split already accounts for that case, and at either zero radius the other gradient is nonzero. The positive measure integral then gives strictly positive weight. For $\Omega<F(K)$ the level is empty.

At a minimizing split, the longitudinal eigenvalue of the Hessian is $E_H''(p)+E_L''(q)>0$, and each transverse eigenvalue is $v(1/p+1/q)>0$. The polarization vanishes exactly at the longitudinal configuration and has a transverse quadratic leading term. Near the crossing the mixed gradient factor is nonzero at the minimizer. The rational replay proves this by showing the longitudinal derivative of $G_K$ is negative at $p=5/4$ over the crossing interval. Consequently $q<K-5/4$ and $u(q)<18/7<3u(p)$. The phase-space surface integral contributes $\epsilon^{1/2}$ in three momentum dimensions for excess energy $\epsilon=\Omega-F(K)$. The squared polarization adds $\epsilon^2$. The integrated leading coefficient is positive because a nonzero transverse traceless polarization has a nonzero quadratic form on an open set of unit transverse directions. Thus the density extends by zero at threshold. At $K=K_*$, $\omega_T'-F'=(K_*-Fv)/\omega_T\ge K_*/(4\omega_T)>0$. Evaluating on the tensor shell gives the positive $5/2$ onset stated above.

The calculation uses the mixed cut of two differentiated matter lines in the material-coordinate theory. The cut is unaffected by point-supported changes to the two-vertex extension, which add analytic polynomials in momentum. A renormalized interacting pole also depends on the other channels and the real part of the self-energy. [Local extension and contact terms](https://github.com/the-omega-institute/trureturing-experiments/pull/1593)

~~~sh
python3 ch39-aether-moving-cut.py
~~~
