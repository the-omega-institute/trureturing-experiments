# Sharp logarithmic stability for delayed tensor stress

Fix a spatial wave number \(k\ge0\) and two bounded time intervals \(I\) and \(J\) with \(\sup I<\inf J\). The conformal-vacuum calculation determines the rescaled tensor stress on \(J\) from a metric history \(h\) supported in \(I\). On a ball \(\|h\|_{H^{s+2}(\mathbb R)}\le M\) for \(s>0\), an \(L^2(J)\) stress error \(\delta\) gives an \(H^2(\mathbb R)\) error bounded by \(CM[\log(2+M/\delta)]^{-s}\). The exponent is optimal. The bound also applies to the electric Weyl component at this fixed wave number. [Conformal-vacuum tensor stress](https://github.com/the-omega-institute/trureturing-experiments/blob/f8fef75397ba33fb835fd3751269e18b04ca9aad/experiments/quantum-geometry/conformal-vacuum-tt-return/README.md) · [Disjoint-interval Hilbert-transform estimates](https://doi.org/10.4171/RMI/880)

## Recovery from late stress

Absorb the known nonzero constant and the smooth conformal factor on \(J\) into the data norm. The stress is the restriction of

\[
 G(z)=\int_I \frac{\cos(k(z-u))}{z-u}(\partial_u^2+k^2)^2h(u)\,du ,
 \qquad z\notin\overline I .
\]

For \(s<2\), interpret the integral by transferring all four derivatives to the kernel. The same formula gives bounds on \(G\) and its derivatives on each compact set outside \(\overline I\), with constants times \(\|h\|_2\). In particular, \(|G'|\le CM\) on \(J\). On a fixed closed interval \(J_0\) inside \(J\), this derivative bound and \(\|G\|_{L^2(J)}\le\delta\) give \(\sup_{J_0}|G|\le C M^{1/3}\delta^{2/3}\) for \(\delta/M\) small. At any point where the magnitude is \(a\), it is at least \(a/2\) over a nearby interval of length at least a constant times \(a/M\). The interior margin of \(J_0\) and the bound \(a\le CM\) allow the same constant throughout \(J_0\).

Choose a fixed positively oriented contour \(\Gamma\) enclosing \(I\), disjoint from \(\overline I\) and \(J_0\). Apply the two-constants theorem to \(\log|G|\) on an upper half disk whose diameter lies inside \(J_0\). This gives \(|G|\le CM(\delta/M)^{\theta_0}\) on a smaller interior disk because the harmonic measure of the diameter has a positive lower bound there. A finite chain of overlapping disks in the complement of \(\overline I\) connects that disk with a neighborhood of \(\Gamma\). Each step uses the three-circle inequality with the uniform \(CM\) bound on a slightly larger disk. By compactness, finitely many chains cover \(\Gamma\) and yield \(\sup_\Gamma |G|\le CM(\delta/M)^\theta\) with \(\theta>0\) independent of \(h\).

The residue theorem and distributional integration by parts give

\[
 (k^2-\lambda^2)^2\widehat h(\lambda)
 =\frac1{2\pi i}\int_\Gamma e^{-i\lambda z}G(z)\,dz. 
\]

The residue arises from the simple pole at \(z=u\), whose cosine factor is one. Work in a time cell of length \(L\) with positive margin around \(I\). Choose \(\lambda_n=2\pi(n+\gamma)/L\), with \(\gamma\) avoiding the two congruence classes for \(\pm k\). Then \(|k^2-\lambda_n^2|^2\ge c(1+|n|)^4\) for all integers \(n\). The twisted Fourier coefficients are those of \(h(t)e^{-2\pi i\gamma t/L}\) on the cell. Localizing away from the endpoints and periodizing gives equivalent Sobolev norms for these supported functions. At integer orders this follows by differentiating a cutoff and summing over one period. Interpolation gives the same bound at noninteger orders. The contour estimate bounds the part of the \(H^2\) norm from \(|n|\le N\) by \(CM e^{CN}(\delta/M)^\theta\). The prior bounds the remaining part by \(CM(1+N)^{-s}\). Choosing \(N\) proportional to \(\log(M/\delta)\) with a sufficiently small constant proves the claim. Taking a difference of two histories changes the prior radius to at most \(2M\). For a transverse trace-free direction the electric Weyl component is \(-(h''-k^2h)/4\). Its \(L^2\) norm is equivalent to \(\|h\|_{H^2}\) at fixed \(k\), using the compact support Poincaré inequality at \(k=0\).

## Matching lower bound

Take a fixed subinterval of \(I\) with center \(c\) and radius \(r\). Choose \(R>r\) smaller than the distance from \(c\) to \(J\). The kernel after transferring four derivatives is analytic in \(u\) on \(|u-c|\le R\), uniformly for \(t\in J\). Its first \(n\) Taylor terms have rank at most \(n\). Cauchy's coefficient estimate bounds the error on the real subinterval by \(C(r/R)^n\).

Place \(n+1\) disjoint smooth translates and dilates of one bump of width proportional to \(1/n\) inside the subinterval, and normalize each to unit \(L^2\) norm. There is a real linear combination \(w_n\) of norm one that annihilates the \(n\) polynomial moments of orders zero through \(n-1\). Disjoint support gives derivative norms of integer order \(j\) proportional to \(n^j\). Interpolation then gives the upper bound \(\|w_n\|_{H^{s+2}}\le Cn^{s+2}\), and the second derivative gives \(\|w_n\|_{H^2}\ge cn^2\). The scaled history \(h_n=c_0 M n^{-s-2}w_n\) belongs to the prior ball for a fixed small \(c_0>0\). It has observation norm at most \(CM e^{-cn}\) and \(H^2\) norm at least \(cM n^{-s}\). For every small noise level, choose \(n\) proportional to \(\log(CM/\delta)\) with a sufficiently large constant. The observations of \(0\) and \(h_n\) can then be made identical by noise of size \(\delta\), which proves the matching lower bound. At \(s=0\) the same construction excludes uniform convergence of any inverse modulus on the ball.

These estimates apply to the full retarded tensor operator and a fixed spatial wave number. The bounds have constants depending on \(k\) and the time geometry. An additional separately conserved collisionless component contributes a kernel entire in both time variables after rescaling the mixed stress. It has zero contour residue and also satisfies the Taylor remainder bound, so the same estimates hold with that component included. [Collisionless radiation stress](https://github.com/the-omega-institute/trureturing-experiments/blob/371c50cc597e8f27d39197a5319971853e65eed9/experiments/quantum-geometry/radiation-collisionless-return/README.md)

## Replay

The companion checks exact moment cancellation with shifted copies of a compact polynomial bump and verifies a separated kernel Taylor bound in the homogeneous case. The rational fixture uses the homogeneous wave number, so the transferred kernel is exactly \(24/(t-u)^5\).

    python3 ch39-tt-stress-log-stability.py
