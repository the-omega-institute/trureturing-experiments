# The forward light-ray coefficient does not control the potential norm

Work on the spatially flat radiation background \(a_0=At\) in three spatial dimensions. Fix any cylinder \(I\times U\) with compactly contained time interval \(I\subset(0,\infty)\) and nonempty open \(U\). There are positive conformal factors \(a_N\) with smooth difference from \(At\) supported on a single compact subset of this cylinder, whose potentials \(Q_N=(\partial_t^2-\Delta)a_N/a_N\) satisfy
\[
 \|Q_N\|_{L^2(\mathbb R^{1+3})}\longrightarrow c>0,\qquad
 \|\mathcal L Q_N\|_{L^2(\mathbb S^2\times\mathbb R^3)}
   = O(N^{-2}).
\]
Here \(\mathcal L Q(y,\omega)=\int Q(s,y+\omega s)\,ds\) and the angular measure has total mass one. The forward coefficient used in the integrated-stress rigidity proof is \(-\|\mathcal LQ\|_2^2/4\). Its absolute value for this family decays as a positive constant times \(N^{-4}\). This demonstrates the lack of a uniform \(L^2\) lower bound from this coefficient alone. [Forward coefficient in the compact-return proof](https://github.com/the-omega-institute/trureturing-experiments/blob/c68e9d30c65fa2992e68cb69faf4c38bd71ee858/experiments/quantum-geometry/radiation-reciprocal-integrated-tail/README.md#the-signed-forward-amplitude-determines-the-pulse)

## An admissible conformal family

Choose a nonzero real \(\psi\in C_c^\infty(I\times U)\), and use the real logarithmic factor \(v_N=N^{-2}\psi(t,x)\cos(Nt)\), \(a_N=At\,e^{v_N}\). Positivity holds for every \(N\), and \(a_N-At\) tends to zero in \(C^1\) with fixed compact support. The exact potential is
\[
 Q_N=(\partial_t^2-\Delta)v_N+2t^{-1}\partial_t v_N
                   +(\partial_t v_N)^2-|\nabla v_N|^2 .
\]
The linear terms equal \(-\psi\cos(Nt)+N^{-1}p_1\sin(Nt)+N^{-2}p_2\cos(Nt)\) for fixed smooth compact \(p_1,p_2\). Explicitly \(p_1=-2(\partial_t\psi+\psi/t)\) and \(p_2=(\partial_t^2-\Delta)\psi+2\partial_t\psi/t\). The two quadratic terms are \(O(N^{-2})\) in \(L^2\) on their fixed compact support. Consequently
\[
 \lim_{N\to\infty}\|Q_N\|_2^2
   =\lim_{N\to\infty}\int \psi^2\cos^2(Nt)\,dt\,dx
   =\frac12\|\psi\|_2^2
\]
by the oscillatory integral of \(\psi^2\cos(2Nt)\).

## Exact order of the ray coefficient

Along each ray the temporal phase is \(Ns\) and never has a stationary point. For any compact smooth amplitude \(p\), repeated integration by parts in \(s\) gives bounds \(O(N^{-m})\) for the ray integrals of \(p(s,y+\omega s)e^{iNs}\), uniformly in \((y,\omega)\) for every fixed \(m\). Indeed the differentiated factors are \((\partial_s+\omega\cdot\nabla)^m p\) integrated on a bounded time band. Also, the relevant ray labels \(y\) remain in one fixed bounded spatial set, uniformly in \(\omega\). These uniform estimates hold in ray-label \(L^2\) as well.

The term \((\partial_t v_N)^2\) has leading part \(N^{-2}\psi^2\sin^2(Nt)\). The remaining terms in this square and the spatial gradient square are \(O(N^{-3})\) uniformly on the same support. This yields
\[
 \left\|N^2\mathcal L Q_N-\tfrac12\mathcal L(\psi^2)\right\|_2
       =O(N^{-1}),\qquad
 \lim_{N\to\infty}\frac{N^4}{4}\|\mathcal LQ_N\|_2^2
       =\frac1{16}\|\mathcal L(\psi^2)\|_2^2>0 .
\]
The strict inequality follows because the continuous nonnegative \(\psi^2\) is positive on a nonempty spacetime open set, and a positive-measure open set of rays crosses it. The nonoscillatory term is a finite-amplitude contribution of the conformal potential. Dropping the derivative squares would miss it entirely. The estimate concerns the forward coefficient. Stability in a norm on the full late integrated-stress history remains a separate inverse problem.

## Replay

The companion uses a transversely shifted, compact polynomial profile and one light ray in three dimensions. It independently integrates the full nonlinear \(Q_N\), including the \(2t^{-1}\partial_t v_N\) term, and compares \(N^2\mathcal LQ_N\) to the limiting integral of \(\psi^2/2\). A separate check inspects the temporal component controlling the spacetime norm. The analytic argument above uses a smooth compact profile and all ray labels.

    python3 ch39-radiation-ray-coefficient-stability.py
