# Energy bounds and a weak minimizer for the original rank-five diagonal action

On the original split bundle with index \(+3\), at fixed \(G_0\) and fixed harmonic twists, let \(I\) be the infimum of the original 13-cell filtered energy over smooth diagonal determinant-one connections. Then
\[
 \frac{15902029177}{19446348}=714+\frac{2017336705}{19446348}
 \ \le I < 1216.869877 .
\]
The gap above 714 exceeds \(103.738589\). The fixed-amplitude trial using the published two-line negative direction has energy in \([1241.246584218,1241.246584220]\). A three-line trial with one-third-period offsets in the same mode gives \([1216.869876328,1216.869876329]\). The infimum is attained in the \(H^1\) Coulomb completion, and every minimizing sequence there has a strongly \(H^1\)-convergent subsequence. Every minimizer has squared Haar \(L^2\) curvature distance from the harmonic frame strictly greater than \(1/4\). Evidence consists of the written analysis below and a rational replay for the finite constants. [Original negative mode][hessian] · [Certificate](ch39-filtered-diagonal-infimum.json)

## Fixed bundle, metric and normalization

Take \(X=\mathbb R^4/\mathbb Z^4\) with the coordinate orientation and unit Haar measure \(dx\). The metric is \(G_0=I-J/5\), so \(dV_{G_0}=dx/\sqrt5\). The steps \(d_1,\ldots,d_4\) are coordinate vectors and \(d_5=-\sum_{i=1}^4d_i\). For two-forms set \(h_{ij}=h(d_i,d_j)\) and \(Q(h)=|h|_{G_0}^2=\sum_{i<j}h_{ij}^2\). The last identity follows from \(DD^{\mathsf T}=G_0^{-1}\) for the matrix \(D\) of the five steps. In turn units the background curvature is \(f^0=(u,v,-u-v,u,-u)\), with \(u=dx^{12}\) and \(v=dx^{13}-dx^{14}+dx^{23}-dx^{24}+3dx^{34}\). The squared norms \(q_\ell=Q(f_\ell^0)\) are \((3,15,18,3,3)\). The line first Chern classes are fixed by the five summands, and their Pfaffians sum to \(3\), the continuous net Dirac index on the oriented flat torus. [Pinned reference, twist and Hessian data][hessian] · [Original normalization and budget][budget]

Fix the harmonic part of each connection difference relative to the original reference with its original RH flat twists. Write the line connection as \(\nabla^0_\ell-2\pi i\,a_\ell\) for real global one-forms with \(\sum_\ell a_\ell=0\) and \(\int_X a_\ell\,dx=0\). These conditions fix the determinant connection and the chosen lift of the harmonic twists. A diagonal gauge transformation with global trace-zero phases removes the exact part. In these coordinates \(f_\ell=f_\ell^0+g_\ell\) with \(g_\ell=da_\ell\). The fixed metric is used throughout the minimization and the shape stress is unrestricted.

Put \(L=13\), \(N=L^2\), and let \(T_{ij}\) average a scalar over the translated square
\[
 T_{ij}\psi(x)=N\int_0^{1/L}\int_0^{1/L}\psi(x+s d_i+r d_j)\,ds\,dr .
\]
It is an \(L^2(dx)\) contraction by translation invariance and Jensen's inequality. For smooth forms, Abelian Stokes gives the actual plaquette angle modulo \(2\pi\) as \(\theta_{\ell,ij}=(2\pi/N)(f_{\ell,ij}^0+T_{ij}g_{\ell,ij})\). The action uses
\[
 p(\theta)=\left|N^{-1}\sum_{n=0}^{N-1} e^{in\theta}\right|^2,\quad
 C_\ell=\sum_{i<j}p(\theta_{\ell,ij}),\quad b_\ell=17+C_\ell^2,\quad
 E_B=\sum_\ell\int_X b_\ell Q(f_\ell)\,dx.
\]
Thus \(17\le b_\ell\le117\). The reference has \(C_\ell=z_\ell\), where \(z=(7,3,0,7,7)\) counts the unit-root faces, giving \(E_B^0=1290\). In this frame every unit-root face has \(f^0_{\ell,ij}=0\). The ordinary trace, the convention of a single sum over orthonormal pairs, and the conversion from turns to radians give the physical Euclidean action \(S_F=(2\pi)^2 E_B/\sqrt5\). The physical infimum lies in \([14437.407913,21484.184574]\) with outward rounding. [Original plaquette filter and action][budget]

## A uniform lower bound above 714

The constant and exact parts are orthogonal by integration, so \(\int_X Q(f_\ell)\,dx=q_\ell+r_\ell\), where \(r_\ell=\int_X Q(g_\ell)\,dx\). The constant part of \(17\sum_\ell(q_\ell+r_\ell)\) is 714. To bound the remaining filter cost, on a line with \(q=q_\ell>0\), \(z=z_\ell>0\), let \(\widehat C\) be the sum of \(p\) over its \(z\) unit-root faces and set \(D=z-\widehat C\). Thus \(0\le D\le z\) and \(C\ge\widehat C\ge0\). Write \(r_0,r_1\) for the sum of squared \(L^2\) curvature perturbations over the unit-root and other faces, respectively. Then \(r=r_0+r_1\).

The finite Laurent sum for \(p\), with \(1-\cos t\le t^2/2\), gives
\[
 1-p(\theta)\le \frac{N^2-1}{12}\theta^2.
\]
Indeed \(N^{-2}\sum_{m,n=0}^{N-1}(m-n)^2=(N^2-1)/6\). At the unit-root faces use \(\theta=(2\pi/N)T_{ij}g_{ij}\). The contraction bound on \(T_{ij}\) implies \(\int D\le\alpha r_0\) and \(\int D^2\le z\alpha r_0\), where \(\alpha=329/100>(2\pi)^2(1-N^{-2})/12\). Further, \(\|\langle g,f^0\rangle_{G_0}\|_2^2\le q r_1\), because \(f^0\) is supported on the other faces in the five-step contraction. Using \(\int\langle g,f^0\rangle_{G_0}=0\) gives
\[
 q^{-1}\int_X\langle \widehat C f,f^0\rangle_{G_0}\,dx
 \ \ge z-\alpha r_0-\sqrt{z\alpha r_0r_1/q}\ \ge z-\kappa r .
\]
The second inequality holds if \(\kappa\ge\alpha\) and \(4\kappa(\kappa-\alpha)\ge z\alpha/q\), by completing the square in \(\sqrt{r_0},\sqrt{r_1}\). Take \(\kappa=19/5\) for \((q,z)=(3,7)\) and \(\kappa=67/20\) for \((15,3)\). Testing against the constant \(f^0\) and applying Cauchy–Schwarz yields
\[
 \int_X C^2 Q(f)\,dx\ge q(z-\kappa r)_+^2 .
\]
For \(r\ge0\), \(17r+q(z-\kappa r)_+^2\) is bounded below by \(17z/\kappa-17^2/(4q\kappa^2)\), with its minimum on \(0<r<z/\kappa\) for both displayed pairs. For the \(z=0\) line use a zero bound for the surplus. The four positive line contributions are three times \(128435/4332\) and once \(199240/13467\). Their sum added to 714 gives the claimed lower bound. This applies even when the curvature perturbation concentrates.

The same inequalities with \((z-\kappa r)_+^2\ge z^2-2z\kappa r\) imply \(E_B\ge1290-(569/2)\sum_\ell r_\ell\). With the upper bound below, this forces \(\sum_\ell r_\ell>1/4\) at any minimizer.

## Finite amplitude in the original negative mode

Use \(k=dx^3\), \(b=dx^4-dx^3/2\), \(\tau=2\pi\), and \(s=3/4\). On a short line use \(a=(s/\tau)b\sin(\tau x^3+\gamma)\), giving \(g=s\,dx^{34}\cos(\tau x^3+\gamma)\). This form is co-closed in \(G_0\) and has mean zero. The active faces \(34,35,45\) have values \(1,-1,1\) for \(dx^{34}\) and are unit roots of all three short lines \((u,u,-u)\). They are disjoint from the face support of \(u\), so \(Q(f)=3(1+s^2\cos^2\phi)\) with \(\phi=\tau x^3+\gamma\). Put \(\delta=\pi/13\), \(\rho=\sin(\delta)/\delta\), and \(\lambda=\tau s/N\). Translating and integrating over the square gives three active angular increments \(\lambda\rho\cos(\phi+\delta),-\lambda\rho^2\cos\phi,\lambda\rho\cos(\phi-\delta)\). The other four unit roots are unchanged and the three nonunit faces contribute zero. By evenness of \(p\) the resulting \(C\) is
\[
 C(\phi)=4+p(\lambda\rho\cos(\phi+\delta))
          +p(\lambda\rho^2\cos\phi)
          +p(\lambda\rho\cos(\phi-\delta)).
\]
Averaging \(3(1+s^2\cos^2\phi)(17+C(\phi)^2)\) over one period gives the energy of each varied short line, independently of \(\gamma\) and the sign of its background. On lines 1 and 4 take \(\gamma=0,\pi\). This is precisely the published connection direction at amplitude \(3/(8\pi)\). It also preserves the five straight period transports based at the origin. The \(d_3,d_5\) integrals average to zero and for the other three steps the integrand vanishes there. On lines 1, 4 and 5 take \(\gamma=0,2\pi/3,4\pi/3\). The three one-forms sum to zero pointwise, and each retains the fixed harmonic part. The three-line bound uses the harmonic twist condition. [Published two-line direction][hessian]

For certification, expand \(p(\theta)=(N+2\sum_{m=1}^{N-1}(N-m)\cos(m\theta))/N^2\). For the active modes every cosine argument has modulus at most \(2\pi s\). The Taylor polynomial through degree 28 is also the polynomial through degree 29, so the uniform error of each peak is at most \(\epsilon=(2\pi s)^{30}/30!\). For the resulting polynomial \(\widetilde C\), \(|C-\widetilde C|\le3\epsilon\) and \(0\le C\le7\). The single short line energy error is bounded by \(3(1+s^2)(3\epsilon)(14+3\epsilon)\), below \(1.16887\cdot10^{-10}\). The paired shifts eliminate odd powers of \(\sin\phi\) and \(\cos\phi\), so \(\widetilde C\) is a polynomial in \(Y=\cos^2\phi\). The integral is evaluated using \(\int Y^j=\binom{2j}{j}/4^j\) for the normalized period. The replay encloses \(\pi\) and \(\rho\) by the pinned Machin and sinc computations and propagates rational intervals through the polynomial. The line value is \([173.623292109,173.623292110]\). Adding the unchanged energies gives the pair and trio intervals above. Their certified reductions from 1290 are at least \(48.753415780\) and \(73.130123671\), respectively.

## Weak attainment, approximation and symmetry

Work in the closed affine Coulomb slice defined by \(a_\ell\in H^1(X;\Lambda^1)\), \(\sum_\ell a_\ell=0\), \(d_{G_0}^*a_\ell=0\) and \(\int a_\ell=0\). The last two conditions and the flat torus Fourier decomposition give \(\sum_\ell\|a_\ell\|_{H^1}^2\le c\sum_\ell\|da_\ell\|_2^2\) for a finite metric-dependent constant. This follows mode by mode from orthogonality of a nonzero frequency and its co-closed polarization, and the positive first Laplace eigenvalue. Together with \(17\le b_\ell\) and harmonic orthogonality this bounds a minimizing sequence in \(H^1\).

A subsequence converges weakly in the slice and strongly in \(L^2\) by compactness on the torus. Each oriented straight edge operator \(a\mapsto\int_0^{1/L}a(x+s d_i)(d_i)\,ds\), and each translated or reversed version of it, is bounded on \(L^2\) by the integral triangle inequality and translation invariance. Defining the relative plaquette angle by the oriented sum of the four edge integrals gives the same \(L^2\) function as the square average of \(da\), by density of smooth one-forms and Stokes. Thus \(b_{\ell,n}\to b_\ell\) strongly in \(L^2\) and, after a subsequence, almost everywhere. Global Lipschitz continuity of the finite trigonometric polynomial \(p\) gives the strong convergence, and the weights remain bounded.

With \(f_{\ell,n}\rightharpoonup f_\ell\) in \(L^2\), test \(\sqrt{b_{\ell,n}}f_{\ell,n}\) against any fixed \(L^2\) two-form. Dominated convergence makes the test multiplied by \(\sqrt{b_{\ell,n}}\) converge strongly, so \(\sqrt{b_{\ell,n}}f_{\ell,n}\rightharpoonup\sqrt{b_\ell}f_\ell\). Lower semicontinuity of the squared norm proves weak attainment in the slice. Fourier truncations of any slice element preserve the linear constraints and converge strongly in \(H^1\). Their weighted curvatures converge strongly in \(L^2\) by the uniform weight bound and convergence in measure of the weights, using the fixed limit curvature as a test for the coefficient error. Consequently their energies converge and the smooth infimum equals the \(H^1\) minimum. Their Chern classes, fixed twists, and smooth net index are the ones originally prescribed. Even at the weak limit the Chern–Weil integral is well-defined as an \(L^1\) integral of products and has the same value by strong approximation.

For a minimizing sequence the norms of \(\sqrt{b_{\ell,n}}f_{\ell,n}\), summed in the direct-sum Hilbert space, converge to the norm of the weak limit. Hence the weighted curvatures converge strongly. Multiplying back by \(1/\sqrt{b_{\ell,n}}\) gives strong \(L^2\) convergence of curvatures, and the Fourier estimate gives strong \(H^1\) convergence of Coulomb potentials. This establishes \(H^1\) regularity of a minimizer and smooth, fixed-twist recovery sequences in energy. Smoothness, uniqueness, pointwise loop values for \(H^1\) representatives, and attainment in the smooth class remain open here.

Every permutation of the five steps acts by an integral torus isometry. It transports the line bundles, the squares and the Coulomb slice. A reversed square orientation inverts the diagonal phase and leaves \(p\) invariant. Line relabeling preserves the summed energy. Further, changing the constant flat one-forms at fixed curvature leaves the action unchanged because the squares are contractible. These maps identify the full variational problems and transport the fixed-amplitude bounds and the minimizing property to every classified mark and ordering with compatible fixed harmonic twists. The positive-index orbit has 20 marked curvature multisets and 1200 ordered frames. Odd step permutations give the corresponding energy statement in the opposite-index orbit. Within each fixed split bundle harmonic curvature is unique, has energy 1290, and is excluded from the minima. [Classified harmonic orbit][orbit] · [Pinned orbit replay][hessian]

## Scope and replay

For question 2 this establishes energy reduction and variational attainment for the connection block of the original classical flavor action inside a specified split bundle. The index is selected by the input Chern classes. Smooth vacuum regularity, vacuum selection among other bundles or nonabelian connections, and the interacting chiral spectrum remain open. For question 4 the metric is fixed and the proof only constrains its connection sector. The dynamical metric, spin-two propagation and gravitational couplings remain open. The gauge thresholds and Higgs scale in question 1 and the flavor and proton observables in question 3 are outside this fixed-bundle calculation. The four unified derivations remain at 0/4. [Original four questions][four]

Run Python 3 with assertions enabled in the replay directory. The script checks all input SHA-256 digests, replays the pinned Hessian and its orbit data, and reproduces the quantitative arithmetic. The variational and regularity statements use the written proof above.

~~~sh
python3 -B ch39-filtered-diagonal-infimum.py | diff -u ch39-filtered-diagonal-infimum.json -
~~~

[Replay script](ch39-filtered-diagonal-infimum.py) · [Rational certificate](ch39-filtered-diagonal-infimum.json) · [Download package](../ch39-omega-math-replay.zip)

[hessian]: https://github.com/the-omega-institute/trureturing-experiments/blob/fbe472eed32833ec748b38b681cdede4dc8debe9/experiments/ch39-omega-research/replay/ch39-filtered-diagonal-hessian.md
[orbit]: https://github.com/the-omega-institute/trureturing-experiments/blob/fbe472eed32833ec748b38b681cdede4dc8debe9/experiments/ch39-omega-research/replay/ch39-stationary-filtered-split-minima.md
[budget]: https://github.com/the-omega-institute/trureturing-experiments/blob/fbe472eed32833ec748b38b681cdede4dc8debe9/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
