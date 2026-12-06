# A sharp CFL threshold for periodic scalar source compatibility

The strict Courant–Friedrichs–Lewy (CFL) bound excludes every nonzero null Fourier coefficient of the massless point-split scalar source. The periodic linearized Einstein equation then has a solution exactly when the centered-zero coefficients of the source vanish. At the CFL equality, a two-mode scalar field can give a nonzero transverse trace-free coefficient with an exact value of \(1/9\) for the screen difference. [Research issue #1293](https://github.com/the-omega-institute/trureturing-experiments/issues/1293) · [Point-split scalar source](../scalar-spin2-source/README.md) · [Periodic source criterion](../periodic-spin2-source/README.md)

## A common coordinate rules out a massless triple

Use the centered time and spatial steps \(\tau>0,a_i>0\), with \(\alpha_i=(\tau/a_i)^2\) and \(C=\sum_i\alpha_i\). Consider a massless field on a finite spacetime torus, so every occupied real angular momentum \(\theta\) obeys
\[
 \sin^2\theta_0=\sum_i\alpha_i\sin^2\theta_i .
\]
The scalar may take finite Hermitian matrix values with symmetrized products. The source coefficient at \(r=p+q\) sums ordered pairs of field modes \(p,q\). Its bilinear tensor is \(B\otimes B-(R\otimes R-\eta R^2)/4\), where \(R_\mu=\sin(r_\mu)/a_\mu\), \(B_\mu=\sin(p_\mu-q_\mu)/(2a_\mu)\), and \(a_0=\tau\).

Suppose all three modes \(p,q,r\) are on the massless shell. Under \(C<1\), define the unit phase vectors
\[
 U(t)=(\cos 2t,\sin 2t),\qquad
 V(k)=\bigl(\sqrt{1-C},(\sqrt{\alpha_i}\cos 2k_i,\sqrt{\alpha_i}\sin 2k_i)_{i=1}^3\bigr).
\]
The dispersion relation is \(\cos 2\theta_0=1-C+\sum_i\alpha_i\cos 2\theta_i\). Thus the Gram matrix of \(U(0),U(p_0),U(r_0)\) equals that of \(V(0),V(p_{\mathrm{sp}}),V(r_{\mathrm{sp}})\), using the three differences \(p,q,r\). The temporal Gram rank is at most two. A linear dependence of the spatial vectors has coefficients summing to zero, since every first coordinate is the same positive number. Three distinct collinear points cannot lie on the unit sphere, so two of the spatial vectors coincide. Their spatial angular differences vanish modulo \(\pi\) in every coordinate. The massless relation gives the same for their temporal difference. This argument includes the branches related by shifts by \(\pi\).

For nonzero null \(R\), the repeated pair must make one input centered-zero. All its angles are integer multiples of \(\pi\), so \(B=R/2\) or \(-R/2\). Its whole bilinear tensor vanishes. Thus every nonzero null source coefficient is zero. The source is conserved by the point-split identity. At any non-null covector, dividing the conserved coefficient by \(R^2\) gives a periodic inverse. At a centered-zero covector the Einstein symbol vanishes. Projecting out that full sector removes the last source obstruction. The centered-zero sector includes both uniform and, for even periods, checkerboard components.

## The CFL equality

At \(C=1\), an upper-edge angle \(\theta_0=\pi/2\bmod\pi\) forces every \(\theta_i=\pi/2\bmod\pi\), since each \(\alpha_i>0\) and their sum is one. The same three Gram vectors can be compared with the spatial phase vector without the slack coordinate. Coincident temporal vectors force coincident spatial vectors and give the centered-zero cases above. When their three directions are distinct even as real lines, their Gram equality identifies the spatial span with the temporal plane. In each spatial phase plane, the projection has squared length \(\alpha_i\) at all three unit vectors. A homogeneous quadratic vanishing on three distinct lines in a plane vanishes identically. Applying this to the projection's squared length minus \(\alpha_i\) times the squared norm, each projected map is \(\sqrt{\alpha_i}\) times an orthogonal map. It fixes the reference phase direction, so each spatial doubled phase agrees with the temporal doubled phase up to a fixed sign in that coordinate. It follows that \(B\) is parallel to \(R\) and gives zero trace-free screen component.

The remaining nontrivial case has an antipodal temporal pair. An upper-edge input makes \(B=\pm R/2\), so its bilinear tensor is zero. The only possibility for nonzero trace-free screen stress is an upper-edge output. Then \(R_0^2=\tau^{-2}\), \(R_i^2=\alpha_i\tau^{-2}\), and \(B_i=-R_i\cos(2p_i)/2\). Use the spatial plane perpendicular to the spatial part of \(R\) as screen. The squared length of \(B\) projected onto it is
\[
 \|B_\perp\|^2=\frac{\sum_i\alpha_i\cos^2(2p_i)
               -\bigl(\sum_i\alpha_i\cos(2p_i)\bigr)^2}{4\tau^2}.
\]
In two screen dimensions \(B_\perp\otimes B_\perp\) has nonzero trace-free part precisely when this weighted variance is positive. This is a pairwise statement, so contributions from different pairs at one output still sum.

## A positive mass and its stability bound

For two modes on the same strictly positive mass shell, set \(M=\tau^2m^2>0\) and assume \(C+M\le1\), the global bound including the supplied mass. Add a fourth spatial phase plane with weight \(M\). Give both inputs the auxiliary spatial angle \(\pi/2\), so their output auxiliary angle is \(\pi\). The original massive input relations and the original massless output relation are now the massless dispersion relations in the enlarged phase embedding. The auxiliary components of the output covector and the relative covector are both zero, so the original bilinear stress components are preserved.

For \(C+M<1\), a centered-zero input in the enlarged spatial lattice is impossible because of its auxiliary angle. The strict Gram argument then forces a centered-zero output. At \(C+M=1\), a nonzero null output cannot be upper-edge because its physical spatial contribution is at most \(C<1\). If the three phase lines were distinct, the projection to the auxiliary phase plane would force an input with auxiliary angle \(\pi/2\) to have temporal angle \(\pi/2\bmod\pi\), contradicting distinct lines. After excluding centered-zero output, the remaining case is an upper-edge input. There \(B=\pm R/2\) and the whole null kernel vanishes. Thus the original source has zero coefficients at every nonzero null covector for \(M>0\) throughout \(C+M\le1\).

## Exact periodic comparison

Use period eight with \(\tau=1\) and \(a=(3,3/2,3/2)\), so \(C=1\). Let \(p=(1,1,0,2)\) and \(q=(1,1,2,0)\) in units of \(\pi/4\). For \(\phi(x)=\cos(p\cdot x)+\cos(q\cdot x)\), the two input modes have temporal and spatial squared sine values \(1/2\) after weighting, and the output \(r=(2,2,2,2)\) has value one. Here \(R=(1,1/3,2/3,2/3)\) and \(B=(0,0,-1/3,1/3)\). At \(+r\), the ordinary Fourier coefficient of the trace-free screen block has eigenvalues \(+1/18,-1/18\). The two ordered cosine pairs each carry weight \(1/4\). The replay checks the resulting difference \(1/9\) against the zero screen difference of the Einstein image. It also enumerates all shell pairs modulo \(\pi\) at \(C=3/4\) on the eight-period grid and checks the shifted branches. With the same spatial steps and \(m^2=1/4\), two massive modes give an exact nonzero null output at their own CFL equality and the entire source kernel there is zero.

These comparisons concern the supplied periodic, centered operator and free scalar equation. The massless example at CFL equality uses the repeated-root edge of the Einstein time evolution. The response with past data is a separate boundary problem. [Retarded spin-two comparison](../retarded-spin2-source/README.md) · [A related three-wave question for a different lattice dispersion](https://arxiv.org/abs/1810.06902)

~~~sh
python3 experiments/quantum-geometry/scalar-spin2-cfl/ch39-scalar-spin2-cfl.py
~~~
