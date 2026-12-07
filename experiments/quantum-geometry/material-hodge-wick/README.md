# Material-coordinate covariance of the transverse Wick density

At a material volume epoch, use the induced background material metric to pair the transverse strain with the Kelvin vorticity. On coexact one-forms their commutator is the square of the Hodge Laplacian times the bracket scale. The mixed density for nonnegative spatial tests has a support-local self-adjoint realization. The chosen Gaussian, Hodge spectral regulator and limiting density transform covariantly when the material metric and tests are carried by a volume-preserving relabeling. [Research issue #1921](https://github.com/the-omega-institute/trureturing-experiments/issues/1921) · [Both transverse polarizations with a coordinate contraction](https://github.com/the-omega-institute/trureturing-experiments/pull/1920)

## The metric pairing on the material slice

Let \(h\) be the background spatial metric written in the marked coordinates at the chosen epoch. It is flat, including after a smooth relabeling of the homogeneous torus. The normalized metric volume \(\nu_h=d\operatorname{vol}_h/\operatorname{Vol}_h\) agrees with the normalized material volume in the homogeneous chart and in every volume-preserving relabeling. Write \(D_0=d(\bar Z^*\omega)/d\nu_h\) for the constant material density in the normalized measure, and let the linear momentum one-form \(\pi\) be its canonical density divided by the same \(\nu_h\). The Kelvin normalization in these variables gives \(c_0=D_0^{-1}\). Use the pointwise \(h\) inner product and \(\nu_h\) to pair one-form readings.

The relational clock is half the logarithm of the strain determinant measured with respect to the material volume form. In volume coordinates it is \(\chi=\tfrac12\log\det B\) up to an additive constant. Its background derivative is minus the positive expansion. The linear strain \(S\) at fixed \(\chi\) is the same trace-corrected tensor as in the two-polarization marked construction. At a fixed epoch it is a gauge-invariant configuration field. After a nonlinear relabeling, the variation at fixed material positions cancels the spatial Lie variation of the carried background components. In material coordinates its response to a volume-preserving relabeling generator \(\eta\) is
\[
 \delta_\eta S^{ij}=\nabla^i\eta^j+\nabla^j\eta^i ,
\]
where \(\nabla\) is the Levi–Civita connection of \(h\). The trace correction has zero response because \(\operatorname{div}_h\eta=0\).

Use \({\cal C}=*_h d\) on one-forms with the given material orientation and \(\Delta_h=d\delta+\delta d\), the nonnegative Hodge Laplacian. Define
\[
 A=-{\cal C}(\operatorname{div}_h S)^\flat,\qquad
 V=-c_0 {\cal C}\pi .
\]
The curl is self-adjoint on smooth one-forms under the normalized metric pairing, so \(V(g)\) is the linear charge of \(\eta=-c_0({\cal C}g)^\sharp\). This is divergence-free. Flatness and the divergence-free condition give
\[
 (\operatorname{div}_h\delta_\eta S)^\flat=-\Delta_h\eta^\flat,\qquad
 \delta_\eta A=-c_0\,\Delta_h{\cal C}^2g.
\]
Both readouts are in the coexact one-form space, the closure of the image of \({\cal C}\). On this space \({\cal C}^2=\Delta_h\). The fixed-epoch configuration brackets of the strain descend through the constraints and vanish. The vorticity charge brackets vanish at zero label momentum. The mixed Peierls commutator is consequently \([A(f),V(g)]=-i\langle f,Pg\rangle_h\) on the coexact sector, with \(P=c_0\Delta_h^2\). The equality between Cauchy and Peierls brackets uses the compact time-step source of the linear Hamiltonian solution. [Marked charge and causal response](https://github.com/the-omega-institute/trureturing-experiments/tree/28a4ae8d03f9c4996f9ec965cdb4b3d04a2c314e/experiments/quantum-geometry/gravitating-vorticity)

## Local operator and regulator

The positive Hodge Laplacian on the coexact one-forms is strictly positive since the harmonic part is omitted. The balanced regular Gaussian has marginal covariance \(P/2\) and zero symmetric cross covariance. In a homogeneous chart the bracket is order four, with two canonical directions at each nonzero Fourier mode. The smooth symplectic plane projections are polynomially bounded, so the Gaussian extends to the marked smooth Cauchy algebra by the same complement construction as the coordinate version.

On the coexact one-particle space the annihilation field \((A-iV)/\sqrt2\) uses the multiplier \(T=\sqrt{c_0}\,{\cal C}^2\), which is differential on the ambient one-forms. For a real smooth \(f\) and a Hodge spectral cutoff \(P_\Lambda\), the equal-weight cutoff contraction is \(2d\Gamma(P_\Lambda T M_f T P_\Lambda)\). The pair creation and annihilation terms cancel in the pointwise metric contraction. For \(f\ge0\), close \(\sqrt f\,T\) on smooth one-forms in the ambient Hilbert space. Its adjoint contains compact smooth tests in \(f>0\) and \(L^2\) tests supported where \(f=0\), a dense subspace. The form of the closure gives the Friedrichs realization of \(T M_f T\). All exact and harmonic forms belong to the closed kernel by Hodge spectral truncation. The coexact space therefore reduces the form operator and its spectral resolution.

A pair of disjoint spatial supports has disjoint neighborhoods on the ambient space. As a differential expression, \(\sqrt f\,T\) agrees with its product by a smooth cutoff equal to one near the support. The graph closure preserves that identity. Any exterior \(L^2\) input separated from the support lies in the kernel by local smoothing. Thus the neighborhoods reduce the two ambient forms, with zero action outside their respective supports. The ambient spectral resolutions commute and restrict to the common coexact space. Their Fock lifts have commuting spectral projections. Weak graph closure and the \(H^2\) convergence of spectral cutoffs of smooth fields give Mosco convergence for the cutoff forms, with strong resolvent convergence after restriction and second quantization. [Form convergence theorem](https://doi.org/10.4310/CAG.2003.v11.n4.a1)

## Relabeling the apparatus

For an orientation-preserving material relabeling \(\phi\) preserving the material volume, use \(h'=(\phi^{-1})^*h\) and the test \(f'=f\circ\phi^{-1}\). The map \(U_\phi=(\phi^{-1})^*\) on one-forms is unitary for the two metric pairings. It intertwines \(d,*_h,\delta,\Delta_h\), hence the coexact subspaces, \(T\) and their spectral cutoffs. It carries \(P/2\) to the balanced covariance of the transported metric. Multiplication operators and the dense smooth cores also intertwine. Thus the transported Friedrichs mixed density is related to the initial one by conjugation with \(\Gamma(U_\phi)\), both at finite spectral cutoff and in the resolvent limit. The common support condition is invariant under the relabeling. The result compares the selected clock and metric apparatus carried between material charts at one epoch. The interacting and unequal-epoch dynamics remain open.

## Replay

The standard-library replay verifies the metric coexact projection, the curl-square identity, and covariance under an integer volume-preserving shear using exact rational data.

~~~sh
python3 -B ch39-material-hodge-wick.py
~~~
