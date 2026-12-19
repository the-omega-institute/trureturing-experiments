# A strictly timelike source in the mixed second Wick response

Use the four-dimensional radiation geometry \(g_0=(A t)^2\eta\) on a finite conformal-time slab with \(t>0\), a massless minimally coupled scalar, and the incoming conformal plane-wave vacuum. The normalized Wick square \(J=a^2\langle\phi^2\rangle_{\rm ren}\) can respond at mixed second order to an earlier potential supported strictly inside the past light cone. Its first variation with respect to that earlier potential vanishes. This occurs when a later potential meets a nonparallel pair of null segments from the earlier support to the observation point. [First variation for homogeneous radiation pulses](https://github.com/the-omega-institute/trureturing-experiments/blob/c0c868b40cd273e81cd23cb9b042592e9efd4c56/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)

## Ordered second variation

Let \(P_0=\partial_t^2-\Delta\) and \(G\) be its retarded Green kernel, so \(G((t,x),(s,y))=\delta(t-s-|x-y|)/(4\pi |x-y|)\) on the future null cone away from its vertex. Prescribe smooth compact real potentials \(V,W\), with the support of \(W\) strictly earlier in coordinate time than the support of \(V\). Solve
\[
 P_0 a_{\lambda,\mu}=(\lambda V+\mu W)a_{\lambda,\mu}
\]
with the unperturbed initial data of \(A t\) before the two supports. On the fixed finite slab, \(G\) maps bounded forcing to a bounded function with norm at most half the squared slab length. The integral equation and small parameters give \(a_{\lambda,\mu}>0\) uniformly on the slab. The scale factor is smooth by the normally hyperbolic Cauchy problem. Thus these potentials arise from genuine smooth prescribed conformal metrics \(g_{\lambda,\mu}=a_{\lambda,\mu}^2\eta\). The conformal field \(\chi=a_{\lambda,\mu}\phi\) solves \((P_0-\lambda V-\mu W)\chi=0\) by direct rescaling. Its incoming two-point function is the flat vacuum \(w_0\) in conformal coordinates. [Retarded Cauchy evolution and support](https://arxiv.org/abs/0806.1036)

At zero parameters the first variations in each field slot are \(G V\chi_0\) and \(G W\chi_0\). The mixed derivative is \(G V G W\chi_0\), since strict temporal ordering makes \(G W G V=0\). These identities follow by differentiating the linear retarded Cauchy equations, or by iteration of the retarded integral equation on compact sources. In the two-point function the mixed derivative has two terms from putting both insertions in the same slot and two terms from putting one in each slot. When the observation point is \(X\) and coincidence is taken on the separated configuration below, their sum is
\[
 \begin{split}
 \partial_\lambda\partial_\mu J(X)\big|_{0}
 =\iint V(Y)W(Z)\big[
 &G(X,Y)G(Y,Z)\,w_0^{\rm sym}(X,Z)\\
 +{}&G(X,Y)G(X,Z)\,w_0^{\rm sym}(Y,Z)
 \big]\,dY\,dZ,
 \qquad
 w_0^{\rm sym}(X,Z)=w_0(X,Z)+w_0(Z,X).
 \end{split}
 \tag{1}
\]
The two chronological orders of the field slots are already included in \(w_0^{\rm sym}\). The mixed term involves the two independent parameters, so this is its coefficient without a factorial.

## A separated null chain

Take \(X_0=(4,\mathbf0)\), \(Y_0=(3,e_1)\), \(Z_0=(2,e_1+e_2)\), where \(e_1,e_2\) are spatial unit vectors. Future segments from \(Z_0\) to \(Y_0\) and from \(Y_0\) to \(X_0\) are null, while \(X_0-Z_0\) is strictly timelike. Take \(V,W\) nonnegative, positive near the two corresponding centers, with small supports about them. They can be chosen so that every point of \(\operatorname{supp} W\) is strictly timelike to every point of a fixed open observation neighborhood \(O\) of \(X_0\). Also \(V=W=0\) there. Hence \(G(X,Z)=0\) on the earlier support for all \(X\in O\). In the first variation, each slot containing \(G W\) vanishes on \(O\). In the mixed variation, both cross-slot terms vanish on \(O\times O\) for the same reason. The surviving terms have one unperturbed vacuum slot and one ordered Green chain.

On this open product the remaining two-point kernel is smooth. Indeed \(w_0(X',Z)\) for \(X'\in O\) and \(Z\in\operatorname{supp}W\) is a smooth function because of strict timelike separation. Using the two Green kernels integrates \(Y^0=X^0-|\mathbf X-\mathbf Y|\) and \(Z^0=Y^0-|\mathbf Y-\mathbf Z|\), where the spatial lengths are bounded away from zero on the supports. These are independent constraints in the two integration times, with triangular Jacobian of determinant one. The resulting compact spatial integral of a smooth integrand, with denominators bounded away from zero, is smooth in both observation slots. This proves the coincidence formula for the surviving part of (1), without forming a product of singular distributions at a null-separated pair of vacuum arguments.

For the Wick subtraction near observation, the local conformal potential is identically zero for every parameter value. The scalar curvature there is \(R[g_{\lambda,\mu}]=6a_{\lambda,\mu}^{-3}P_0a_{\lambda,\mu}=0\). The minimal and conformally coupled local wave equations therefore coincide on \(O\), and the conformal transformation of the Wick square differs from the flat subtraction only by a local multiple of the scalar curvature at coincidence. This term vanishes here, including the usual finite curvature ambiguity of the Wick square. Equivalently one may use the conformally transported flat Hadamard subtraction first and then the coincident transformation formula on this region. The state is Hadamard by propagation from the common incoming vacuum. Differentiation of the two-point function commutes with the localized smooth coincidence above, so (1) is the physical normalized Wick-square derivative. [Coinciding conformal Hadamard subtraction, Lemma 2.5](https://arxiv.org/pdf/0806.0803#page=9) · [Local Wick renormalization](https://arxiv.org/abs/gr-qc/0103074)

Finally, for the strict timelike arguments in the surviving integral,
\[
 w_0^{\rm sym}(X_0,Z)
   =-\frac{\hbar}{2\pi^2[(X_0^0-Z^0)^2-|\mathbf X_0-\mathbf Z|^2]}<0.
\]
The two retarded Green factors have positive weights on the chain. Near the prescribed centers the constraints meet the regions of strict positivity of the two potentials, giving an open set of spatial integration variables with strictly negative integrand. Thus the mixed derivative at \(X_0\) is strictly negative. The earlier source contributes through the intermediate scattering event despite vanishing at first order. This is a response of the conformal vacuum on prescribed trials. The coupled metric equation and the state-dependent smooth covariance contribution have separate terms.

## Replay

Run `python3 -B ch39-radiation-timelike-wick-variation.py`. The Python companion verifies strict timelike separation on explicit rational neighborhoods, computes a positive-volume patch of the double null chain and bounds the negative mixed coefficient on that patch. Supply the immutable homogeneous first-variation README if the neighboring copy has changed.
