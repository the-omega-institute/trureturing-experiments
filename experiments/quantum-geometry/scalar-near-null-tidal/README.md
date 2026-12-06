# Bounded near-null tidal curvature for a periodic scalar source

The periodic inverse of the centered Einstein stencil divides by the squared covector norm. For exactly conserved massless scalar stress under a strict CFL bound, a phase Gram identity controls this divisor in two trace-free tidal readings. With bounded physical input frequencies, both curvatures stay bounded per Fourier pair during mesh refinement. They can approach positive limits along input pairs whose directions change with the mesh. [Research issue #1298](https://github.com/the-omega-institute/trureturing-experiments/issues/1298) · [Exact null compatibility](../scalar-spin2-cfl/README.md)

## Phase identity away from the null shell

Use the massless scalar and linearized Einstein operators of the previous comparison. Set \(\alpha_i=(\tau/a_i)^2\), \(C=\sum_i\alpha_i<1\). For one ordered unit Fourier pair of shell angles \(p,q\), write \(r=p+q\), \(d=p-q\), and
\[
 a=\sin r_0,\quad b=\sin d_0,\quad
 X_i=\sqrt{\alpha_i}\sin r_i,\quad Y_i=\sqrt{\alpha_i}\sin d_i,\quad
 x=\|X\|^2,\quad \Delta=x-a^2.
\]
Then the output squared centered covector is \(R^2=\Delta/\tau^2\). Define even spatial vectors
\[
 U=(\sqrt{1-C},(\sqrt{\alpha_i}\cos r_i)_i),\qquad
 V=(\sqrt{1-C},(\sqrt{\alpha_i}\cos d_i)_i).
\]
At the three spatial phase arguments \(-r_{\rm sp}/2,r_{\rm sp}/2,d_{\rm sp}/2\), the unit vectors in the earlier phase embedding are \((U,-X),(U,X),(V,Y)\). Let \(G\) be their Gram matrix. The corresponding temporal vectors lie in a plane, so their Gram determinant is zero. The two Gram entries for the differences \(p,q\) agree by the input shell equations. The remaining entry is \(1-2x\) in space and \(1-2a^2\) in time. The product of the two common entries is
\(\cos(r_0+d_0)\cos(r_0-d_0)=1-a^2-b^2\).
Subtracting the Gram determinants gives \(\det G=4\Delta(b^2-x)\).

The sum and difference of the first two spatial vectors are orthogonal. When \(x>0\), their spans are the directions of \((U,0)\) and \((0,X)\). Orthogonal projection of the third gives
\[
 x(1-x)\bigl(\|V_{\perp U}\|^2+\|Y_{\perp X}\|^2\bigr)=\Delta(b^2-x).
\]
Here \(\|U\|^2=1-x\ge1-C>0\).

## The two curvature readings

Take the spatial screen orthogonal to \(X\), and let the spatial longitudinal unit vector be parallel to \(X\). For \(\Delta\ne0\), choose the periodic response \(H=T/R^2\). On the screen the trace-free parts of \(H\) and the metric perturbation agree. The scalar improvement term is pure trace there. The remaining rank-one screen tensor is proportional to \(Y_{\perp X}\otimes Y_{\perp X}\). Its trace-free part in two dimensions has operator norm \(\|Y_{\perp X}\|^2/2\) before multiplying by that proportionality coefficient.

Two linearized Riemann readings with screen indices \(A,B\) are the trace-free parts of \(R_{LALB}\) in the longitudinal spatial direction and \(R_{0A0B}\) in the temporal direction. Both are gauge invariant. Their norms for the one ordered Fourier pair are
\[
 K_{\rm sp}=\frac{x\,\|Y_{\perp X}\|^2}{16\tau^2|\Delta|},
 \qquad
 K_{\rm el}=\frac{a^2\,\|Y_{\perp X}\|^2}{16\tau^2|\Delta|}.
\]
The two derivatives in each curvature multiply the screen metric by \(x/(2\tau^2)\) and \(a^2/(2\tau^2)\), respectively. The phase identity therefore gives
\[
 K_{\rm sp}\le\frac{|b^2-x|}{16\tau^2(1-x)},\qquad
 K_{\rm el}\le\frac{1}{16\tau^2}
 \left(\frac{|b^2-x|}{1-x}+\|Y\|^2\right).
\]
The electric inequality uses \(a^2\le x+|\Delta|\). When \(x=0\) and \(\Delta\ne0\), the spatial curvature vanishes and any chosen two-dimensional spatial plane has electric trace-free norm at most \(\|Y\|^2/(16\tau^2)\).

At fixed spacings, a limiting nonzero null output under strict CFL forces one input to be centered-zero. Then \(b^2=x\) and \(Y=\pm X\). The spatial bound tends to zero and the electric bound tends to zero if its extra term is kept as \(\|Y_{\perp X}\|^2/(16\tau^2)\). Thus these curvature readings of the particular source response extend continuously by zero. This choice sets any homogeneous null gravitational contribution to zero.

For refinement with fixed positive slack \(1-C\), bounded physical frequency angles divided by the corresponding time or space steps give \(x,b^2,\|Y\|^2=O(\tau^2)\). The curvature bounds are then \(O(1)\) even when \(\Delta\) approaches zero. The estimates are per pair. A finite sum is controlled by the corresponding sum of weighted bounds.

## Two types of refinement

For fixed collinear continuum spatial vectors \(sn,tn\), where \(n\) is a spatial unit direction and the temporal branches have signed leading frequencies \(s,t\), let \(a_i=c_i\tau\) with fixed \(c_i\). Assume \(st(s+t)\ne0\). Put \(J=\sum_i c_i^2 n_i^4\ge1/C>1\) by Cauchy–Schwarz. The input time angle for \(sn\) is \(\tau s+(1-J)\tau^3s^3/6+O(\tau^5)\). The resulting gap is \(\Delta=(1-J)st(s+t)^2\tau^4+O(\tau^6)\). Both \(X,Y\) are collinear to first order, giving \(\|Y_{\perp X}\|^2=O(\tau^6)\). Thus both screen curvatures are \(O(\tau^2)\) in this fixed-vector limit.

For a sequence of changing directions, take \(a_i=2\tau\) and the spatial angles \((k,\ell,0),(k,-\ell,0)\), with \(\sin^2 k=4\tau^2\) and \(\sin^2\ell=4\tau^4\). Take equal positive time angles determined by the shell equation. In this symbol-level family, \(x=4\tau^2+O(\tau^4)\), \(a^2=4\tau^2+O(\tau^4)\), \(\|Y_{\perp X}\|^2=4\tau^4+O(\tau^8)\), and
\(\Delta=-16\tau^4+8\tau^6+4\tau^8\).
Both norms tend to \(1/16\). The exact replay uses the rational squared sines. Their angles define real Fourier characters and need not be commensurate on a finite torus.

For a commensurate comparison, set \(\tau=\pi/N\), \(k=2\tau\), \(\ell=2\tau/N\), and the common input time angle to \(\tau\). Choose the common spatial ratio \(\alpha_i=\sin^2\tau/(\sin^2 k+\sin^2\ell)\) so both inputs satisfy the shell equation. Then \(C\to3/4\). All angles are in \(\pi/N^2\) units and fit period \(2N^2\). The spatial aspect ratios vary with the mesh and the physical periods grow. Writing \(\beta=1/\pi\), the same expansions give \(\Delta=-4(\beta^2+3)\tau^4+O(\tau^6)\), \(\|Y_{\perp X}\|^2=4\beta^2\tau^4+O(\tau^6)\) and limiting norms \(1/[4(1+3\pi^2)]\). Thus exact finite periodic models can have a nonvanishing near-null curvature in refinement.

~~~sh
python3 experiments/quantum-geometry/scalar-near-null-tidal/ch39-scalar-near-null-tidal.py
~~~
