# Local weak homogeneous-volume clock across a curved radiation cusp

The conservative marked Einstein–Euler development admits local material coordinates with a prescribed spatially homogeneous volume and a positive lapse bounded above and below. The time function and its inverse coordinate map are Lipschitz. The leaves have a corner at the separating cusp. The construction uses the bounded-variation Glimm evolution with a fixed Courant ratio chosen below the light speed. It uses the essentially uniform double-rarefaction comparison in the curved development. [Marked development](https://github.com/the-omega-institute/trureturing-experiments/pull/2809) · [Curved fan comparison and regular-clock obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/2815)

## The Eulerian slope equation

Use the conformal coordinates \((t,x)\) with cusp at \(x=0\), the volume factor \(G=\alpha+2\beta\), and the material map \(Z\) from current conservation. Here \(D=e^G n\gamma\), \(Z_x=D/D_0\), \(Z_t=-vD/D_0\) and \(Z(0,x)=x\). The unperturbed material slice has constant physical volume density \(V_0=e^{G(0,x)}\). Both initial velocities have the prescribed signs on short open half-intervals, negative on the left and positive on the right, by their one-sided cusp traces.

For an Eulerian graph \(t=g(s,x)\) with slope \(p=g_x\), its material label derivative along the graph is \(D(1-vp)/D_0\). On a strictly spacelike graph the induced volume density in material coordinates is
\[
 V=\frac{D_0\sqrt{1-p^2}}{n\gamma(1-vp)}.
\]
Define \(b=\sqrt{1-(V_0n/D_0)^2}\). The two roots for \(V=V_0\) are
\[
                    p_\pm=\frac{v\pm b}{1\pm vb}.
\]
This follows by writing \((p-v)/(1-vp)=\pm b\). The flat comparison has \(0<n_c\le\bar n\le n_1\), \(|\bar v|\le v_0<1\), and \(V_0 n_1/D_0=1/\gamma_0<1\). In that comparison both roots therefore lie in a compact subinterval of \((-1,1)\) and are uniformly separated. Choose \(p_0<1\) strictly larger than the maximum of their magnitudes in the comparison, and choose a Courant ratio \(\lambda\) with \(p_0<\lambda<1\). Construct the marked development and its curved fan comparison at this ratio. The local material density estimates allow shrinking the box so that both actual roots obey \(|p_\pm|\le p_0\), and \(V_0n/D_0\) stays in a compact subinterval of \((0,1)\). The same bounds hold for the initial traces. Initially \(V_0 n/D_0=1/\gamma\), so \(b=|v|\) and \(p_+(0,x)=0\) on the left half and \(p_-(0,x)=0\) on the right half.

## A variation bound on spacelike curves

For the acoustic variables use the invariants \(r=\operatorname{artanh}v-\frac{\sqrt3}{4}\log\rho\) and \(s_3=\operatorname{artanh}v+\frac{\sqrt3}{4}\log\rho\), with the contact variable \(\widehat\Sigma\) of the marked development. Let \(L(U_L,U_R)\) be the nonnegative directed fluid wave cost of that construction. Define an augmented cost of an ordered pair by adding \((r_R-r_L)+(s_{3,R}-s_{3,L})\) to a sufficiently large fixed multiple of \(L\). Also add the ordinary \(\ell^1\) jump of the homogeneous metric characteristic variables, including the speed-zero variable. Denote the full cost by \(C(U_L,U_R)\), where \(U\) now includes the full first-order state.

This cost has the directed triangle inequality. The invariant increments telescope and the other costs satisfy it individually. It is additive under ordered subdivision of any exact homogeneous fan. For the fluid part, a pure rarefaction contributes its positive invariant increment, a contact contributes its contact cost, and on a shock the invariant decrement is bounded by a constant times the shock strength. The shock portion of \(L\) is at least half the principal shock strength. Hence a sufficiently large multiplier makes the augmented per-wave cost nonnegative and comparable to the ordinary variation through that wave on the compact state range. A metric constant-speed wave contributes its own variation. The fluid fan lies strictly between the outer metric null speeds, with the speed-zero variable entering only the independent linear metric advection. The total cost through the combined homogeneous solution is the sum of its component costs, including when component waves coincide. In particular the cost controls the pair difference of the full state. The exact wave formulas in the marked construction show that the fluid cost is Lipschitz in the differences of the primitive variables on the same compact range. The invariant increments are linear in those differences. The source map \(\Phi_h\) has increments that are \(Ch\)-Lipschitz, so for some fixed \(M\)
\[
 C(\Phi_h U_L,\Phi_h U_R)\le (1+Mh) C(U_L,U_R).
\]
Here \(h=\lambda\Delta x\) is the time step.

On a periodic staggered mesh, homogeneous row \(j\) has fans at sites \(i\) of the appropriate parity. Let \(a_i^j\) denote a full fan's cost. Adjacent fans in one row are \(2\Delta x\) apart and have support radii at most \(h<\Delta x\). Each reset samples an ordered position of each fan before the source kick, with left and right portions of cost \(l_i^j,r_i^j\) and \(l_i^j+r_i^j=a_i^j\). Sampling in a constant region makes one portion zero. The next row has fans at the intervening sites \(i+1\). Via the common state between two incident fans, the directed triangle inequality and the source estimate give
\[
                  a_{i+1}^{j+1}\le (1+Mh)(r_i^j+l_{i+2}^j).
\]
The formulas are pointwise in the choices of row offsets. In particular they hold for the subsequence used in the conservation and entropy consistency argument.

Normalize row \(j\) weights by \((1+Mh)^{-j}\). Each node sends its left and right fractions to its two neighbors in the next row. At each receiver discard the incoming excess above its required normalized cost. This is possible by the displayed inequality, preserves the masses of the required nodes, and represents them by nonnegative weights on paths of time step \(h\) and spatial step \(\pm\Delta x\). The initial mass on a period is bounded by the initial total variation. On any bounded lift up to a fixed short time, only a bounded number of periods can supply paths entering the region, since the path speed is at most \(1/\lambda\). The mass required for that lift is bounded independently of the mesh.

Let \(t=f(x)\) be any graph of slope bounded by \(p_0\) in the lift, extended with the same Lipschitz constant beyond its interval. Along a path, the increment in \(t_j-f(x_i)\) is at least \(h-p_0\Delta x>0\). A path has at most \(C_1(1+w/h)\) nodes satisfying \(|t_j-f(x_i)|<w+C_2h\). If a homogeneous fan slab intersects the tube \(\{|t-f(x)|<w\}\), its center at the start of the slab satisfies this enlarged condition, since its spatial and time extents are at most \(h\). Its total spatial variation integrated over its time slab is at most a constant times \(h a_i^j\). Sum these contributions by the weighted paths and use the bounded factor \((1+Mh)^j\) up to the prescribed time. The spatial derivative measure on the tube is at most \(C_3(w+h)\) for the approximate full state. Horizontal sampling and source jumps have no spatial derivative measure on their time planes. Lower semicontinuity of spatial variation on open tubes under the strong local \(L^1\) convergence gives
\[
                  |D_x U|(\{|t-f(x)|<w\})\le C_3 w
\]
within the fixed local region. The constant is independent of the graph and the tube width. To justify the spacetime derivative bound for the limit, take the conservative stress and current variables together with the linear first-order metric variables. Their balance laws give \(D_t U=-D_x F(U)+T\,dt\,dx\), with locally Lipschitz flux on the compact state range and bounded source. The change from these variables to the wave coordinates above is smooth on the range. The BV chain rule bounds their derivative measures and the measure \(|D_t p_\pm|\) by a constant times \(|D_x U|+dt\,dx\). Thus
\[
                  |D_t p_\pm|(\{|t-f(x)|<w\})\le C_4 w.
\]
The constants can depend on the fixed input, the compact range and the Courant margin. No derivative estimate on a time-sampling jump of the approximate solution is used.

## Construction of a weak clock

Extend each slope field to negative time by its own initial spatial profile. Its initial \(L^1_x\) trace is continuous, so \(D_t p_\pm\) has zero measure on the initial plane and negative-time half. The tilted-tube estimate continues to hold locally. Convolve the extended fields with a nonnegative smooth kernel at scale \(\epsilon\), away from the lateral boundary, to obtain \(p_\pm^\epsilon\) with the same \(p_0\) bound. On any graph \(t=f(x)\) of slope at most \(p_0\) inside a smaller box,
\[
               \int |\partial_t p_\pm^\epsilon(f(x),x)|\,dx\le C_5 .
\]
Indeed the convolved derivative is bounded in absolute value by the convolution of the positive measure \(|D_t p_\pm|\) with the kernel. On integrating in \(x\), a point of that measure is tested only for \(x\) within \(O(\epsilon)\) of its spatial coordinate, and only if it lies within an \(O(\epsilon)\) tube of the graph. The kernel has size \(O(\epsilon^{-2})\). The spatial integration and the measure bound cancel the two inverse factors.

Solve the ordinary differential equations on the two half-intervals with common center value \(g_\epsilon(s,0)=s\). Use \(p_+^\epsilon\) on \(x<0\) and \(p_-^\epsilon\) on \(x>0\). Choose a fixed small rectangle in \((s,x)\) so that the estimate \(|g_\epsilon(s,x)-s|\le p_0|x|\) keeps the solution inside the smaller box. The variational equation for \(\partial_s g_\epsilon\) and the previous integral bound imply
\[
            e^{-C_5}\le \partial_s g_\epsilon(s,x)\le e^{C_5}.
\]
The zero-time solution converges uniformly to the initial line. For each half, set \(d(x)=g_\epsilon(0,x)\) and use the corresponding mollified field \(p^\epsilon\). Then
\[
 |d'(x)|\le |p^\epsilon(0,x)|
       + |d(x)|\int_0^1|\partial_t p^\epsilon(\theta d(x),x)|\,d\theta .
\]
The integral of the second coefficient has the same uniform bound, since each interpolating graph \(\theta d\) is \(p_0\)-Lipschitz. On each chosen half, the unregularized initial trace is zero. Convolution at zero tends to that trace in \(L^1_x\), by the continuous \(L^1_x\) time trace of the extended fields and continuity of spatial translations. Gronwall's inequality with \(d(0)=0\) gives uniform convergence of \(d\) to zero.

Take a locally uniform limit \(g\) on the smaller rectangle. It satisfies \(g(0,x)=0\), and for \(s\ge0\) it has \(e^{-C_5}s\le g(s,x)\le e^{C_5}s\). The uniform two-sided time difference bound and spatial Lipschitz bound make \((s,x)\mapsto(g(s,x),x)\) bi-Lipschitz. The limit satisfies \(g_x=p_+(g,x)\) on the left and \(g_x=p_-(g,x)\) on the right almost everywhere. To pass this equation to the limit, first replace the two fields by smooth local \(L^1\) approximations. The errors under either chart are bounded by a constant times their ambient \(L^1\) errors using the uniform inverse bounds. The smooth approximations converge under the uniform chart convergence. Consequently the pulled back mollified fields converge in \(L^1\) and identify the distributional spatial derivative of \(g\). This also shows uniqueness among bi-Lipschitz charts with the same branch choices, slope bound and center normalization. Compare a second chart to \(g_\epsilon\) by integrating their slope difference. The straight interpolation between their graphs is still \(p_0\)-Lipschitz, so the mollified derivative bound and Gronwall estimate the difference by the spatial integral of the error from replacing \(p_\pm\) by \(p_\pm^\epsilon\) along the second chart. Integrate in \(s\) and use its bi-Lipschitz bound to send the error to zero.

For each sufficiently small fixed \(s>0\), the graph has opposite slopes bounded away from zero near the center on its left and right. For the flat central profile the two roots there are opposite and nonzero. The uniform comparison and the bounds on \(g_\epsilon-s\) give the same strict inequalities in the appropriate near-center pieces before taking the limit, with \(\epsilon\) sufficiently small for that \(s\). They survive as bounds on one-sided difference quotients of \(g\). The corner permits the branch change required by the regular-clock obstruction.

## An advancing prescribed volume

Let \(V(s)\) be a positive \(C^1\) volume profile with \(V(0)=V_0\). The same construction works after reducing the time and spatial intervals. In the slope formula replace \(V_0\) by a parameter \(V\) in a sufficiently small fixed interval about \(V_0\). Both fields still have the strict \(p_0\) margin and uniform tilted derivative bounds there. The gap gives a bound \(|\partial_V p_\pm|\le M_V\) which is preserved by convolution in \((t,x)\). Use \(p_\pm^\epsilon(t,x;V(s))\) in each ordinary differential equation. The variational equation now has the extra forcing \(V'(s)\partial_V p_\pm^\epsilon\). Its integrating factor has logarithm bounded in absolute value by \(C_5\). The initial derivative in \(s\) is one, and the contribution to this initial value formula from the forcing has magnitude at most \(e^{C_5}M_V\sup|V'|\,|x|\) before multiplication by the final factor. Choose the half-interval length to make this bound at most \(1/2\). The derivative in \(s\) then remains uniformly positive and bounded. At \(s=0\) the same zero-profile proof applies, since \(V(0)=V_0\).

For convergence of the composed slope fields with the variable parameter, their uniform Lipschitz bound in \(V\) allows finite interpolation in that parameter. At each of the finitely many fixed values use the \(L^1\) argument above, then decrease the spacing. The result has exactly the prescribed volume \(V(s)\) almost everywhere. In particular one can choose a strictly positive volume rate. The bi-Lipschitz chart and lapse statements below apply to this construction as well.

## Material coordinates and lapse

Write \(p=g_x\) along the clock and let \(Z(s,x)=Z(g(s,x),x)\). Almost everywhere in the bi-Lipschitz chart,
\[
     \partial_x Z\big|_s=(D/D_0)(1-vp)>0,qquad
     \partial_s t\big|_Z=\frac{g_s}{1-vp}.
\]
Both quantities have positive upper and lower bounds. The first bound allows inversion from \((s,x)\) to \((s,Z)\) on a smaller fixed material interval. The induced spatial volume density is \(V(s)\), which equals \(V_0\) for the constant-profile construction, by the slope equation, and the positive lapse is
\[
              N=\frac{e^\alpha g_s}{\sqrt{1-p^2}}.
\]
For instance, the determinant of the longitudinal metric in \((s,x)\) is \(-e^{4\alpha}g_s^2\), and its spatial entry is \(e^{2\alpha}(1-p^2)\). The lapse does not change under the spatial-coordinate change at fixed \(s\). It is bounded above and below away from zero almost everywhere. The clock and the chart extend continuously to the exact initial labels. The weak equations in the original conformal chart are those of the marked development. This local material slicing does not require transforming distributional curvature by a nonsmooth change of coordinates.

## Replay

The standard-library script pins the curved development and its comparison estimate. It checks the Eulerian volume roots and the initial branch condition in exact rational arithmetic. It exercises the path count and a weighted split on small lattices, including the loss of strict transversality at the Courant boundary.

~~~sh
python3 ch39-radiation-curved-weak-volume-clock.py
~~~

Use `--sources PATH` if the source experiments are outside the sibling directories.
