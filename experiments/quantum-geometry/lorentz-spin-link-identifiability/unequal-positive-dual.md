# Unequal positive face weights on the pinned spin-link graph

[The reference graph](two-face-release-and-bifurcation.md) was established in experiment #3420. Its paths are \(p_0=(0,1)\) and \(p_i=(0,i+1,1)\) for \(1\le i\le4\). The first edges on \(p_1,\ldots,p_4\) carry the identity rest rotation. The free path products \(u,v,w\) range independently over \(SO(3)^3\), with \(p_3,p_4\) pinned to the physical classes \(A=[K],B=[K^{-1}]\). The cost is the weighted sum of squared-overlap defects for the five ordered faces. This is a finite fixed-graph result.

## Global minimum and face angles

Choose the short unit lifts \(K=(3I+4J)/5\) and \(-K^{-1}=(-3I+4J)/5\). Their dot product and oriented area in the \((I,J)\) plane are \(7/25\) and \(24/25\), so the pin separation \(\delta\) satisfies \(0<\delta<\pi/2\). The loop \(p_ip_j^{-1}\) has ordered spin product \(q_j^{-1}q_i\), with scalar part \(q_i\cdot q_j\). Its unweighted defect is \(1-(q_i\cdot q_j)^2=\sin^2 d([q_i],[q_j])\) and its physical rotation angle is \(2d([q_i],[q_j])\).

Write \(Q(h,k;s)=\sqrt{(h+k)^2-4hk\sin^2s}\) and \(C(h,k;s)=(h+k-Q(h,k;s))/2\). At a fixed separation \(d=d(v,w)\), eliminating \(u\) uses the leading eigenline of the weighted sum of the two projectors and gives \(C(a,b;d)\). Values \(d>\delta\) are strictly dominated by \(v=A,w=B\) with optimal \(u\), since \(C\) strictly increases and \(\eta\ge0\). For \(d\le\delta\) the comparison distances satisfy \(x=d(A,v)\), \(y=d(w,B)\), and \(x+y\ge D=\delta-d\). Strict increase of both comparison costs lets one reduce any excess and realize the two distances on the ordered arc \(A,v,w,B\). At equality, concatenating the three geodesic segments gives the unique short pin geodesic.

For \(0<d<\delta\), the first split (the location of \(u\) between \(v,w\)) and the comparison split (the location of \(v,w\) on the pin arc at fixed \(d\)) each minimize \(h\sin^2s+k\sin^2(L-s)\) on \(0\le s\le L<\pi/2\), with \(h,k>0\) and \(L>0\). The derivative is negative at \(0\) and positive at \(L\), and is a nonzero sinusoid in \(2s\) on an interval of length less than \(\pi\). Thus the minimizer of each split is unique and interior with positive curvature.

The reduced energy is \(C(a,b;d)+\eta\sin^2 d+C(l,r;D)\). The sign of its derivative for \(0<d<\delta\) is the sign of \(R(d)-1\), where
\[
 R(d)=\frac{\sin(2d)}{\sin(2D)}\frac{Q(l,r;D)}{lr}
       \left(\frac{ab}{Q(a,b;d)}+\eta\right).
\]
The sine ratio has logarithmic derivative \(2\sin(2\delta)/(\sin(2d)\sin(2D))>0\). The other positive factors increase. The limits of \(R\) at the endpoints are \(0\) and \(+\infty\), so its unique root at \(R=1\) gives the global minimum and positive reduced curvature. The splits force
\[
 A<v<u<w<B
\]
on the unique short arc. Hence **each** distance for \(f_{01},f_{02},f_{13},f_{24}\) is strictly positive and at most \(\delta<\pi/2\). The distance for \(f_{12}\) is \(d\in(0,\delta)\), giving a strictly nonflat angle there when \(\eta>0\). When \(\eta=0\) the action omits that term and the same ordered solution still has \(d>0\). Connectivity with distinct pins also proves positive total energy. The strict ordering gives the separate conclusion for every active face.

The axial half-Hessian is positive by the two positive split curvatures and the positive reduced curvature. For a transverse direction let \(D_{ij}=q_i\cdot q_j>0\), and let \(r_i=q_i\cdot n>0\), with \(n\) the short anchor midpoint lift. If \(\omega_{ij}\) is the face weight, the stationary equation projected onto \(n\) gives \(\sum_j\omega_{ij}D_{ij}^2r_i=\sum_j\omega_{ij}D_{ij}r_j\) at each free index. The normal half-Hessian applied to a vector \(z\), with \(z=0\) at the pins, therefore equals
\[
 \sum_{\{i,j\}} \omega_{ij}D_{ij}r_i r_j(z_i/r_i-z_j/r_j)^2.
\]
Each free index connects to a pin along positive-weight edges, including at \(\eta=0\), so the form is positive definite. Independent reflections in the two normal directions eliminate mixed terms. This gives nine positive physical directions. Spin sign changes identify lifts of the same physical rotation.

## Exact witness and replay

On this graph choose the three free unit lifts \((I+7J)/\sqrt{50}\), \((7I+24J)/25\), and \(J\) in path order. The two comparison weights are \(625/429\) and \(1\), and the coupling is \(425/336\). With \(a=b=1\), \(u\) is the projective midpoint because \(v+w\) is proportional to \(I+7J\). On the short arc, \((\cos d,\sin d)=(24,7)/25\), \((\cos x,\sin x)=(117,44)/125\), and \((\cos y,\sin y)=(4,3)/5\). The common torque identity is
\[
 l\sin(2x)=r\sin(2y)=\sin d+\eta\sin(2d)=24/25.
\]
The split minimum and reduced stationarity follow, so the global comparison identifies this stationary configuration as the unique physical global minimum. The five exact unweighted costs in face order are \(1/50,1/50,49/625,1936/15625,9/25\). All five faces are active and their weighted sum is \(10603/15600\).

Run the standalone Python standard-library replay from this directory.

    set -o pipefail
    python3 -IBS replay-unequal-positive-dual.py | diff -u unequal-positive-dual.replay.json -

The verifier checks the pin separation, ordered arc, stationary equations, five face costs and positive axial and normal Hessian pivots for the exact rational example.

[Exact replay](replay-unequal-positive-dual.py) · [Recorded output](unequal-positive-dual.replay.json) · [Accepted reference experiment](https://github.com/the-omega-institute/trureturing-experiments/pull/3420)
