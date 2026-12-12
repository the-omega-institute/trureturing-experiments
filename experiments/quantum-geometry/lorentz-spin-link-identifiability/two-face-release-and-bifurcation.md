# A finite Lorentz cycle action with two released faces

The action below has a unique, nondegenerate physical global minimizer with every active face nonflat. It also has a suboptimal equilibrium that exchanges local stability with a second branch at the exact coupling \(\eta_*=15625/7378\). Global uniqueness holds for all equal positive comparison weights and nonnegative coupling. The exchange is local on the line \(\lambda=25/14+\eta\).

## Compatible links and boundary data

Use the rest frames \(S_0=I\), \(S_1=\operatorname{diag}(2,1/2)\), \(S_2=\frac14\left(\begin{smallmatrix}5&3\\3&5\end{smallmatrix}\right)\), \(S_3=\operatorname{diag}(1/2,2)\) from the accepted #3406 experiment, and put \(S_4=S_5=I\). On each edge use one compatible link \(g_{ab}=S_bk_{ab}S_a^{-1}\) with \(k_{ab}\in SU(2)\) and the inverse on the reverse edge. It sends \(S_a^2\) to \(S_b^2\) by congruence. On the trace-one densities \(S_a^2/\operatorname{tr}S_a^2\), the scalar factors \(\operatorname{tr}S_b^2/\operatorname{tr}S_a^2\) telescope. The ordered spin holonomy of a loop based at \(0\) is \(S_0K_fS_0^{-1}\).

Let \(p_0=(0,1)\) and \(p_i=(0,i+1,1)\) for \(1\le i\le4\). Fix the first edges of the four two-edge paths at rest rotation \(I\). On their terminal edges fix \(p_3,p_4\) at \(K,K^{-1}\), where \(J^2=-I\) and \(K=(3I+4J)/5\). The three free rotations \(u,v,w\) are the path products on \(p_0,p_1,p_2\), respectively. They vary independently in all three physical \(SO(3)\) factors. The face \(f_{ij}\) follows \(p_i\) and reverses \(p_j\). The action is
\[
 E_{\lambda,\eta}=V(f_{01})+V(f_{02})+\eta V(f_{12})
             +\lambda\bigl(V(f_{13})+V(f_{24})\bigr),
 \qquad \lambda>0,\quad\eta\ge0 .
\]
Here \(V(f)=1-(\operatorname{tr}K_f/2)^2=(4-\operatorname{tr}\Lambda_f)/4\). A term of weight zero is omitted. The comparison paths are finite penalties acting through fixed distinct transports. The original pinned experiment fixes \(p_1,p_2\) at \(K,K^{-1}\) and uses \(f_{01},f_{02}\) with unit weights. Its unique physical minimizer is \([J]\) with energy \(18/25\). [Accepted #3406 source](https://github.com/the-omega-institute/trureturing-experiments/blob/a9ac9e735c3adc34d289a1d1b93172aa9601854e/experiments/quantum-geometry/lorentz-spin-link-identifiability/cycle-dynamics.md)

## The unique global minimizer

Use unit quaternion lifts, with \([q]\) denoting the physical rotation. The projective distance is \(d([q],[r])=\arccos|q\cdot r|\) in \([0,\pi/2]\). Since \(K_{f_{ij}}=q_j^{-1}q_i\), the face cost is \(\sin^2 d([q_i],[q_j])\). Write \(A=[K]\), \(B=[K^{-1}]\) and \(\delta=d(A,B)=\arccos(7/25)\), so \(\sin\delta=24/25\). The lifts \(K,-K^{-1}\) have positive inner product. They determine the unique short projective geodesic from \(A\) to \(B\), with midpoint \([J]\).

For fixed \(v,w\) at separation \(d\), minimizing over \(u\) amounts to choosing the largest eigenline of \(vv^\mathsf{T}+ww^\mathsf{T}\). The largest eigenvalue is \(1+\cos d\), so the least combined original-face cost is \(1-\cos d\). For \(d<\pi/2\) the largest eigenline is simple and is the projective midpoint, including \(d=0\). If \(d>\delta\), this cost strictly exceeds its value at \(v=A,w=B\), the coupling cost is no smaller, and the comparison costs are nonnegative.

For \(d\le\delta\), let \(x=d(A,[v])\), \(y=d([w],B)\) and \(D=\delta-d\). The triangle inequality gives \(x+y\ge D\). Strict monotonicity of \(\sin^2\) on \([0,\pi/2]\) allows a minimum only at \(x+y=D\), because that sum can be attained on the anchor arc. At this fixed sum,
\[
 \sin^2 x+\sin^2 y=1-\cos D\cos(x-y)\ge1-\cos D,
\]
with equality only when \(x=y=D/2\). Equality in \(x+d+y=\delta\) puts the ordered \([v],[w]\) on the unique short anchor geodesic. They realize the bound, including at the two endpoints of the interval for \(d\).

Thus the exact reduced energy is
\[
 \Phi(d)=1-\cos d+\eta\sin^2d+\lambda(1-\cos(\delta-d)),
 \qquad 0\le d\le\delta .
\]
The ratio
\[
 R(d)=\frac{\sin d+\eta\sin(2d)}{\sin(\delta-d)}
     =\frac{\tan d+2\eta\sin d}{\sin\delta-\cos\delta\,\tan d}
\]
has strictly positive derivative on \(0<d<\delta\) and increases from zero to infinity. Since \(\Phi'(d)=\sin(\delta-d)(R(d)-\lambda)\), there is a unique \(d_*\in(0,\delta)\) with \(\Phi''(d_*)>0\). The unique physical global minimizer has \(u=[J]\) and \(v,w\) ordered on the short anchor arc, each at distance \(d_*/2\) from \(u\). The original face angles are \(d_*\), the comparison angles are \(\delta-d_*\), and the coupling angle is \(2d_*\) when \(\eta>0\). In particular every active face has angle in \((0,\pi)\).

The stationarity equation and some exact consequences are
\[
 \tan d_*=\frac{24\lambda}{25+50\eta\cos d_*+7\lambda},\qquad
 \frac{24\lambda}{25+50\eta+7\lambda}\le\tan d_*
 \le\frac{24\lambda}{25+14\eta+7\lambda}.
\]
For \(\lambda\ge1+2\eta\) each original face costs at least \(1/10\). For fixed \(\eta\) the hard-pin limit has \(0<\delta-d_*\le(1+2\eta)/(\lambda\cos\delta)\). At \(\eta=0\), minimizing the two cosine terms yields \(E_{\min}=1+\lambda-\sqrt{1+14\lambda/25+\lambda^2}\), with limit \(18/25\). At \((\lambda,\eta)=(13/5,1)\) one has \(d_*=\delta/2\) and \(E_{\min}=27/25\).

## What forces nonflatness

If both comparison terms are removed, the free triple can be any common physical rotation and the minimum is zero. If either comparison term is removed, the remaining anchor fixes this common rotation uniquely, again at zero energy. If the two comparison transports coincide physically, the common anchor attains zero energy even with both weights positive. These statements use the connected graph of original comparisons and hold for all \(\eta\ge0\). If either comparison path product is freed, all free products may be set equal to the remaining anchor and every active face can be flat. If both comparison path products are freed, all five products may coincide at any rotation. With both distinct anchors and both weights positive, a zero-energy configuration would require the original comparisons to equate \(u,v,w\) and the new comparisons to equate them with both anchors, which is impossible. This obstruction to a flat global minimizer does not depend on equality of the positive comparison weights. The explicit minimizer, simplicity proof and branch computation below use the indicated symmetric weights and pins.

For the fixed secondary branch considered below, either comparison path product has nonzero individual first variation if made free. Its comparison-loop cost has angular derivative of magnitude \(336/625\) before multiplying by \(\lambda\). That path appears in only one active face. The fixed secondary branch therefore loses stationarity when either comparison path product is released. The all-free stationary saddle of #3406, with weights \((14,14,25)\) on the original three paths, is a different finite problem and coexists there with flat global minima.

On this fixed spin-link graph with its two short-arc pins, assign weights \(a,b,\eta,l,r\) to \(f_{01},f_{02},f_{12},f_{13},f_{24}\), with \(a,b,l,r>0\) and \(0\le\eta<\infty\). The physical global minimizer is unique, its Hessian is positive definite, and every positive-weight face has rotation angle in \((0,\pi)\). For weights \((1,1,425/336,625/429,1)\), the minimum is \(10603/15600\) and every unweighted face cost is at least \(1/50\). [Proof](unequal-positive-dual.md) · [Exact replay](replay-unequal-positive-dual.py) · [Recorded output](unequal-positive-dual.replay.json)

## Full Hessian and simplicity

Let \(q(t)=\cos t\,I+\sin t\,J\). For \(u=I,v=q(t),w=q(-t)\) and anchor lifts \(q(\theta),q(-\theta)\), put
\[
 c=\cos t,\quad \alpha=\cos(2t),\quad m=\cos(\theta-t),\quad
 \beta=\lambda\cos(2(\theta-t)),\quad \gamma=\eta\cos(4t),\quad
 N=c^2+\lambda m^2+\eta\alpha^2 .
\]
In unit-lift sphere tangents ordered as the axial direction and the two transverse directions, the Hessian at stationarity is \(2\operatorname{diag}(H_a,H_b,H_b)\), with
\[
 H_a=\begin{pmatrix}
 2\alpha&-\alpha&-\alpha\\
 -\alpha&\alpha+\beta+\gamma&-\gamma\\
 -\alpha&-\gamma&\alpha+\beta+\gamma
 \end{pmatrix},\qquad
 H_b=\begin{pmatrix}
 2c^2&-c&-c\\
 -c&N&-\eta\alpha\\
 -c&-\eta\alpha&N
 \end{pmatrix}.
\]
For the axial block each face differentiates \(\sin^2\) of its angular difference. For a single transverse unit direction, an overlap \(D_0=q_i\cdot q_j\) contributes the second-order term \(D_0^2(\xi_i^2+\xi_j^2)-2D_0\xi_i\xi_j\), times its weight. Pinned endpoints have zero variation. Orthogonality gives zero mixed terms. Evaluating the two block forms at \((a,y+z,y-z)\) gives
\[
 \begin{aligned}
 H_a&:\quad 2\alpha(a-y)^2+2\beta y^2+2(\alpha+\beta+2\gamma)z^2,\\
 H_b&:\quad 2c^2(a-y/c)^2+2(N-\eta\alpha-1)y^2+2(N+\eta\alpha)z^2 .
 \end{aligned}
\]

For the global minimizer, choose lift coordinates centered at the short anchor midpoint and choose the angular direction toward the first anchor. The common orthogonal coordinate change and choices of lift signs preserve every squared overlap. In these coordinates \(\theta=\delta/2\) and \(t=d_*/2\). Then \(\alpha,\beta,c,N+\eta\alpha>0\). The odd axial coefficient \(\alpha+\beta+2\gamma\) equals \(\Phi''(d_*)>0\). Also the scalar stationarity equation gives
\[
 N-\eta\alpha-1
 =\lambda m^2-(1-\alpha)(1/2+\eta\alpha)
 =\lambda m\,\frac{\cos(\delta/2)}{\cos(d_*/2)}>0 .
\]
The full Hessian is positive definite. In particular the minimizer is simple, both as a physical point and as a root of the stationary equations.

## Uncoupled secondary minimum

At \(\eta=0\), minimizing conditionally over \(v,w\) uses the largest eigenlines of \(uu^\mathsf{T}+\lambda AA^\mathsf{T}\) and \(uu^\mathsf{T}+\lambda BB^\mathsf{T}\), where \(A,B\) now denote unit lifts. A local minimum must use largest eigenlines, since any lower eigenline permits a variation that decreases energy. For \(\lambda\ne1\) their gaps are at least \(|1-\lambda|\), so the lines vary continuously with \(u\). Local minima then correspond to local maxima of the sum of the two largest eigenvalues. Each largest eigenvalue increases strictly with its squared anchor overlap. Off the \(I,J\) plane one can increase these overlaps by increasing the projection onto that plane, or by moving toward an anchor if the projection is zero.

For a lift of \(u\) in the plane write \(z=j^2-s^2\), where \(s,j\) are its \(I,J\) coordinates, and put \(c_0=7/25,\ B_0=1+\lambda^2\). The two eigenvalue discriminants are \(B_0+2\lambda c_0z\pm2\lambda\sin\delta\sqrt{1-z^2}\). Half the square of the sum of their square roots is
\[
 H(z)=B_0+2\lambda c_0z+
 \sqrt{B_0^2-4\lambda^2(1-c_0^2)+4\lambda B_0c_0z+4\lambda^2z^2}.
\]
It has the same local maxima as the largest-eigenvalue sum. The square-root term is strictly convex for \(\lambda\ne1\), since the quadratic under the root has coefficients \(a_2,a_1,a_0\) with \(4a_2a_0-a_1^2=16\lambda^2(1-c_0^2)(1-\lambda^2)^2>0\). Thus only the endpoints can maximize locally. The endpoint \(z=1\) is the global solution. At \(z=-1\), representing \([I]\), one has
\[
 H'(-1)=\frac{4\lambda(\lambda-c_0)(c_0\lambda-1)}{B_0-2\lambda c_0}.
\]
Strict local maximality there requires and follows from \(H'(-1)<0\), since at equality strict convexity forces an immediate increase. For \(\lambda=1\), the conditionally minimized energy is \(2-2\max\{(3/5)|s|,(4/5)|j|\}\). Each function inside this maximum can attain a local maximum only at its own coordinate axis. A local maximum of the maximum of the two terms requires a local maximum of every term that attains it there. Both conditional eigenlines are simple at the two axes, while a degenerate largest eigenline gives a constant-energy direction and precludes strict minimality. Consequently a second strict local minimum exists exactly for \(7/25<\lambda<25/7\). At \(\lambda=1\) its energy is \(4/5\), and the global minimum has energy \(2/5\). This threshold is for \(\eta=0\).

## Exact crossing of secondary equilibria

Now use the original axes with \(\cos\theta=3/5,\sin\theta=4/5\). The energy on the axial curve \((I,q(t),q(-t))\) is
\[
 L(t)=1-\cos(2t)+\eta\sin^2(2t)+\lambda(1-\cos(2(\theta-t))) .
\]
All transverse derivatives vanish on the curve. The axial derivative at \(u\) cancels, and the other two axial derivatives are opposite. Thus \(L'(t)=0\) implies full stationarity there.

Set \(\cos t_0=4/5,\ \sin t_0=3/5,\ M=25/14,\ e=527/625,\ b=336/625\). The identities \(\sin(2t_0)=24/25\), \(\cos(2t_0)=7/25\), \(\sin(4t_0)=\sin(2(\theta-t_0))=b\) and \(-\cos(4t_0)=\cos(2(\theta-t_0))=e\) show that \(t=t_0\) is stationary on \(\lambda=M+\eta\). On that fixed branch,
\[
 N-\eta\alpha-1=\frac97\left(1+\frac{14\eta}{25}\right),\qquad
 \alpha+\beta+2\gamma=M-e\eta .
\]
The eight directions orthogonal to the odd axial eigenvector \((0,1,-1)\) are positive definite for every \(\eta\ge0\). Its eigenvalue is \(2(M-e\eta)\). The fixed equilibrium is a strict local minimum below \(\eta_*=M/e=15625/7378\) and an index-one saddle above it. At equality \(\lambda_*=14400/3689\), the Hessian has inertia \((8,1,0)\) in positive, zero, negative order, and \(L'''(t_0)=-14400/527\). The cubic gives energy increments of both signs arbitrarily close to the stationary point.

Write \(x=t-t_0\), \(C=\cos(2x)\) and \(S=\sin(2x)\). On the line the exact reduced equation is
\[
 L'(t_0+x)=2S(M-\eta D(x)),\qquad
 D(x)=e(2C-1)+b\,S\frac{2C+1}{1+C}.
\]
Indeed \(L'/2=MS-\eta eS(2C-1)+\eta b(2C^2-1-C)\), and \(2C^2-1-C=-S^2(2C+1)/(1+C)\). Since \(D(0)=e\) and \(D'(0)=3b\), the branch \(\eta=M/D(x)\) has slope \(-1125000/277729\) at the crossing. On the shifted branch with \(x\ne0\) one has \(L''=-2\eta S D'(x)\). Its sign gives a strict local minimum above the crossing and an index-one saddle below it. The complementary Hessian stays positive by continuity.

To count all nearby equilibria, use product exponential coordinates centered at the crossing, with one coordinate \(x\) along the axial odd mode and eight complementary coordinates. Along the axial curve the chart preserves axial and transverse directions, and the complementary partial derivatives vanish for every \(x\) and either symmetric weight independently. At the critical point the derivative of these eight equations in the complementary coordinates is invertible. The implicit function theorem gives their locally unique solution, which is the axial curve. The factorization therefore gives exactly two nearby physical equilibria at each sufficiently close parameter off the crossing on the line, and one at the crossing. Each off-crossing equilibrium is simple. The crossing has a one-dimensional kernel and a nonzero cubic.

The five face costs on the fixed branch are \(9/25,9/25,576/625,49/625,49/625\) in the indicated face order. The trial \((J,K,K^{-1})\) lowers its energy by \(98\lambda/625\). These strict gaps and the nonflat costs persist on the shifted branch near the crossing. At \((\lambda,\eta)=(53/14,2)\) the fixed minimum has energy \(1973/625\), and its smallest Hessian eigenvalue in the unit-lift metric is \(869/4375\). For this last assertion the odd eigenvalue has that value, and subtracting it from the even axial and both transverse blocks leaves positive definite forms on the complement, as checked by exact positive pivots in the replay. Hessian continuity and Taylor's formula give a local quadratic energy lower bound with coefficient \(869/17500\) in exponential coordinates. Positive definiteness also gives a unique nearby smooth strict minimum under sufficiently small independent perturbations of the positive face weights and pinned path rotations. Its strict gap to the trial and its nonflat faces persist.

## The two-weight fold

Let \(\mu=\eta-\eta_*\), \(\nu=\lambda-\eta-M\) and \(F=L'(t_0+x)\). At the crossing \(F=F_x=F_\mu=0\) and
\[
 F_\nu=-672/625,\quad F_{x\mu}=-2108/625,\quad
 F_{xx}=-14400/527,\quad F_{x\nu}=2108/625.
\]
The Jacobian determinant of \((F,F_x)\) in \((x,\nu)\) is \(-387072/13175\). Hence the degeneracy near the crossing is a smooth fold. Differentiating \(F=F_x=0\) gives \(\nu'(0)=0,\ x'(0)=-F_{x\mu}/F_{xx}\) and
\[
 \nu_{\rm fold}(\mu)=\frac{F_{x\mu}^2}{2F_{xx}F_\nu}\mu^2+O(\mu^3)
                   =\frac{146363183}{756000000}\mu^2+O(\mu^3).
\]
The line \(\nu=0\) is tangent to the fold and carries the stability exchange. At \(\mu=0\), two nearby equilibria occur for sufficiently small negative \(\nu\) and zero for sufficiently small positive \(\nu\), because the reduced \(F\) is locally strictly concave in \(x\) and its local maximum decreases with \(\nu\). For a smooth enlargement allowing independent weights and pins, eliminating the eight complement equations still gives a scalar equation. The same nonzero \(\nu\) derivative yields a locally codimension-one fold in that family.

All stability statements concern the auxiliary negative-gradient flow on the specified finite graph. The nondegenerate strict minima are locally asymptotically stable, and the index-one saddles have one unstable direction. The finite calculation supplies no spacetime transport or curvature correspondence, covariant action, or matter coupling.

## Exact replay

Run the following command from this directory with Python 3.10 or later.

    python3 -IBS replay-two-face-release.py

The script verifies the exact sibling cycle replay, computes directional derivatives through third order using the ordered spin products, and reconstructs the Hessian by polarization. The rational samples check both local branches, a finite-release global minimum, and the boundary variations. [Recorded output](two-face-release.replay.json)
