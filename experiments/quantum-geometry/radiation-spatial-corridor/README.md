# Radiation pairing data for spatially unbounded probe regions

Use the exact spatially flat radiation background \(g_0=(At)^2(-dt^2+dx^2)\) for \(t>\eta_0>0\), and the same massless scalar state class and profiles \(F,G\) as in the moving-region result. Fix \(s_*>\eta_0\). Allow any nonempty open spacetime region \(\mathcal B\subset(s_*,\infty)\times\mathbb R^3\). Take smooth globally hyperbolic metric trials \(g\) equal to \(g_0\) off \(\overline{\mathcal B}\), with common temporal coordinate \(t\) and each slice Cauchy. Transport from incoming time \(i\in(\eta_0,s_*)\).

The moving-region classification continues to hold. Equal local Weyl states near every observation event at or after onset, with equal mean Wick square and point-split stress for every trial, are equivalent to \(F=0\) and
\[
 I(q)=0 \quad\text{for}\quad
 q=(s+u-|y-z|)/2<\eta_0,\qquad (s,y),(u,z)\in\mathcal B,
 \qquad I(q)=\int_q^\infty G(p)\,dp .
\]
Equality of the first and mixed second Wick variations for compact conformal directions already implies this condition. The local inversion uses two compact cone patches around each tested pair and needs no bounds on the full probe region. [Moving-region covariance inversion](https://github.com/the-omega-institute/trureturing-experiments/blob/01374450da821bd4a11a92bc62b946c6cd6bb11a/experiments/quantum-geometry/radiation-moving-support/README.md)

## A compact past corridor for each observation

Fix a trial metric \(g\) and a compact neighborhood \(K\) of an observation event. The set \(\mathcal C=J_g^-(K)\cap J_g^+(\Sigma_i)\) is compact, where \(\Sigma_i=\{t=i\}\) is the common incoming Cauchy slice. This is the usual past-compactness of the future of a Cauchy surface in a globally hyperbolic spacetime. It applies even when \(\overline{\mathcal B}\cap\{t\le T\}\) is spatially unbounded for every \(T>s_*\). [Cauchy past compactness, Sanders Theorem 3.1](https://arxiv.org/abs/1211.2469)

On the field scaled by \(a_0=At\), let \(P_g=a_0^3(-\Box_g)a_0^{-1}\), \(P_0=\partial_t^2-\Delta\), \(D=P_g-P_0\), and let \(K_g\) denote the retarded inverse of \(P_g\). The exact correction \(K_g Df\) for a free solution \(f\) has a well-defined past-compact source. Indeed \(Df\) vanishes before \(s_*\), and \(\Sigma_i\) is Cauchy. For an explicit local construction choose \(\chi\in C_c^\infty\) equal to one on an open neighborhood of \(\mathcal C\). Then \(K_g(\chi Df)\) agrees on \(\operatorname{int}K\) with the correction of the solution with the unchanged incoming data. The omitted source vanishes on its entire causal past in \(\{t\ge i\}\), and the correction vanishes in the incoming collar. In the two-slot expansion of the smooth two-point difference each cutoff can be fixed as the other slot varies. Every derivative of positive order of either cutoff is zero near the full corridor in its source variable. Retarded support makes the expansion independent of both cutoffs on \((\operatorname{int}K)^2\). [Extended retarded Green operators](https://arxiv.org/abs/1310.0738)

## Strict margin from a local speed bound

Under the profile condition, the free conformal covariance difference \(C\) vanishes with all its derivatives on \(\overline{\mathcal B}\times\overline{\mathcal B}\) by the radial angular-average formula and smoothness. If \(I\) is identically zero the entire free difference is zero. Otherwise set \(b=\sup\{q:I(q)\ne0\}\le\eta_0\). For each \(Y=(s,y)\in\overline{\mathcal B}\) and \(t\ge s\), the sphere \(|x-y|=t+s-2b\) lies where \(g=g_0\). To see this, approach \(b\) by \(q_n\) with \(I(q_n)\ne0\). The spheres for \(q_n\) are disjoint from \(\overline{\mathcal B}\), since the free covariance of their points with \(Y\) is nonzero. Take the limit pointwise and use continuity of \(g\). [Radial barrier for moving probes](https://github.com/the-omega-institute/trureturing-experiments/blob/01374450da821bd4a11a92bc62b946c6cd6bb11a/experiments/quantum-geometry/radiation-moving-support/README.md)

Take any \(Y\in\mathcal C\cap\overline{\mathcal B}\) causally prior to \(X\in K\). Every point of a causal curve from \(Y\) to \(X\) belongs to \(\mathcal C\). If the spatial projection of \(\mathcal C\) is in a Euclidean ball of radius \(R\) and \(t\le L\) there, the radial projection of any curve point \(x\) onto the limiting sphere about \(y\) lies in the ball of radius \(R+2(L-b)\). This follows from \(|y|\le R\) and \(t+s-2b\le 2(L-b)\). Hence the straight spatial segment used to bound the change in the coordinate speed lies in a fixed compact ball at each time. The rescaled ADM lapse, shift and spatial metric on \([i,L]\) times that larger ball have bounded spatial derivatives, and their spatial minimum eigenvalue stays positive. The resulting speed envelope has a finite spatial Lipschitz constant \(K_g^{\rm loc}\) there.

Writing \(q_Y(t,x)=(t+s-|x-y|)/2\), the curve obeys \(q_Y'\ge-K_g^{\rm loc}(q_Y-b)\) while \(q_Y\ge b\), since the speed envelope equals one on the sphere. This gives the uniform margin
\[
 q_Y(X)-b\ \ge\ (s_*-b)\exp[-K_g^{\rm loc}(L-s_*)]>0 .
\]
The margin depends on the fixed trial and observation neighborhood. It persists for two independent nearby observation slots by shrinking the neighborhood. It follows that the single-slot retarded corrections to \(C\) vanish there. The double correction vanishes by the support-product equality, and the free difference vanishes near the diagonal since \(G=0\) after \(\eta_0\). Therefore the propagated physical covariance difference vanishes on the square of an open neighborhood of each observation event. This gives the claimed Weyl and point-split stress conclusions.

## Exact causal sample with unbounded speeds

Take \(s_*=3\) and \(\mathcal B=(3,\infty)\times\mathbb R^3\). Choose a smooth time cutoff \(0\le c(t)\le1\), equal to zero for \(t\le3\) and one for \(t\ge4\). Define
\[
 X_1(t,x_1)=(1-c(t))x_1+c(t)\operatorname{arsinh}(x_1),
 \qquad X_2=x_2,\quad X_3=x_3.
\]
For each \(t\) the first spatial coordinate is smooth, has positive derivative, and tends to both infinities at the corresponding ends. The time-preserving map \((t,x)\mapsto(t,X)\) is a spacetime diffeomorphism. Its pullback of \(g_0\) is an admissible trial with the same Cauchy times and with unbounded coordinate speed \(\sqrt{1+x_1^2}\) along the first axis for \(t\ge4\).

Consider the past of a detector at \(t=4+\log 4\), \(x=0\). On the late part \(t\ge4\), past relation in the \(X\) coordinates implies \(|X_1|\le\log 4\), so \(1/4\le e^{X_1}\le4\). In terms of \(u=e^{X_1}\) the formula \(x_1=(u-u^{-1})/2\) gives \(|x_1|\le15/8\). This interval is attained at time \(4\) along the two axial null rays. The replay uses these exact rational coordinates, confirms that an unbounded sequence of faster null-speed samples lies outside the late corridor, and verifies that two spatial cutoffs agreeing on the corridor can differ at a remote source.

Run `python3 ch39-radiation-spatial-corridor.py`.
