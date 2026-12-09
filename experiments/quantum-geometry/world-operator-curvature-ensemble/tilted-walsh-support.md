# Exact variance bound for symmetric tilted detector directions

Use a single marker record at eight uniform paths and real marker overlap \(1/2\). Let \(A,B\) be the two Walsh signs and \(C\) the covariance of their posterior means. Fix \(0\le c\le1\). The two unit detector directions
\[
k,\ell=\sqrt{(1+c)/2}\,(1,1)/\sqrt2
       \ \pm\sqrt{(1-c)/2}\,(1,-1)/\sqrt2
\]
have dot product \(c\). The sum of their explained variances is the score with weights \(\lambda=1+c,\ \mu=1-c\) on the sum and difference contrasts. A sign reversal gives the corresponding family about the difference direction. [Shared record and calibrated gain model](shared-detector-mixing.md)

Define the real functions
\[
P(t)=\frac{(3+t)^2}{4(5+t^2)},\qquad
Q(t)=\frac{(3t+1)^2}{4(1+5t^2)}.
\]
For \(0<c<1\), there is a unique \(t\in(1,5/3)\) with
\(\lambda P'(t)+\mu Q'(t)=0\). At \(c=0\) use \(t=1\), and at \(c=1\) use \(t=5/3\). Over all common finite marker POVMs the exact maximum is
\[
H(c)=\frac12+\frac{\lambda P(t)+\mu Q(t)}2.
\]
The minimum sum of deficits from the separate reference \(3/5\) in each direction is \(6/5-H(c)\).

## Reduction to a two-dimensional allocation

Use the two invariant Walsh blocks of the [trace bound](pinching-stress-variance.md). Refinement into blocks and rank-one outcomes increases the sum of squared conditional means by weighted convexity. In the block without the constant mode, the two sign permutations commute and a joint eigenbasis attains the full weighted second moment \((\lambda+\mu)/4\), so its contribution is \(1/2\) for the detector pair above.

In the constant-containing block, use the two even coordinates \((r,s)=(u+v,u-v)/\sqrt2\) and the two odd coordinates \((Y,Z)=(y+z,y-z)/\sqrt2\), where the original order is \(1,A,B,AB\). The two posterior means of the normalized sum and difference are \(2\sqrt2\operatorname{Re}(\bar rY)\) and \(2\sqrt2\operatorname{Re}(\bar sZ)\). Put \(b=1/16\). The unnormalized ensemble mean has even matrix \(bW\), with
\[
W=\begin{pmatrix}5&4\\4&5\end{pmatrix},
\]
and odd matrix \(bI\), with zero even–odd block.

The relevant matrices are real symmetric. Splitting each complex vector into its real and imaginary parts, normalizing each nonzero part and assigning it its squared-norm fraction of the weight, preserves the real mean density. It weakly increases the score by convexity. Given a real unit vector, first randomize the signs of the odd coordinates independently. This removes their cross moments and preserves both squared means. For \(S=Y^2+Z^2>0\), split the weight in the proportions \(Y^2/S\) and \(Z^2/S\) between vectors with odd coordinates \((\pm\sqrt S,0)\) and \((0,\pm\sqrt S)\). Keep the even coordinates fixed. This preserves the averaged even matrix, both odd masses and the weighted score. Assign vectors with \(S=0\) to either class.

The two classes therefore have even matrices \(bX,b(W-X)\), with \(0\preceq X\preceq W\). Their single odd mode has mass \(b\) in each case. For a class with scaled even matrix \(X\), the best contribution from its sign contrast is
\[
8b\bigl(1-e_1^T(I+X)^{-1}e_1\bigr)
\]
for the sum class, and the same expression with \(W-X,e_2\) for the difference class. To see this, diagonalize the even matrix with eigenvalues \(b x_i\). The numerator operator connects its \(i\)-th eigenvector to the odd mode with entry \(\sqrt{2}\,b\sqrt{x_i}\,(e_1)_i\). The Bayesian spectral-measurement remainder gives the maximum \(8b\sum_i x_i|(e_1)_i|^2/(1+x_i)\). Zero even eigenvalues give zero terms. The ensemble interpretation follows by taking effects \(p\rho^{-1/2}xx^*\rho^{-1/2}\) on the supported subspace for any ensemble of \(\rho\). [Bayesian squared-error spectral measurement](https://doi.org/10.1088/1367-2630/16/11/113002)

## Exact upper bound and attaining measurement

Set
\[
x=\frac{(3+t,3-t)^T}{\sqrt{2(1+t^2)}},\qquad
y=\frac{(3t-1,3t+1)^T}{\sqrt{2(1+t^2)}}.
\]
Then \(xx^T+yy^T=W\). The proposed allocation is \(X_*=xx^T\). It gives \(e_1^TX_*(I+X_*)^{-1}e_1=P(t)\) and \(e_2^T(W-X_*)(I+W-X_*)^{-1}e_2=Q(t)\).

Write \(a_*=(I+xx^T)^{-1}e_1,\ b_*=(I+yy^T)^{-1}e_2\). Completing a square yields \(e^TM^{-1}e\ge2e^Ta-a^TMa\) for every positive definite \(M\), with equality at \(a=M^{-1}e\). It suffices to maximize the supporting expression
\[
\lambda a_*^TXa_*+\mu b_*^T(W-X)b_*
\]
over the allocation. In the basis with columns \(x,y\), write \(X=[x\ y]\begin{pmatrix}A&B\\B&D\end{pmatrix}[x\ y]^T\). Feasibility implies \(A\le1,\ D\ge0\). The coordinate pairs for \(a_*, b_*\) in this expression are proportional to \((p,-q),(-r,s)\), respectively, with
\[
p=3+t,\qquad q=2(5-3t),\qquad r=2(5t-3),\qquad s=1+3t.
\]
The scale factors are \(1/(\sqrt{2(1+t^2)}(1+\|x\|^2))\) and \(1/(\sqrt{2(1+t^2)}(1+\|y\|^2))\). Absorb the squares of these factors into nonnegative weights \(L,M\), respectively. Substitution of \(P'\) and \(Q'\) shows that stationarity is exactly \(Lpq=Mrs\). In particular the off-diagonal coefficient \(B\) drops out. The supporting expression at \(A=1,D=0\) exceeds its value at any feasible allocation by
\[
(ps-qr)\left((1-A)\frac{Lp}{s}+D\frac{Ms}{p}\right),
\qquad ps-qr=63(t-1)^2.
\]
This proves global optimality. Both coefficients of the deficits \(1-A,D\) are strictly positive for \(0<c<1\), so any optimal feasible matrix has \(A=1,D=0\). Positive semidefiniteness then forces \(B=0\). By the derivative signs at \(1\) and \(5/3\), a stationary point exists in the interval. If two such parameters were optimal they would give the same rank-one even matrix \(xx^T\). The ratio of its positive coordinates \((3+t)/(3-t)\) is strictly increasing, so the stationary parameter is unique. The endpoint choices satisfy the same supporting inequality.

The allocation is attained by four unnormalized posterior vectors \(\sqrt{b/2}\,(x\pm e_Y)\) and \(\sqrt{b/2}\,(y\pm e_Z)\), where \(e_Y,e_Z\) are the odd unit vectors. Their outer products sum to the required block density. Under the inverse marker square root they give a complete orthonormal measurement basis for this block because \(W^{-1/2}[x\ y]\) is orthogonal. In each class the posterior sign mean has one constant squared value, giving exactly \(8bP(t)\) and \(8bQ(t)\), respectively. Use the joint sign basis on the complementary block.

## Small angles and detector calibration

The endpoints are \(H(0)=7/6\) and \(H(1)=6/5\). Near \(c=1\), the stationary parameter is \(5/3+O(1-c)\) by \(P'(5/3)=0\) and \(P''(5/3)\ne0\). Since \(P(5/3)=7/10\) and \(Q(5/3)=81/134\),
\[
6/5-H(c)=\frac{16}{335}(1-c)+O((1-c)^2).
\]
For a small included angle \(\theta\) this gives \(8\theta^2/335+O(\theta^4)\). On this same symmetric family, \(H\) is Lipschitz with constant \(16/335\) as a function of \(c\). For a fixed \(t\), the value is affine in \(c\) with slope \((P(t)-Q(t))/2\). Since P increases and Q decreases on the interval, these slopes range from zero to \(16/335\). The optimum is the supremum of the affine values over that interval.

The curvature test uses normalized gain rows in this symmetric family, the same record for both conserved source profiles, and independently calibrated linear retarded propagation. If the summed between-record variance and \(c\) have absolute uncertainties at most \(\varepsilon_V\) and \(\varepsilon_c\), respectively, a measured sum above \(H(\widehat c)+\varepsilon_V+(16/335)\varepsilon_c\) rejects the model under those calibrations. The angle tolerance assumes the calibrated family about a fixed Walsh bisector. Errors in the bisector orientation call for a bound on the full gain matrix. [Source and response calibration](../compact-ward-density/README.md)

Run `python3 ch39-tilted-walsh-support.py` from this directory. The replay evaluates exact rational tilts and coefficients, constructs the eight measurement outcomes directly, verifies completeness and computes the joint probabilities in a real quadratic field. It also checks an independent positive-semidefinite certificate and complex seeds.
