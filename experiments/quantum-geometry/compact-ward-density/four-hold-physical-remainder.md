# Physical four-hold error beyond the relaxed fit

At fixed equally spaced late holds, the physical finite-spectrum error exceeds the exact relaxed error by order \(\alpha^{5/3}\) as the dimensionless amplitude rate \(\alpha\) tends to zero. Three frequencies suffice for the upper bound. The matching lower bound uses the fact that the probability spectrum consists of differences of two independent draws from a single frequency distribution. [Sharp late four-hold fit](sharp-four-hold.md)

## Model and result

Use phase time \(y=2B\tau\) and fixed holds \(y_j=u+jd\), \(0\le j\le3\), with \(u\ge\pi/2\), \(d>0\) and \(u+3d\le\pi\). Let \(D(y)=1-\cos y\). In the normalized frequency coordinate \(X=(v+1)/2\in[0,1]\), the physical loss is
\[
L(y)=\mathbb E D(|X-X'|y),
\]
where \(X'\) is independent with the same finite distribution as \(X\). The observed closed mean is \(Q_C=b_C+v_C L\), with \(v_C\ge0\), \(b_C\ge0\), \(b_C+v_C\le1\). The fixed reference model is \(Q_M(y)=b_M+v_M[1-P_u e^{-\alpha(y-u)}]\), with legal readout and \(v_M P_u>0\).

Write \(T=T_*\) and \(S=S_*\) for the sharp contrast and its coefficient absolute sum in the preceding experiment. The relaxed minimax error at sufficiently small positive \(\alpha\) is \(e_{\rm rel}=TQ_M/S\), attained by
\[
Q_{\rm rel}(y)=b_\alpha+A_\alpha y^2+B_\alpha D(y),\qquad
A_\alpha=a_1\alpha+O(\alpha^2),\qquad B_\alpha=b_1\alpha+O(\alpha^2)
\]
with \(a_1,b_1>0\). The residual \(Q_{\rm rel}-Q_M\) at the four holds is \(e_{\rm rel}(1,-1,1,-1)\). Both the positive coefficients and the alternating fit follow from the linear fit and the finite-rate formulas of the preceding experiment. Suppose the limiting offset \(b_M+v_M(1-P_u)\) is strictly inside the allowed closed offset interval for some fixed \(v_C>0\). Then the minimum error in the physical class satisfies
\[
\inf_{Q_C}\max_j |Q_C(y_j)-Q_M(y_j)|
=e_{\rm rel}+\Theta(\alpha^{5/3}).
\]
The constants in the positive upper and lower bounds may depend on the fixed window and reference readout. The lower bound is uniform in all allowed closed gains, including gains tending to zero with \(\alpha\).

## Three-frequency upper bound

Set \(\beta=\alpha^{1/3}\) and use normalized coordinates \(0,\beta,1\) with masses \(1-p-q,q,p\), respectively. Choose the smaller roots satisfying
\[
2v_Cp(1-p)=B_\alpha,\qquad
v_C(1-p-q)q=A_\alpha/\beta^2.
\]
They exist and are positive for sufficiently small \(\alpha>0\), since \(p=O(\alpha)\) and \(q=O(\alpha^{1/3})\) at fixed positive \(v_C\). The offset \(b_C=b_\alpha\) remains legal by the strict offset margin. Combining the two pairs involving the far frequency with the prescribed total far mass gives the exact difference
\[
Q_C(y)-Q_{\rm rel}(y)
=A_\alpha\!\left[\frac{2D(\beta y)}{\beta^2}-y^2\right]
+2v_Cpq\,[D((1-\beta)y)-D(y)].
\]
The first term is \(O(\alpha\beta^2)\) by the cosine expansion. The second is \(O(\alpha^2/\beta)\) because the last bracket is \(O(\beta)\) on the fixed window. Balancing these gives the claimed \(O(\alpha^{5/3})\) excess. In the explicit construction, the correction divided by \(\alpha^{5/3}\) tends at each hold to
\[
-\frac{a_1y^4}{12}-\frac{a_1b_1}{v_C}y\sin y .
\]
This determines the leading excess of the constructed spectrum by taking the larger absolute correction at \(y_1,y_3\), whose relaxed residuals are negative.

## Quantitative contrast penalty throughout the band

The sharp contrast annihilates the quadratic endpoint direction and \(D(y)\). To lower bound its penalty in the interior, write \(a_0=u+d/2\), \(r=d/a_0\), \(J_\beta=\sin(\beta(a_0+d))/\sin(\beta a_0)\), and \(p_\beta=2\sin(\beta d/2)\sin(\beta a_0)\). For \(0<\beta\le1\) define
\[
H(\beta)=\frac{(1+r)/J_\beta-1}{D(\beta d)}.
\]
The sharp contrast formula is
\[
-T[D(\beta\,\cdot)]
=2p_\beta J_\beta D(\beta d)\,[1-H(\beta)/H(1)].
\]
The Wronskian proof of the endpoint comparison shows that the numerator of \(H(\beta)\) divided by \(\beta^2\) is nonnegative and nondecreasing. Therefore
\[
1-H(\beta)/H(1)
\ge 1-\frac{D(d)}{D(\beta d)/\beta^2}.
\]
The function \(D(\beta d)/\beta^2\) extends continuously to zero and strictly decreases on \((0,1]\), with strictly negative derivative at one. This follows from the strict decrease of \(\sin z/z\) for \(z\in(0,\pi/2)\). The right side of the last bound is at least a positive constant times \(1-\beta\), by its limit after division by \(1-\beta\) at one and compactness. Also \(p_\beta\) and \(D(\beta d)\) are bounded below by positive multiples of \(\beta^2\) on \((0,1]\), and \(J_\beta\) has a continuous positive extension to the endpoints. Hence a constant \(c_*>0\) depending only on the window satisfies
\[
-T[D(\beta\,\cdot)]\ge c_*\beta^4(1-\beta),\qquad 0\le\beta\le1.
\]

## Lower bound for physical difference spectra

For a candidate \(Q_C\), let \(E=\max_j |Q_C(y_j)-Q_M(y_j)|\) and \(\delta=E-e_{\rm rel}\ge0\). Let \(a_j\) be the four coefficients of \(T\). Each oriented residual \(\operatorname{sgn}(a_j)(Q_M-Q_C)(y_j)\) is at most \(E\). Their weighted sum with weights \(|a_j|\) is at least \(Se_{\rm rel}\). Thus each oriented residual differs from \(e_{\rm rel}\) by \(O(\delta)\), with a constant fixed by the coefficients. Consequently \(Q_C\) agrees with the entire relaxed vector up to \(O(\delta)\). The total contrast penalty satisfies
\[
0\le -TQ_C\le S\delta .
\]
Use \(\beta=|X-X'|\) below. The penalty estimate bounds the moment
\[
M=\mathbb E[\beta^4(1-\beta)]\le S\delta/(c_*v_C)
\]
when \(v_C>0\). At zero gain the closed contrast vanishes but the observed mean is constant. The first-to-last reference increase is a fixed positive multiple of \(\alpha\) to leading order, and \(Q_{\rm rel}\) has an increase of the same order with positive leading coefficient. Agreement with \(Q_{\rm rel}\) to \(O(\delta)\) then forces \(\delta\ge c\alpha\).

It suffices for the positive-gain case to rule out any sequence \(\alpha\to0\) with \(\delta=o(\alpha^{5/3})\). Along such a sequence set \(\lambda=(A_\alpha+B_\alpha)/v_C\), so \(\delta/v_C=o(\lambda)\) and \(M=o(\lambda)\). The first-to-last closed increment is \(O(\alpha)\), since the relaxed fit and target have \(O(\alpha)\) increments. For every \(\beta>0\), the difference \(D(\beta y_3)-D(\beta y_0)\) is at least a window-dependent positive constant times \(\beta^2\). Its ratio to \(\beta^2\) has a positive continuous extension at zero. Thus \(\mathbb E\beta^2=O(\lambda)\).

We next extract both endpoint contributions from the first and third increments. For \(0<\beta\le\gamma\) the vector of the two increments of \(D(\beta y)\) is \(\beta^2\) times the corresponding vector of \(y^2/2\), with relative error \(O(\gamma^2)\) in each coordinate. For \(1-\gamma\le\beta\le1\) it is the band-edge vector up to \(O(\gamma)\). The intermediate mass is \(O_\gamma(M)=o(\lambda)\) from the penalty. The first and third increments of \(y^2\) and \(D(y)\) are linearly independent because their third-to-first ratios are respectively greater and less than one. Divide the relaxed fit by \(v_C\), apply the inverse of this two-vector system, and use \(\mathbb E\beta^2=O(\lambda)\). For all sufficiently small fixed \(\gamma>0\), this gives
\[
\mathbb E[\beta^2\,;\ \beta\le\gamma]\ge c_1\lambda,\qquad
\Pr(\beta\ge1-\gamma)\ge c_2\lambda.
\]
Indeed the two recovered coefficients differ from \(A_\alpha/v_C\) and \(B_\alpha/v_C\) by \(O(\gamma\lambda)+o(\lambda)\), up to the factor of two in the quadratic vector. Both fitted coefficients are bounded below by fixed positive multiples of \(\lambda\). The constants \(c_1,c_2\) can be chosen independently of \(\gamma\) once \(\gamma\) is sufficiently small. In particular \(\lambda\) is bounded above.

Reflect \(X\mapsto1-X\) if needed so that its mean is at most \(1/2\). Since \({\rm Var}(X)=\mathbb E\beta^2/2=O(\lambda)\), the mass on \([1-2\gamma,1]\) is \(O(\lambda)\) by Chebyshev's inequality, with a uniform constant for \(\gamma\le1/8\). Pairs at distance at least \(1-\gamma\) must link \([0,\gamma]\) with \([1-\gamma,1]\). Their probability lower bound and independence imply that the first of these intervals has mass bounded below by a positive constant, and that \([1-2\gamma,1]\) has mass at least a positive multiple of \(\lambda\). Pairing the first interval with \((2\gamma,1-2\gamma)\) produces only distances bounded away from both endpoints. Its mass is therefore \(O_\gamma(M)=o(\lambda)\).

Define the near cluster to be \([0,2\gamma]\) and the far cluster \([1-2\gamma,1]\). The low-frequency second moment from pairs involving the middle is \(o(\lambda)\), and that from far–far pairs is \(O(\gamma^2\lambda^2)\) by their bounded width and mass. Near–far pairs have distance at least \(1-4\gamma>\gamma\). Because \(\lambda\) is bounded, choosing \(\gamma\) sufficiently small makes the far–far contribution less than half the required low-frequency moment. It follows that the second moment of all near–near pairs, denoted \(M_2\), is at least a fixed positive multiple of \(\lambda\). Denote their fourth moment by \(M_4\). They contribute at least \((1-2\gamma)M_4\) to \(M\).

Near–far pairs contribute at least a fixed multiple of \(\lambda\int_{[0,2\gamma]}x\,d\mu(x)\) to \(M\), where \(\mu\) is the law of \(X\). Indeed their distance is \(z-x\) for \(x\) near and \(z\) far, so \(1-(z-x)\ge x\), \((z-x)^4\ge(1-4\gamma)^4\), and their far mass is bounded below by a multiple of \(\lambda\). The first absolute moment of the restricted near–near distances is at most \(2\int_{[0,2\gamma]}x\,d\mu(x)\), and is at least \(M_2^{3/2}/M_4^{1/2}\) by Hölder interpolation. Thus
\[
M\ge c_3\left(M_4+\frac{\lambda^{5/2}}{\sqrt{M_4}}\right)\ge c_4\lambda^{5/3}.
\]
The second inequality follows by rescaling \(M_4\) by \(\lambda^{5/3}\). Restoring the gain gives
\[
S\delta \ \ge\ c_*v_CM
\ \ge\ c_5v_C\lambda^{5/3}
\ \ge\ c_6\alpha^{5/3},
\]
since \(A_\alpha+B_\alpha\) is of order \(\alpha\) and \(v_C\le1\). This contradicts the assumed sequence and establishes the lower bound over the whole physical class.

## Boundary of the relaxed fit and replay

The finite-rate fit has one positivity cutoff for its quadratic coefficient. Write \(p=1-e^{-\alpha d}\), \(K_2=\sin(a_0+2d)/\sin a_0\), and \(J(p)=p^2+\kappa_*p+\varepsilon_*\). The sign of \(A_\alpha\) is the sign of
\[
F(p)=(1-K_2)\,[1-2J(p)/S]-2p+p^2 .
\]
This follows by substituting the exponential first and third increments into the relaxed fit. For \(p\in[0,1]\), \(F'(p)=-2+2p-2(1-K_2)(2p+\kappa_*)/S<0\). The value at zero is positive and the value at one negative, giving a unique cutoff. At the cutoff, \(A_\alpha=0\), and the band-edge term \(B_\alpha D(y)\) alone achieves the relaxed error in the physical class if \(2B_\alpha\le v_C\) and the offset is legal. Above the cutoff the alternating quadratic-plus-edge fit has a negative quadratic coefficient. The directed contrast bound still applies.

Run **`python3 ch39-four-hold-physical-remainder.py`** from this directory. The replay uses 110-digit decimal arithmetic, verifies both mass equations and the exact correction formula, and checks the \(\alpha^{5/3}\) excess for three fixed windows and six rates per window. It also checks the positivity cutoff for \(u=1.7,d=0.45\), with an exact physical two-frequency fit at the cutoff under the chosen readout. These calculations use model probabilities. The power law for the optimum follows from the upper construction and the uniform analytic lower bound.
