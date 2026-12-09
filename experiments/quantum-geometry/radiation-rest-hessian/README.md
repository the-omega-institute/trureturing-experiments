# The fluid-rest Hessian Gram condition for an exact marked radiation trace

In the constant-volume marked ADM radiation model, write the normalized negative trace as \(t=T/\Pi_*\), the prescribed trace-free momentum covector as \(B\), the inverse-metric quadratic form as \(Q>0\), and the prescribed scalar potential as \(V\). The exact reduced equation on the fixed slice is
\[
        t^2=V+R(z),\qquad z=(B-\nabla t)^\mathsf T Q(B-\nabla t),
               \qquad R(0)=9,\quad R'(0)=6 .
\]
At any fluid-rest point, where \(B=\nabla t\), a \(C^2\) trace must satisfy a matrix Gram equation with prescribed skew part. It has a simple positive-semidefinite criterion when the skew part vanishes. Nonzero circulation imposes an additional obstruction. We exhibit smooth periodic flat ADM data with globally positive lower-trace bound but no \(C^2\) viscosity trace at the inversion-fixed point. [Full shifted trace equation](https://github.com/the-omega-institute/trureturing-experiments/pull/2409) · [Planar Hessian test](https://github.com/the-omega-institute/trureturing-experiments/pull/2398) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2418)

## Second-order compatibility at rest

All coefficients in this section are evaluated at the fixed point. Use local Cartesian coordinates, with \(DB\) the Jacobian whose rows are the covector components. If a \(C^2\) trace exists, put \(H=D^2t=H^\mathsf T\) and \(K=DB-H\). The rest condition gives \(z=0\), \(\nabla z=0\), and \(t^2=V+9\). Expansion of the exact equation around the point yields
\[
 \nabla V=2tB,\qquad
        2tH+2BB^\mathsf T=D^2V+12K^\mathsf T QK.
\]
This calculation needs two derivatives of \(t\), because \(B-\nabla t\) has zero value and linear term \(K\) at rest. The quadratic Taylor term of \(z\) is therefore determined by \(K\), independently of any third derivatives.

Use \(H=\operatorname{sym}(DB)-\operatorname{sym}K\) and complete the square:
\[
\begin{split}
 12(K+\tfrac t{12}Q^{-1})^\mathsf T Q(K+\tfrac t{12}Q^{-1})
       &=2t\operatorname{sym}DB+2BB^\mathsf T-D^2V+\tfrac{t^2}{12}Q^{-1}.
\end{split}
\]
After multiplying on both sides by \(Q^{1/2}\), define
\[
 \begin{split}
 A&=Q^{1/2}(K+\tfrac t{12}Q^{-1})Q^{1/2},\\
 G&=\frac1{12}Q^{1/2}
       \left(2t\operatorname{sym}DB+2BB^\mathsf T-D^2V+\tfrac{t^2}{12}Q^{-1}\right)Q^{1/2},\\
 S&=Q^{1/2}(DB-DB^\mathsf T)Q^{1/2}.
 \end{split}
\]
The local algebraic Hessian problem becomes
\[
                         A^\mathsf T A=G,\qquad A-A^\mathsf T=S .
\]
Conversely any real matrix \(A\) satisfying these two equations reconstructs a symmetric \(H\) that satisfies the second-order compatibility equation. This equivalence concerns the algebraic second-order equation at the prescribed rest point. Existence of a smooth trace in a neighborhood is a further condition.

Necessarily \(G\) is positive semidefinite. For zero skew \(S=0\), that condition is sufficient for algebraic compatibility, by taking the symmetric positive semidefinite square root \(A=G^{1/2}\). For nonzero skew, one also needs
\[
                  \|S\|_{\rm op}\le 2\sqrt{\lambda_{\max}(G)} .
\]
This follows from \(\|A\|_{\rm op}^2=\lambda_{\max}(G)\) and the triangle inequality. More generally, for every two unit vectors \(u,v\),
\[
             |u^\mathsf T S v|\le\sqrt{u^\mathsf T G u}+
                                         \sqrt{v^\mathsf T G v}.
\]
When \(G=gI\) with \(g\ge0\), the operator-norm bound on \(S\) is also sufficient. For \(g>0\) use the orthogonal block decomposition of the real skew matrix \(S\) into two-dimensional rotation generators and its kernel. On a block with skew magnitude \(\sigma\le2\sqrt g\), choose \(A=\sqrt g\) times a rotation with signed sine \(\sigma/(2\sqrt g)\). Use \(A=\sqrt g I\) on the kernel. Then \(A^\mathsf TA=gI\) and its skew difference is the prescribed \(S\). For \(g=0\), the bound forces \(S=0\) and choose \(A=0\).

## The planar threshold as a scalar Gram equation

For the earlier flat pure standing-momentum slice, use the angle \(\theta\) with \(Q=X/36\), \(B=\delta\sin\theta\), and \(V=\delta^2\cos^2\theta\). At the positive reflection point \(t=-y_0=-\sqrt{9+\delta^2}\), \(B=0\), \(DB=\delta\) and \(V''=-2\delta^2\). Writing \(\tau=\delta/y_0\), the scalar Gram value simplifies to
\[
                   G=\frac{y_0^2}{144}
                       \left[1-\frac{2X}{3}\tau(1-\tau)\right].
\]
Thus \(G\ge0\) reproduces the local Hessian threshold. The matrix formulation identifies this discriminant as the scalar case of an exact second-order Gram condition.

## An actual periodic skew obstruction

Take a flat three-torus in units \(M=a=h=1\), with normalized symmetric trace-free mixed momentum
\[
           J/\Pi_*=\alpha\sin x\,\sin y\,\operatorname{diag}(1,-1,0).
\]
These are smooth periodic inversion-even ADM slice data. Their full covector is \(B=-3\operatorname{div}(J/\Pi_*)\) and \(V=6\operatorname{tr}(J/\Pi_*)^2\), where the latter notation denotes the trace of the squared matrix. Explicitly,
\[
 B=(-3\alpha\cos x\sin y,\ 3\alpha\sin x\cos y,\ 0),
 \qquad V=12\alpha^2\sin^2 x\,\sin^2 y .
\]
In particular \(V+9\ge9\) globally. The unique Lipschitz viscosity trace exists by the full marked constraint result with this strictly positive margin. The data are symmetric under simultaneous spatial inversion, \(V\) and \(Q=I/36\) even and \(B\) odd. The trace inherits this inversion symmetry by uniqueness. If it were \(C^2\) near the origin, there would be \(\nabla t=0=B\) there and \(t=-3\). The origin also has \(D^2V=0\) and
\[
       DB=\begin{pmatrix}0&-3\alpha&0\\3\alpha&0&0\\0&0&0\end{pmatrix}.
\]
The Gram and skew values are
\[
         G=\tfrac1{16}I,\qquad
         S=\frac{\alpha}{6}
                     \begin{pmatrix}0&-1&0\\1&0&0\\0&0&0\end{pmatrix}.
\]
The skew norm bound requires \(|\alpha|/6\le1/2\), equivalently \(|\alpha|\le3\). For \(|\alpha|>3\) no compatible Hessian exists. In particular \(\alpha=4\) gives a genuine smooth classical data witness with a positive Gram matrix yet an incompatible skew part. Its circulation has not been projected out. The obstruction concerns the exact marked scalar constraint on the given slice, with full weak evolution still open.

For \(|\alpha|\le3\) the isotropic Gram criterion above gives an algebraically compatible Hessian at the point. That compatibility does not imply a globally smooth trace.

## Replay

    python3 -B ch39-radiation-rest-hessian.py

The standard-library script checks the exact rational isotropic skew bounds for \(\alpha=2,3,4\), and verifies the identity between the scalar Gram and Hessian discriminant on rational \(y_0=5,\delta=4\) at three \(X\) values. For the actual ADM witness at \(\alpha=4\), the squared operator-norm bound fails since the required skew magnitude is \(2/3\) while the maximal possible magnitude is \(1/2\).
