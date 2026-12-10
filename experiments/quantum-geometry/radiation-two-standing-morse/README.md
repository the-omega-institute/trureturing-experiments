# Projective Morse geometry at the coupled radiation threshold

Consider the actual quartic of the two standing scalar modes with wave numbers one and two in the marked ADM radiation chart. The previous calculation proves that the first loss of negative ellipticity occurs at \(X_c=\zeta/4\), where \(\zeta\) is the first single-standing discriminant root. At that threshold the unique projective zero is supported in the second mode. We prove that its projective Hessian is strictly negative definite in all three transverse directions. The parameter unfolds its critical value strictly positively, so the characteristic set just above the threshold is a smooth two-sphere in \(\mathbb{RP}^3\), bounding the positive-sign region. [Coupled coefficient and first-threshold certificate](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Single-mode critical certificate](https://github.com/the-omega-institute/trureturing-experiments/issues/2285)

## Critical Hessian

Use the real amplitude variables \((A_1,W_1,A_2,W_2)\), with \(X=t^2\), and the quartic from the exact coupled trace recurrence,
\[
 F_X=f_X(A_1,W_1)+f_{4X}(A_2,W_2)
       +\sum_{i,j=0}^2m_{ij}(X)A_1^{2-i}W_1^i A_2^{2-j}W_2^j .
\]
The functions \(f_Y\) and \(m_{ij}\) are the rational coefficient polynomials of the previous calculation. Each amplitude block has even total degree in this quartic. At fixed positive conformal time the linear transformation from the physical oscillator quadratures to these amplitudes is invertible. Thus sign and projective topology are preserved by this transformation. The physical homogeneous quartic has the additional constant positive factor \(\lambda^2 M^2a_{\rm rad}^2{\cal V}\), which has no effect on the signatures here.

The unique projective zero is \([0:0:1:r_*]\), where \(f_{\zeta}(1,r_*)=\partial_r f_{\zeta}(1,r_*)=0\). In the local projective chart \(A_2=1\), write \(x=(A_1,W_1)^{\mathsf T}\), \(r=W_2\) and
\[
 \begin{split}
 G(X,x,r)&=f_X(x)+f_{4X}(1,r)+x^{\mathsf T}M(X,r)x,\\
 M_{11}(X,r)&=\sum_{j=0}^2m_{0j}(X)r^j,\qquad
 2M_{12}(X,r)=\sum_{j=0}^2m_{1j}(X)r^j,\qquad
 M_{22}(X,r)=\sum_{j=0}^2m_{2j}(X)r^j .
 \end{split}
\]
The Hessian in the three projective variables at the critical point is therefore
\[
 {\rm Hess}_{(x,r)}G(X_c,0,r_*)
    =\begin{pmatrix}
          2M(X_c,r_*)&0\\
          0&\partial_r^2 f_{\zeta}(1,r_*)
      \end{pmatrix}.
\tag{1}
\]
The pure quartic in \(x\) contributes no quadratic term at \(x=0\). The mixed term is quadratic in \(x\), so its derivative mixing \(x\) and \(r\) also vanishes there.

The pinned single-mode Sturm calculation isolates the first positive discriminant root \(\zeta\) in \((0.109821495,0.109821498)\). Rational bisection of the discriminant followed by interval Euclidean remainders for the quartic and its first derivative encloses the double direction. More precisely, taking the quartic polynomial with sign and normalization \(-746496 f_Y(1,r)\), its remainder on division by its derivative is quadratic, and the derivative's remainder on division by this quadratic is linear. The common root is the unique zero of this linear remainder. The replay checks the leading denominators in the divisions by exact rational interval arithmetic. It also checks the positive second-derivative sign in the reversed quartic convention and the negative discriminant of its complementary quadratic. [Pinned single-standing quartic](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md)

Evaluating the coupled coefficients at the resulting rational intervals gives the following strict enclosures. All the displayed decimals are finite rational endpoints.

| Quantity | Lower bound | Upper bound |
|---|---:|---:|
| \(\zeta\) | 0.1098214967304 | 0.1098214967305 |
| \(r_*\) | 1.3567394332200 | 1.3567394332201 |
| \(M_{11}\) | -0.01528 | -0.01527 |
| \(2M_{12}\) | 0.02876 | 0.02877 |
| \(M_{22}\) | -0.01994 | -0.01993 |
| \(\det M\) | 0.000097 | 0.000098 |
| \(\partial_r^2 f_{\zeta}(1,r_*)\) | -0.0451 | -0.0450 |
| \(\partial_Y f_Y(1,r_*)|_{Y=\zeta}\) | 0.06724 | 0.06725 |

In particular \(M_{11}<0\) and \(\det M>0\), proving that the real symmetric two-by-two block \(M\) is negative definite. The final transverse scalar entry in (1) is strictly negative. Thus the projective Hessian has three negative eigenvalues and zero nonnegative eigenvalues. The index is three. The homogeneous quartic Hessian in all four amplitude coordinates has three negative eigenvalues and a one-dimensional kernel spanned by the radial critical vector. Indeed homogeneity gives \({\rm Hess} F(v)v=3\nabla F(v)\). At its zero the projective gradient and the radial derivative vanish, so the full gradient vanishes. The transverse chart directions complement the radial kernel and have the nondegenerate quadratic form (1).

## Parametric Morse normal form

Since \(\partial_r^2 f_{\zeta}(1,r_*)<0\), the analytic implicit function theorem supplies a unique real analytic local stationary slope \(r_c(X)\) with
\[
 r_c(X_c)=r_*,\qquad
 \partial_r f_{4X}(1,r_c(X))=0 .
\]
The projective stationary point continuing the critical zero is \((x,r)=(0,r_c(X))\). Its uniqueness locally follows as well from the invertible full transverse Hessian. The critical value
\[
 \alpha(X)=G(X,0,r_c(X))=f_{4X}(1,r_c(X))
\]
has \(\alpha(X_c)=0\) and
\[
 \alpha'(X_c)=4\partial_Y f_Y(1,r_*)|_{Y=\zeta}
                 \in(0.26896,0.26900).
\tag{2}
\]
Here differentiation of the stationary slope contributes zero by its stationarity. This proves the positive transverse parameter opening in the \(X\) coordinate. Since \(X=t^2\) and \(t_c>0\), the opening has the same sign in conformal time.

There are real analytic local coordinates giving an exact Morse form. Let \(w=(x,r-r_c(X))\in\mathbb R^3\) and define the symmetric matrix
\[
 K(X,w)=-\int_0^1(1-s)\,
      {\rm Hess}_{(x,r)}G\bigl(X,sw_x,r_c(X)+s w_r\bigr)\,ds .
\]
The Hessian is negative definite in a neighborhood of the stationary point, uniformly after shrinking the parameter interval. Consequently \(K\) is positive definite there. Taylor's integral identity at this stationary point gives
\[
 G(X,x,r)=\alpha(X)-w^{\mathsf T}K(X,w)w.
\]
The positive square root of \(K\) is real analytic in its positive-definite arguments, locally for example by analytic inversion of the squaring map on symmetric matrices. The differential of that map at a positive square root \(L\) is \(D\mapsto LD+DL\), which is invertible because all eigenvalues of \(L\) are positive. The coordinate map \(z=K(X,w)^{1/2}w\) therefore has invertible differential at \(w=0\). The analytic implicit function theorem, including the parameter, yields a local analytic diffeomorphism, with the same exact level-set expression
\[
 \boxed{\ G(X,x,r)=\alpha(X)-|z|^2.\ }
\tag{3}
\]
The sign-preserving factor relating the projective homogeneous function normalized by a Euclidean norm to \(G\) in this chart is positive. Thus (3) describes the quartic's characteristic and sign geometry.

At \(X=X_c\) the zero is isolated. For every sufficiently close \(X>X_c\), (2) gives \(\alpha(X)>0\). In the coordinates (3) the zero set is the sphere \(|z|=\sqrt{\alpha(X)}\), and the positive-sign set is the open ball \(|z|<\sqrt{\alpha(X)}\). The gradient of \(G\) on that sphere is nonzero because the gradient with respect to \(z\) is \(-2z\) and the coordinate map is invertible. Both the sphere and the enclosing ball fit inside a single common projective chart neighborhood when \(X\downarrow X_c\). Their radius in these analytic coordinates is asymptotic to
\[
 \sqrt{\alpha'(X_c)}\,\sqrt{X-X_c}.
\]

These are also the entire projective positive region and characteristic set for sufficiently close parameters above the threshold. To see this globally, choose a smaller coordinate neighborhood of the unique critical projective zero. The homogeneous quartic divided by the fourth power of the Euclidean norm descends to a continuous function on the compact real projective space. Its value is strictly negative on the complement of this neighborhood at \(X_c\), by the global first-threshold certificate. There are a negative uniform upper bound there and a common neighborhood of \(X_c\) where the bound remains strictly negative. The local sphere and ball therefore give the full nearby characteristic set and positive region. The level set is a smooth embedded two-sphere in \(\mathbb{RP}^3\), and its lift to the unit three-sphere of amplitude directions consists of two antipodal embedded two-spheres.

The calculation determines the homogeneous principal geometry of the actual two-mode quartic. Its parameter-dependent Morse coordinates are projective analytic coordinates. Quantum domain classification and time-dependent outgoing evolution for two oscillators require separate estimates for the genuine differential or occupation expression, including its lower-degree cubic coupling. The principal drift result for this model already supplies a weak real cutoff limit across the threshold. The Morse result describes the new principal characteristic surface that a further outgoing analysis would need to treat.

## Replay

The accompanying standard-library script takes the pinned coupled-coefficient, single-standing quartic and single-standing critical interval scripts as named arguments, with adjacent experiment directories as defaults. It checks their SHA256 digests, computes all coupled quartic coefficients by the exact signed Fourier recurrence, replays the first single-mode Sturm isolator and applies rational bisection and interval Euclidean division to its double root. The certified intervals in the table are checked directly against exact rational endpoints. The analytic normal form follows from the negative-definite Hessian and positive critical-value derivative.
