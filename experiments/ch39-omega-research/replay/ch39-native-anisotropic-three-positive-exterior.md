# Three-positivity on the full signed anisotropic path

Use the calibrated two-cell map with \(K=t\,\operatorname{diag}(1,1,h)P\), \(t\ge0\) and \(-1\le h\le1\). Here \(P\) has rows \((0,1,0),(0,0,1),(1,0,0)\). Put
\[
R=\sqrt{2+h^2},\qquad x=(2+h+\sqrt{9h^2-12h+12})/4.
\]
The previous sharp slope applies on the closed interval \([h_-,h_+]\), where \(h_-=-3^{-1/3}\) and \(h_+\) is the root of \(3h^3-10h^2+6h+3=0\) in \((-1/3,-3/10)\). On the left exterior use \(s=1\), and on the right exterior use \(s=-1\). The sharp slope \(\lambda\) there is the unique root above \(1\) of the cubic
\[
P_s(\lambda,h)=
 [\lambda^2-\lambda-(h-1)^2/4](\lambda-1)^2
 +s\lambda(\lambda-1)(\lambda+h-1)
 +\lambda^2(2+h^2-\lambda^2).
\]
The leading fourth powers cancel. The exterior root lies in \((x,R)\) away from the joins and equals \(x\) at the joins. The normalized Choi floor on all unit complex matrices of rank at most three is \((1-4t\lambda)/16\). Hence three-positivity holds exactly for \(t\le1/(4\lambda)\), using \(\lambda=x\) on the central interval. [Central interval and Choi normalization](ch39-native-anisotropic-three-positive.md)

## Diagonal resolvent

Work in the singlet and triplet frame of the diagonal coefficient model. The cyclic change of frame is the one in the central proof. Write \(J_t=I/16-tW/4\), \(g=(-2-h,h,h,2-h)\) and \(k=(1,1,h)\). On the diagonal entries, \(W\) acts by \(B=(g\mathbf1^\mathsf T+\mathbf1g^\mathsf T)/4\) with eigenvalues \(R,-R,0,0\). On the two entries of each pair \(0i\), \(W\) has \(k_i\) on the symmetric line and zero on its orthogonal complement. On each complementary pair \(jk\) it has \(-k_i\) on the skew line and zero on its orthogonal complement. Thus \(H=\lambda I-W\) has one negative and fifteen positive eigenvalues for \(1<\lambda<R\). For \(\delta=R^2-\lambda^2\) and \(z_i=\lambda+g_i\), the inverse on the diagonal entries is
\[
C_{ij}=\frac{\delta_{ij}}{\lambda}
 -\frac{\delta+z_i z_j}{4\lambda\delta}.
\]
Use \(L=(\lambda-1)^{-1}\), \(k_b=-C_{11}\), \(k_d=-C_{33}\), \(M=L+sC_{01}\), and \(r=M/k_b\). Direct substitution gives
\[
C_{01}=\frac{\lambda+h-1}{2\lambda\delta},\qquad
C_{00}C_{11}-M^2=-\frac{P_s}{\lambda^2\delta(\lambda-1)^2}.
\]

In \(4P_s(1+w,h)\) the cubic and quadratic coefficients are strictly negative on the respective arcs and the constant is \(4(1+h^2)>0\). Descartes' rule gives a simple root for \(w>0\). At \(R\), the remainder of \(4P_s\) modulo \(\lambda^2-2-h^2\) is \(A_s-B_s R\) with \(A_s,B_s>0\). Its sign is negative by the rational Sturm and sign checks in the replay. At \(x\), the substitution \(h=(2p^2+2p-1)/(3p)\), \(x=(2p+1)^2/(6p)\), \(p>0\), gives a positive factor times \((4p^3+6p^2+3p-1)^2\) for \(s=1\) and \((4p^3-10p^2-p+1)^2\) for \(s=-1\). Their zeros on the respective arcs are the two joins.

At \(\lambda=x\), \(C_{00}=0\) and \(C_{11}\le0\). This follows from \(3\delta=(x-2-h)^2\) and \(x+h\ge|x-2-h|\) on both arcs. At the joins \(C_{11}<0\). The derivative \(C'=-C^2\) makes both diagonal entries strictly decrease as \(\lambda\) increases from \(x\). Therefore \(k_b>0\), and \(M^2=C_{00}C_{11}>0\) on the strict exterior. The continuity of the simple root and the exact positive endpoint ratios \(M/k_b=1,1/3\) at \(h=-1,1\) give \(M>0\) there. At the joins \(M=0\). The replay checks \(k_b-M>0\) except for equality at \(h=-1\). For \(h\le0\), it checks \(k_b\ge f/(2\lambda)\) where \(f=-h/(\lambda+h)\). These signs follow from exact resultant factors, root counts on rational intervals containing the arcs, and rational sign evaluations at the isolated cubic root. Thus \(0\le r\le1\), and \(C_{00}=-k_b r^2\) at the root.

## Bound on every complex kernel

Let \(v\) be any unit vector in the right kernel of \(A\), with \(v_0\) real and nonnegative. Set \(F=\operatorname{diag}(1,s,s,s)vv^\dagger\), \(\zeta=1\) for \(s=1\) and \(\zeta=\mathrm i\) for \(s=-1\). Write \(a=|v_0|^2\), \(b=|v_1|^2+|v_2|^2\), \(d=|v_3|^2\),
\[
y=\sum_{j=1,2}\operatorname{Im}(\bar\zeta v_j)^2,\qquad j_I=\operatorname{Im}(v_1\bar v_2).
\]
Expanding the diagonal and pair blocks gives the following upper bound for \(\langle F,H^{-1}F\rangle\) in terms of the three masses.
\[
-k_b(b-ra)^2+2Tad+2Vbd-k_d d^2
  +\frac{2}{\lambda}(f j_I^2-aLy),
\]
where \(T=sC_{03}+\max(1/\lambda,1/(\lambda-h))\) and \(V=C_{13}+1/\lambda\). The \(01,02\) pairs contribute \(2Lab-2aLy/\lambda\). For the \(12\) pair the base contribution \(2|v_1v_2|^2/\lambda\) combines with \(C_{12}=C_{11}-1/\lambda\). Its skew line contributes the additional \(2f j_I^2/\lambda\). On \(03\) the two inverse eigenvalues are \(1/\lambda,1/(\lambda-h)\). On \(13,23\) they are \(1/\lambda,1/(\lambda+1)\).

On both arcs \(sz_0>0\) and \(z_3\ge z_1>0\), so \(T\le M\), \(V\le-k_b\), and \(k_d\ge k_b\). In particular \(V=(3\delta-z_1z_3)/(4\lambda\delta)\). Hence the upper bound is at most
\[
-k_b(b+d-ra)^2+\frac{2}{\lambda}(f j_I^2-aLy).
\]
For \(h\ge0\) the last bracket is nonpositive. For \(h<0\), let \(u=b+d\) and \(\alpha=L/f\ge1\). The real and imaginary parts of \((\bar\zeta v_1,\bar\zeta v_2)\) give \(j_I^2\le y(b-y)\le y(u-y)\). The maximum of \(fy(u-y)-aLy\) on \(y\ge0\) is \(f(u-\alpha a)_+^2/4\). Use \(r\le1\le\alpha\) and \(k_b\ge f/(2\lambda)\) to obtain \(\langle F,H^{-1}F\rangle\le0\).

The two pair estimates involving coordinate \(3\) resolve a failure of the single bound \(L\) on those pairs. At \(h=1\), the masses \(a=3/5,b=d=1/5\), \(v_2=0\), and \(v_1\) purely imaginary give the upper expression \([2(L-1/\lambda)-k_b]/25>0\) with the single bound. The replay checks that exact sign.

## Sharp rank-three floor

Set \(N=H^{-1}F\). Since \(Av=0\), \(\langle N,HA\rangle=0\). In coordinates for the \(H\)-form with matrix \(\operatorname{diag}(I_{15},-1)\), write \(N=(n,q)\), \(A=(w,e)\). The inequality on \(N\) gives \(q\ne0\), \(|q|^2\ge\|n\|^2\), and orthogonality gives \(w^\dagger n=\bar e q\). Consequently
\[
\langle A,HA\rangle
=\|w-(e/q)n\|^2+|e/q|^2(|q|^2-\|n\|^2)\ge0.
\]

For equality take \(v=(\sqrt a,\zeta\sqrt b,0,0)\) with \(a=1/(1+r)\), \(b=r/(1+r)\). The matrix \(N\) has off-diagonal entries only in its \(01\) block. These entries are both \(\bar\zeta L\sqrt{ab}\). Its diagonal entries are \(C(a,sb,0,0)^\mathsf T\), so \(Nv=0\) by \(C_{00}a+Mb=Ma+C_{11}b=0\). The diagonal entries at indices \(2,3\) are nonzero. In fact \(sC_{i0}<0\) and \(C_{i1}<0\) there. For \(s=1\) the first sign follows from \(z_0>0\). For \(s=-1\), \(C_{i0}\ge C_{01}>0\) since \(z_0<0\) and \(z_i\ge z_1\). The \(01\) block has rank one for \(b>0\). At a join \(N=H^{-1}E_{00}\) has \(C_{00}=0\) and three nonzero diagonal entries. Thus \(N\) has rank three in every case. The relation \(HN=F\) and \(Nv=0\) give equality in the \(H\)-form.

Conjugate this matrix by \(I_2\otimes(I_2-\mathrm i(X+Y+Z))/2\) to restore the calibrated frame and normalize in Frobenius norm. Factoring any rank-at-most-three test matrix as \(\sum_{j=1}^3 y_jx_j^\dagger\) gives an amplified pure-input expectation equal to four times its normalized Choi quadratic form. Positive semidefinite inputs are sums of pure inputs. This gives the asserted sharp threshold for the whole signed family.

Run the [symbolic replay](ch39-native-anisotropic-three-positive-exterior.py) with Python 3 and SymPy 1.14.0 using assertions. It verifies the resolvent identities, exact sign certificates, joins and the two isotropic equality matrices.
