# Flat logarithmic Hessian metrics: line components, a degree bound and a residue condition

For a homogeneous polynomial \(N\) the logarithmic Hessian metric is \(g=-\partial^2\log N\). It is flat for the forms \(x^aB(y,z)\) and for the dual Hesse nonic \(C_9=(x^3-y^3)(y^3-z^3)(z^3-x^3)\); see [`hesse-nonic-flat-log-hessian`](../hesse-nonic-flat-log-hessian/README.md). This folder proves four necessary conditions for flatness and records an exact survey of families.

- **Theorem A.** If \(g\) is flat and its product \(\ast\) is semisimple, then \(\deg N\ge n\), and \(\deg N=n\) forces \(N=c\,\ell_1\cdots\ell_n\) with independent linear forms.
- **Theorem B.** In three variables every irreducible factor of a form with flat \(g\) is linear. Flat ternary forms are weighted line arrangements.
- **Proposition C.** Flatness of a weighted hyperplane arrangement passes to its restriction to each of its hyperplanes.
- **Proposition D.** At each line \(H\) of a flat weighted line arrangement, the weighted mean lines of the other lines at the points of \(H\) are concurrent.
- **Survey.** In the families examined in three and four variables the only flat members are products, in disjoint groups of variables, of powers of linear forms, binary forms and \(C_9\).

## Setting

Let \(N=\prod_kF_k^{w_k}\) with pairwise non-proportional irreducible forms \(F_k\) on \(\mathbb C^n\) and nonzero complex exponents \(w_k\). It is a form when all \(w_k\) are positive integers. Put
\[
 d=\sum_kw_k\deg F_k,\qquad \varphi=-\sum_kw_k\log F_k,\qquad g=\partial^2\varphi .
\]
The tensor \(g\) has rational coefficients. Throughout \(\det g\not\equiv0\) and \(d\ne0\). The following facts are proved in the companion folder for forms; the proofs use only that \(\partial\varphi\) is homogeneous of degree \(-1\).

1. \(g(x,v)=-\partial_v\varphi\), \(g(x,x)=d\) and \(\partial^3\varphi(x,v,w)=-2g(v,w)\).
2. The Levi-Civita connection is \(\nabla=D-\ast\) with \(g(u\ast v,w)=-\tfrac12\partial^3\varphi(u,v,w)\). The product \(\ast\) is commutative, \(g(u\ast v,w)\) is symmetric in \(u,v,w\), and by fact 1 the Euler field \(x\) is its unit. With \(L_u=u\ast\cdot\) the curvature is \(-[L_u,L_v]\). The metric is flat on a nonempty open set if and only if \(\ast\) is associative, and then it is flat wherever it is nondegenerate.
3. \(g=d\,d\tau^2+g_M\) on \(\mathbb R\times M\), \(M=\{N=1\}\), under \((\tau,\xi)\mapsto e^\tau\xi\). Hence \(g\) is flat if and only if \(g_M\) is.
4. For \(n=2\) the metric is flat. A ternary form \(x^aB(y,z)\) in some linear coordinates is called of reducible type; its metric is flat.

## Theorem A: degree bound in the semisimple case

The algebra \((\mathbb C^n,\ast)\) at a point is semisimple if it has \(n\) idempotents with pairwise products zero, equivalently no nilpotent element.

**Theorem A.** Let \(N\) be a form of degree \(d\) in \(n\) variables with \(\det g\not\equiv0\). Suppose that \(g\) is flat on a nonempty open set and that \(\ast\) is semisimple at one of its points. Then \(d\ge n\). If \(d=n\), then \(N=c\,\ell_1\cdots\ell_n\) with linearly independent linear forms \(\ell_a\).

*Proof.* Semisimplicity is an open condition. On a smaller open set there are holomorphic vector fields \(e_1,\dots,e_n\) with \(e_a\ast e_b=\delta_{ab}e_a\) and \(\sum_ae_a=x\).

*Step 1.* \(g(e_a,e_b)=g(e_a\ast e_a,e_b)=g(e_a,e_a\ast e_b)=\delta_{ab}\eta_a\) with \(\eta_a=g(e_a,x)=e_a(\log N)\). Nondegeneracy gives \(\eta_a\ne0\), and \(\sum_a\eta_a=d\).

*Step 2.* Put \(P(z,u,v)=D_z(u\ast v)-(D_zu)\ast v-u\ast D_zv\). Differentiating \(g(u\ast v,w)=-\tfrac12\partial^3\varphi(u,v,w)\) for constant \(u,v,w\) and using \(D_zg=-2g(z\ast\cdot,\cdot)\) gives
\[
 g(P(z,u,v),w)=-\tfrac12\partial^4\varphi(z,u,v,w)+2g(z\ast u\ast v,w),
\]
which is symmetric in \(z,u,v\) because \(\ast\) is commutative and associative. Write \(D_{e_c}e_a=\sum_b\Gamma_{ca}^be_b\). Applying \(D_{e_c}\) to \(e_a\ast e_b=\delta_{ab}e_a\) gives \(P(e_c,e_a,e_b)=\delta_{ab}D_{e_c}e_a-\Gamma_{ca}^be_b-\Gamma_{cb}^ae_a\). The symmetry of \(P\) yields
\[
 \Gamma_{cb}^a=0\ \ (a,b,c\ \text{distinct}),\qquad \Gamma_{ab}^a=\Gamma_{ba}^a\ \ (a\ne b).
\]
In particular \(D_{e_c}e_b\in\operatorname{span}(e_c,e_b)\) for \(c\ne b\).

*Step 3.* For \(j\ge3\), \(\partial^j\varphi(e_{a_1},\dots,e_{a_j})=0\) whenever the indices take at least \(j-1\) distinct values. For \(j=3\) this is \(\partial^3\varphi(e_a,e_b,e_c)=-2g(e_a\ast e_b,e_c)=-2\delta_{ab}\delta_{bc}\eta_a\). Assume it for \(j\) and let \(a_0,\dots,a_j\) take at least \(j\) distinct values. At most one value is repeated, so some index, say \(a_0\), occurs once and is not the repeated one. Then
\[
 \partial^{j+1}\varphi(e_{a_0},\dots,e_{a_j})=e_{a_0}\bigl(\partial^j\varphi(e_{a_1},\dots,e_{a_j})\bigr)-\sum_{i\ge1}\partial^j\varphi(e_{a_1},\dots,D_{e_{a_0}}e_{a_i},\dots,e_{a_j}).
\]
The first term vanishes identically by induction. In the sum, \(D_{e_{a_0}}e_{a_i}\) is a combination of \(e_{a_i}\) and \(e_{a_0}\) by Step 2; replacing \(a_i\) by \(a_0\) leaves at least \(j-1\) distinct values, so every term vanishes by induction.

*Step 4.* Fix a point \(x_0\) and write \(v=\sum_a\mu_ae_a(x_0)\). Then
\[
 \frac{N(x_0+v)}{N(x_0)}=\exp\Bigl(-\sum_{j\ge1}\tfrac1{j!}\partial^j\varphi(x_0)(v,\dots,v)\Bigr)
\]
is a polynomial of degree \(d\) in \(\mu\). In the exponent the coefficient of \(\mu_a\) is \(\eta_a\), that of \(\mu_a^2\) is \(-\tfrac12\eta_a\), and by Steps 1 and 3 the coefficient of every monomial of degree at least two in distinct variables, and of every monomial \(\mu_i^2\prod_{k\in B}\mu_k\) with \(B\ne\emptyset\), \(i\notin B\), is zero. The coefficient of \(\mu_1\cdots\mu_n\) in the exponential is therefore \(\prod_a\eta_a\ne0\), so \(d\ge n\). If \(d=n\), the coefficient of \(\mu_i^2\prod_{k\ne i}\mu_k\) vanishes; it equals \(\tfrac12\eta_i(\eta_i-1)\prod_{k\ne i}\eta_k\). Hence \(\eta_i=1\) for all \(i\).

*Step 5.* Let \(d=n\), so \(g(e_a,e_b)=\delta_{ab}\). Differentiating along \(e_c\) gives \(0=-2\delta_{ca}\delta_{ab}+\Gamma_{ca}^b+\Gamma_{cb}^a\). With Step 2 this yields \(D_{e_a}e_b=\delta_{ab}e_a\). The dual coframe satisfies \(D\theta_a=-\theta_a\otimes\theta_a\); it is closed, \(\theta_a=du_a\), and \(L_a=e^{u_a}\) has \(\partial^2L_a=0\), so \(L_a\) is an affine function. Since \(d\log N=\sum_a\eta_a\theta_a=d\log(L_1\cdots L_n)\), one gets \(N=c\,L_1\cdots L_n\) identically. The factors of a form are forms, so the \(L_a\) are linear, and they are independent because the \(\theta_a\) are a coframe. \(\square\)

**Corollary.** Let \(N\) be a real form whose metric \(g\) is flat and positive definite on a nonempty open subset of \(\mathbb R^n\). Then \(d\ge n\), and \(d=n\) forces \(N=c\,\ell_1\cdots\ell_n\) with real independent linear forms.

*Proof.* The operators \(L_u\), \(u\) real, commute and are \(g\)-self-adjoint, hence simultaneously diagonalisable. A nilpotent \(u\) has \(L_u=0\) and \(u=L_ux=0\). So \(\ast\) is semisimple and Theorem A applies. For \(d=n\) the linear factors are real or come in conjugate pairs; in the coordinates \(\log\ell_a\) the metric is \(\sum_a(d\log\ell_a)^2\), of signature \((r+s,s)\) for \(r\) real factors and \(s\) pairs. Positivity gives \(s=0\). \(\square\)

The bound is attained by \(x_1\cdots x_n\). The nonic \(C_9\) has \(d=9\), \(n=3\). For \(n=3\) Theorem B gives the conclusions of Theorem A without the semisimplicity hypothesis: a product of lines with \(\det g\not\equiv0\) contains three non-concurrent lines.

## Theorem B: in three variables every component is a line

**Lemma 1.** In the chart \(x=\lambda\,(y_1,y_2,1)\) put \(F(y)=N(y_1,y_2,1)\). Then
\[
 g_M=-\partial_y^2\log F-\tfrac1d\,(d\log F)^2 .
\]

*Proof.* The surface \(M\) is the image of \(y\mapsto\lambda(y)\,(y,1)\), \(\lambda=F^{-1/d}\). Its tangent vector in the direction \(u\) is \((d\lambda(u)/\lambda)\,x+\lambda\,(u,0)\). The tensor \(g\) is invariant under scalings, restricts to \(-\partial_y^2\log F\) on the affine plane \(x_3=1\), and satisfies \(g(x,\lambda(v,0))=v(\log F)\) and \(g(x,x)=d\). With \(d\lambda/\lambda=-\tfrac1d\,d\log F\) the three contributions add up to the formula. \(\square\)

**Lemma 2.** Let \(a,b,c\) be holomorphic near \((0,s_0)\) with \(a(0,s_0)\,c(0,s_0)\ne0\). The Gauss curvature of
\[
 \frac1{t^2}\bigl(a\,dt^2+2t\,b\,dt\,ds+t\,c\,ds^2\bigr)
\]
tends to \(-1/(4a(0,s))\) as \(t\to0\), for \(s\) near \(s_0\).

*Proof.* With \(t=\tau^2\) the metric is \(\tau^{-2}\hat g\), \(\hat g=4a\,d\tau^2+4\tau b\,d\tau\,ds+c\,ds^2\), holomorphic and nondegenerate near \(\tau=0\), with \(\Delta=\det\hat g=4ac-4\tau^2b^2\). In dimension two \(K_{e^{2\omega}\hat g}=e^{-2\omega}(K_{\hat g}-\Delta_{\hat g}\omega)\). For \(\omega=-\log\tau\),
\[
 \Delta_{\hat g}\log\tau=\frac1{\sqrt\Delta}\Bigl(\partial_\tau\frac{c}{\sqrt\Delta\,\tau}-\partial_s\frac{2b}{\sqrt\Delta}\Bigr)
 =-\frac{c}{\Delta\,\tau^2}+\frac1{\sqrt\Delta}\Bigl(\frac1\tau\,\partial_\tau\frac{c}{\sqrt\Delta}-\partial_s\frac{2b}{\sqrt\Delta}\Bigr).
\]
The functions \(a,b,c,\Delta\) are even in \(\tau\), so the last bracket is holomorphic. Hence \(K=\tau^2(K_{\hat g}+\Delta_{\hat g}\log\tau)=-c/\Delta+O(\tau^2)\), and \(-c/\Delta=-1/(4a)\) at \(\tau=0\). \(\square\)

**Theorem B.** Let \(N=\prod_ip_i^{m_i}\) be a ternary form with pairwise non-proportional irreducible forms \(p_i\), positive integers \(m_i\) and \(\det g\not\equiv0\). If \(g\) is flat on a nonempty open set, every \(p_i\) is linear.

*Proof.* Suppose \(p=p_i\) has degree at least two and put \(m=m_i\). The curve \(p=0\) is irreducible and not a line, so all but finitely many of its points are smooth, lie on no other component and are not flexes. Take such a point in an affine chart and write \(F=P^mQ\), where \(P\) is the equation of the curve and \(\log Q\) is holomorphic near the point. By Lemma 1, with symmetric products of one-forms,
\[
 g_M=\frac{m(d-m)}{d}\,\frac{dP^2}{P^2}-\frac mP\Bigl(\partial^2P+\frac2d\,dP\,d\log Q\Bigr)-\partial^2\log Q-\frac1d\,(d\log Q)^2 .
\]
In local coordinates \((t,s)\) with \(t=P\) this has the form of Lemma 2 with
\[
 a(0,s)=\frac{m(d-m)}{d},\qquad c(0,s)=-m\,\partial^2P(\partial_s,\partial_s).
\]
The vector \(\partial_s\) is tangent to the curve at \(t=0\), and \(\partial^2P(\partial_s,\partial_s)\ne0\) because the point is not a flex. Since \(d\ge2m>m\), Lemma 2 applies: the curvature of \(g_M\) tends to \(-d/(4m(d-m))\ne0\) at the curve. The curvature of \(g_M\) is a rational function on the chart, and it vanishes identically when \(g\) is flat. \(\square\)

**Complex exponents.** The proof gives more. For \(N=\prod_ip_i^{m_i}\) with complex exponents, a nonlinear \(p_i\) and \(m_i(d-m_i)\ne0\), the curvature of \(g_M\) tends to \(-d/(4m_i(d-m_i))\) at the general point of \(p_i=0\). A flat member with a nonlinear factor therefore has \(d=m_i\).

**Example.** For \(N=(xz-y^2)^mx^k\), \(d=2m+k\), with \(m(d-m)\ne0\) and \(\det g\not\equiv0\), the curvature of \(g_M\) is the constant \(-d/(4m(d-m))\). The stabiliser of the conic and its tangent line \(x=0\) in \(GL_3\) acts transitively on the complement of the curve and multiplies \(N\) by constants, so the curvature is constant; its value is the limit above.

**Totaro's ratio.** For \(d>2\) the curvature formula of [Totaro](https://arxiv.org/abs/math/0401381), Theorem 3.1, reads in the present normalisation
\[
 K(g_M)=\frac{d\,(R-1)}{4(d-1)},\qquad R=\frac{(d-1)^2\,S(N)\,N^2}{(d-2)^2\,H(N)^2},
\]
with the Hessian determinant \(H\) and the Clebsch covariant \(S\). Flatness is \(R\equiv1\), and the limit of Theorem B is \(R\to1-\frac{d-1}{m(d-m)}\). The program checks the identity \(R\,m(d-m)=m(d-m)-(d-1)\) for the Example as a polynomial identity in \((m,k)\) at one point, and evaluates \(R\) in exact arithmetic on approach to a component:

| \(N\) | \(d\) | \(m\) | limit | \(\lvert R-\text{limit}\rvert\) at distance \(10^{-4}\), \(10^{-8}\), \(10^{-16}\) |
|---|---|---|---|---|
| \((xz-y^2)^2\,x\,(x+y+z)\) | 6 | 2 | 3/8 | \(1.2\cdot10^{-9}\), \(1.2\cdot10^{-17}\), \(1.2\cdot10^{-33}\) |
| \((xz-y^2)^{5/2}\,x\,(x+y+z)\) | 7 | 5/2 | 7/15 | \(7.4\cdot10^{-10}\), \(7.4\cdot10^{-18}\), \(7.4\cdot10^{-34}\) |
| \((y^2z-x^3-xz^2)^2\,(x+y+z)\) | 7 | 2 | 2/5 | \(1.8\cdot10^{-8}\), \(1.8\cdot10^{-16}\), \(1.8\cdot10^{-32}\) |
| \((y^2z-x^3-xz^2)^3\,(x+y+z)\) | 10 | 3 | 4/7 | \(1.3\cdot10^{-8}\), \(1.3\cdot10^{-16}\), \(1.3\cdot10^{-32}\) |
| \(xyz(x-y)(y-z)(x-z)\) at the line \(x=0\) | 6 | 1 | 1 | \(8.7\cdot10^{-9}\), \(8.7\cdot10^{-17}\), \(8.7\cdot10^{-33}\) |
| \(xyz(x+y+z)\) at the line \(x=0\) | 4 | 1 | 1 | \(2.1\cdot10^{-4}\), \(2.1\cdot10^{-8}\), \(2.1\cdot10^{-16}\) |

At a line the limit is \(1\) and gives no obstruction. In the last two rows the deviation is quadratic for the arrangement \(A_3\), where the residue condition below holds, and linear for four general lines, where it fails.

**Consequences for \(n=3\).** A form with flat \(g\) and \(\det g\not\equiv0\) is a product of powers of linear forms; it has degree at least three, and degree three only for three non-concurrent lines. The squarefree case is Corollary 6 of the companion folder.

## Weighted hyperplane arrangements

Let \(N=\ell_0^{m}\prod_{k\ge1}\ell_k^{m_k}\) with pairwise non-proportional linear forms on \(\mathbb C^n\) and nonzero complex weights, \(H=\{\ell_0=0\}\), and
\[
 h=\sum_{k\ge1}m_k\frac{d\ell_k^2}{\ell_k^2},\qquad S=\sum_{k\ge1}m_k\frac{d\ell_k^3}{\ell_k^3},
\]
so that \(g=m\,d\ell_0^2/\ell_0^2+h\) and \(g(u\ast v,w)=m\,d\ell_0(u)\,d\ell_0(v)\,d\ell_0(w)/\ell_0^3+S(u,v,w)\). These are \(\partial^2\) and \(-\tfrac12\partial^3\) of \(\varphi_H=-\sum_{k\ge1}m_k\log\ell_k\).

**Hypothesis \((G_H)\).** The restriction of \(h\) to the vector space \(H=\ker d\ell_0\) is nondegenerate at the general point of \(H\). For real forms and positive weights it holds exactly when the restrictions \(\ell_k|_H\) span the dual of \(H\).

Under \((G_H)\) there is, near the general point of \(H\), a unique vector field \(n\) with \(d\ell_0(n)=1\) and \(h(n,v)=0\) for \(v\in H\). In the splitting \(\mathbb Cn\oplus H\) the metric is block diagonal and, with \(t=\ell_0\),
\[
 u\ast w=\frac{d\ell_0(u)\,d\ell_0(w)}{t}\,\frac{m}{m+t^2h(n,n)}\,n+\frac{t^2\,S(u,w,n)}{m+t^2h(n,n)}\,n+\sigma(u,w),
\]
where \(\sigma(u,w)\in H\) is defined by \(h(\sigma(u,w),z)=S(u,w,z)\) for \(z\in H\). Thus \(L_u=t^{-1}d\ell_0(u)\,(1+O(t^2))\,n\otimes d\ell_0+\sigma_u+O(t^2)\), a first-order pole along \(H\) with residue the projection \(n\otimes d\ell_0\). Write \(n_H\) for \(n\) at the points of \(H\).

**Proposition C.** Assume \((G_H)\) and that \(g\) is flat on a nonempty open set. Then at the general point of \(H\):

1. \(S(n_H,v,z)=0\) for all \(v,z\in H\);
2. the logarithmic Hessian metric of the restricted arrangement \(\prod_{k\ge1}(\ell_k|_H)^{m_k}\) on \(H\) is flat.

*Proof.* \([L_u,L_v]=0\) identically. For \(d\ell_0(u)=1\) and \(v\in H\), the limit of \(t[L_u,L_v]\) at \(t=0\) is \([n_H\otimes d\ell_0,\sigma_v]=-(\sigma_vn_H)\otimes d\ell_0\), because \(\sigma_v\) maps into \(H\). Hence \(\sigma_vn_H=0\), which is statement 1. For \(u,v\in H\) the operators have no pole and \([\sigma_u,\sigma_v]=0\) on \(H\). On \(H\) the tensors \(h|_H\) and \(S|_H\) are \(\partial^2\) and \(-\tfrac12\partial^3\) of \(\varphi_H|_H\), so \(\sigma\) restricted to \(H\) is the product of the restricted arrangement. It is associative, and the restricted metric \(h|_H\) is flat by fact 2. \(\square\)

For \(n=3\) statement 2 is empty and statement 1 is one scalar condition along \(H\). For a point \(P\in H\) on other lines, and a fixed point \(Z\in H\) on no other line, put
\[
 \mu_P=\sum_{k:\ \ell_k(P)=0}m_k\,\frac{\ell_k}{\ell_k(Z)} .
\]
The line \(\mu_P=0\) passes through \(P\). In the pencil of lines through \(P\) with \(H\) removed, an affine line, it is the barycentre of the other lines through \(P\) with masses \(m_k\).

**Proposition D (residue condition).** Let \(n=3\) and assume \((G_H)\). Statement 1 of Proposition C holds if and only if there is a point \(W\notin H\) with \(\mu_P(W)=0\) for every \(P\): the weighted mean lines at the points of \(H\) are concurrent. In that case \(n_H=W/\ell_0(W)\) at every point of \(H\).

*Proof.* For a vector \(W\) and \(X\in H\) put \(\psi_W(X)=\sum_{k\ge1}m_k\,\ell_k(W)/\ell_k(X)\). For a direction \(e\) in \(H\),
\[
 \psi_W=h(W,X),\qquad \partial_e\psi_W=-h(W,e),\qquad \partial_e^2\psi_W=2\,S(W,e,e),
\]
and \(S(W,X,\cdot)=h(W,\cdot)\). Along \(X(s)=X_0+se\), statement 1 and the definition of \(n_H\) say that \(\psi_W\), \(\partial_s\psi_W\), \(\partial_s^2\psi_W\) vanish at \(X(s)\) for \(W=n_H(X(s))\). The Wronskian of the three rational functions \(s\mapsto\psi_{E_i}(X(s))\), \(E_i\) a basis, then vanishes identically, so \(\psi_W\equiv0\) on \(H\) for some \(W\ne0\). Such a \(W\) is \(h\)-orthogonal to \(H\) at every point of \(H\), and \(W\notin H\) by \((G_H)\); hence \(n_H=W/\ell_0(W)\). Conversely, if \(\psi_W\equiv0\) on \(H\) with \(W\notin H\), then \(W/\ell_0(W)\) is the \(h\)-normal and statement 1 holds. Finally \(\ell_k(X)/\ell_k(Z)\) is the same linear form \(\beta_P\) on \(H\) for all \(k\) with \(\ell_k(P)=0\), so \(\psi_W=\sum_P\mu_P(W)/\beta_P\) on \(H\), and the functions \(1/\beta_P\) are linearly independent. \(\square\)

**Remarks.**

1. The condition is empty when \(H\) carries at most two points on other lines.
2. If the arrangement and its weights are invariant under a reflection with mirror \(H\) and centre \(W\), the condition holds at \(H\): the reflection acts on the pencil at \(P\) as an affine involution whose fixed point is the line \(PW\). All reflection arrangements with invariant weights satisfy it at every line.
3. For real lines and positive weights, if every point of \(H\) on other lines is a double point, the condition says that all other lines pass through \(W\), and \(N\) is of reducible type. A flat arrangement of this kind that is not of reducible type has a point of multiplicity at least three on every line. Four or more lines in general position are never flat.
4. For \(A_3\), the lines \(x,y,z,x-y,y-z,x-z\) with weights \(m_{14},m_{24},m_{34},m_{12},m_{23},m_{13}\), the three mean lines at \(x=y\) are \(m_{14}x+m_{24}y\), \(z\) and \(m_{13}(x-z)+m_{23}(y-z)\), with determinant \(m_{13}m_{24}-m_{14}m_{23}\). The condition at all six lines is \(m_{12}m_{34}=m_{13}m_{24}=m_{14}m_{23}\).
5. The condition is not sufficient. It holds at every line of the arrangements \(A_3\), \(B_3\), \(H_3\), \(G(4,4,3)\), \(G(6,6,3)\) and of the Hesse arrangement with unit weights, and of \(A_3\) with weights \(a_ia_j\); all of these are curved.

| arrangement | lines where the condition holds | metric |
|---|---|---|
| \(x^2yz(y+z)^3(y-2z)\) | 5 of 5 | flat |
| \(C_9\), unit weights | 9 of 9 | flat |
| \(C_9\) lines, weights 1, 2, 3 on the triples \(x=\zeta y,\ y=\zeta z,\ z=\zeta x\), \(\zeta=1,\omega,\omega^2\) | 0 of 9 | curved |
| \(xyz(x+y+z)\), weights 1, 2, 3, 5 | 0 of 4 | curved |
| \(A_3\), unit weights | 6 of 6 | curved |
| \(A_3\), weights \(a_ia_j\), \(a=(1,2,3,5)\) | 6 of 6 | curved |
| \(A_3\), weights \(1,1,1,1,1,2\) | 2 of 6 | curved |
| \(B_3\), unit weights | 9 of 9 | curved |
| Hesse arrangement \(c_{12}\), unit weights | 12 of 12 | curved |
| \(G(4,4,3)\), unit weights | 12 of 12 | curved |
| \(G(6,6,3)\), unit weights | 18 of 18 | curved |
| \(H_3\), unit weights | 15 of 15 | curved |

The program evaluates the condition in two independent ways, by concurrency of the mean lines and by statement 1 of Proposition C at two points of each line; the two agree at all 111 lines.

**Restriction in four variables.** The arrangement \(\prod_{i<j\le4}(x_i^3-x_j^3)\) restricts on the hyperplane \(x_1=\zeta x_2\), \(\zeta^3=1\), to \(x^2(x^3-y^3)^2(x^3-z^3)^2(y^3-z^3)\), which is curved. By Proposition C the arrangement in four variables is curved, in agreement with the direct computation below.

## Exact survey

Put \(G=-\partial^2\log N\) and \(T=-\partial^3\log N\) at a point. Flatness is \(T_i\,\mathrm{adj}(G)\,T_j=T_j\,\mathrm{adj}(G)\,T_i\) at every point. For a family \(N=\prod_kF_k^{w_k(\mu)}\) with polynomial exponents, or a pencil \(N_0+tN_1\), the entries are polynomials in the parameter; the program computes the monic gcd of all entries over two or three rational points and its roots. A parameter value that is not a root gives a metric that is not flat. A root is reported as degenerate when \(\det G\) vanishes there at all sample points. The statements "flat" below are covered by proofs: the reducible type, products of independent linear forms, \(C_9\), and sums of such metrics in disjoint variables.

**Ternary cubics.** The triangle \(xyz\) is flat. The Fermat cubic, the nodal cubic \(x^3+y^3+xyz\), the cuspidal cubic \(y^2z-x^3\), a conic with a secant line and a conic with a tangent line are curved. In the Hesse pencil \(xyz+t(x^3+y^3+z^3)\) the common roots are \(t=0\), \(t=-\tfrac13\) and the two roots of \(t^2-\tfrac13t+\tfrac19\): the flat members are exactly the four triangles \(xyz\) and \(x^3+y^3+z^3-3\lambda xyz\), \(\lambda^3=1\).

**Families with a conic or a cubic factor** (parameter \(\mu\), all complex values). In 49 families \(L^\mu\cdot(\text{lines with fixed exponents})\cdot C\), where \(C\) is a conic, a cuspidal cubic, a nodal cubic or the Fermat cubic, \(L\) is a line or \(xyz\), and the fixed exponents range over the positive, negative and half-integer values listed in the program, no value of \(\mu\) gives a nondegenerate flat metric. Four further families have a single root each, and there the metric is degenerate:

| family | root | \(N\) at the root |
|---|---|---|
| \(x^\mu(xz-y^2)\) | \(-1\) | \(z-y^2/x\) |
| \(x^\mu z^{-1}(xz-y^2)\) | \(0\) | \(x-y^2/z\) |
| \(y^\mu(y^2z-x^3)\) | \(-2\) | \(z-x^3/y^2\) |
| \(x^\mu y^{-1}(x^3+y^3+xyz)\) | \(-1\) | \(z+x^2/y+y^2/x\) |

These are the values \(d=m_i=1\) allowed by Theorem B for complex exponents. A function \(z+f(x,y)\) with \(f\) homogeneous of degree one has \(\partial^2f\) of rank at most one, so its metric has rank at most two.

**Line arrangements** (three variables).

| family | parameter values with vanishing commutators |
|---|---|
| \((x+y+z)^\mu\,x\,y^bz^c\), nine choices of \((b,c)\) | \(\mu=0\) |
| \(x^\mu\,y(x+y)\,z(x+z)\), two triple points | none |
| \(C_9\,c_{12}^\mu\), \(C_9\,(xyz)^\mu\), \(C_9\,(c_{12}/xyz)^\mu\) | \(\mu=0\) |
| \((x^3-y^3)^\mu(y^3-z^3)(z^3-x^3)\) | \(\mu=1\) |
| \((x^3-y^3)^\mu(y^3-z^3)^2(z^3-x^3)^3\) | none |
| \(c_{12}\); \((xyz)^\mu\,c_{12}/xyz\) | none |
| \(A_3\) with weights \(a_ia_j\), \(a=(1,1,1,\mu)\), \((1,1,\mu,\mu)\), \((1,2,3,\mu)\) | \(\mu=0\), degenerate |
| \((xyz)^\mu\prod_{i<j}(x_i^r-x_j^r)\), \(r=2,4,6\) | none |
| \(H_3\), unit weights | curved |

Here \(c_{12}=xyz\,(27x^3y^3z^3-(x^3+y^3+z^3)^3)\) is the product of the twelve lines of the Hesse arrangement. The rows with \(r=2,4,6\) contain the reflection arrangements \(A_3,B_3\), \(G(4,4,3),G(4,2,3)\), \(G(6,6,3),G(6,2,3)\) at \(\mu=0,1\). The arrangement \(H_3\) is computed over \(\mathbb Q(\sqrt5)\) and \(C_9\) with unequal weights over \(\mathbb Q(\sqrt{-3})\).

**Four variables.** \(C_9(x_1,x_2,x_3)\,x_4^\mu\) and \((x_1^2+x_2^2)^\mu(x_3^2+x_4^2)\) are flat for every \(\mu\). The pencils \(x_1x_2x_3x_4+t\sum x_i^4\), \((x_1^2+x_2^2)(x_3^2+x_4^2)+t\,x_1x_2x_3x_4\) and \((x_1^2+x_2^2)(x_3^2+x_4^2)+t(x_1^4+x_4^4)\) are flat only at \(t=0\), and \((x_1+x_2+x_3+x_4)^\mu x_1x_2x_3x_4\) only at \(\mu=0\). The families \((x_1x_2x_3x_4)^\mu\prod_{i<j}(x_i^r-x_j^r)\), \(r=2,3\), have no flat member; they contain the arrangements \(D_4\), \(B_4\) and the eighteen hyperplanes of \(G(3,3,4)\).

**Norm forms.** For \(\mathbb Q[x]/(f)\) with \(r\) real and \(s\) complex places the norm form is a product of \(n=r+2s\) independent linear forms over \(\mathbb C\). Its metric is flat of signature \((r+s,s)\), and \(\partial^2N\) has signature \((s+1,r+s-1)\) on \(N>0\). The program confirms both signatures at a rational point for eleven algebras of degree two to five, among them \(x^3-3\) with \((2,1)\) and \((2,1)\), and \(x^4+1\) with \((2,2)\) and \((3,1)\).

## Conjecture and open problems

**Conjecture.** A ternary form with \(\det g\not\equiv0\) has a flat logarithmic Hessian metric if and only if, in some linear coordinates, it is \(x^aB(y,z)\) or a constant multiple of a power of \(C_9\).

By Theorem B this is a statement on weighted line arrangements. It is the logarithmic counterpart of Question 6.2 of [Totaro](https://arxiv.org/abs/math/0401381), which concerns forms with flat Hessian metric \(\partial^2N\), the family \(\alpha(x,y)+\beta(z)\) and the Maschke sextic \(C_6\).

1. Prove or refute the conjecture. Proposition D and the vanishing of the higher coefficients of the curvature along each line are the available conditions.
2. Remove the semisimplicity hypothesis from Theorem A for \(n\ge4\).
3. Is every form in \(n\ge4\) variables with flat \(g\) a product, in disjoint groups of at most three variables, of powers of linear forms, binary forms and copies of \(C_9\)? Proposition C reduces the question for arrangements to their restrictions.
4. Is the deviation \(R-1\) at a line of order two exactly when the residue condition holds there? The table above shows one instance of each rate.

## Literature and scope

The associativity criterion for flatness is Proposition 5.10 of [Dubrovin](https://arxiv.org/abs/math/0307374), and [Ferapontov](https://arxiv.org/abs/math/0205248) shows that hypersurfaces with flat centroaffine metric are governed by the associativity equations. [Totaro](https://arxiv.org/abs/math/0401381) proves the curvature formula used above, notes in Section 6 that for an irreducible ternary form the only possible constant curvature is the value \(-d^2/4\) of a flat Hessian metric, and poses Question 6.2. That note implies that a ternary form with flat logarithmic Hessian metric is reducible; Theorem B sharpens it to linear factors, with a proof that does not use the curvature formula.

Theorem A, Theorem B, Propositions C and D and the survey were derived here. They were not found in the passages of the three papers listed in the companion folder. Two web searches, on flat centroaffine level sets of homogeneous polynomials and on logarithmic potentials of hyperplane arrangements, and a partial reading of arXiv:2309.04334 and arXiv:2409.00835 found no equivalent statement. No further search was made, and the literature on \(\vee\)-systems and on Dunkl connections of arrangements was not examined.

## Replay

The program uses the Python standard library only, with exact rational arithmetic and exact arithmetic in \(\mathbb Q(\sqrt{-3})\), \(\mathbb Q(\sqrt{-1})\) and \(\mathbb Q(\sqrt5)\), and takes about 5 s on a laptop. Its assertions cover every entry of the tables above: the roots and cofactors of the gcd for each family, the degenerate roots, the number of nonzero commutator entries for the arrangements over quadratic fields, the polynomial identity for \((xz-y^2)^mx^k\) on an \(18\times18\) grid, the approach to the limits, the signatures of the norm forms, and the agreement of the two forms of the residue condition. It ends with `all checks passed`.

~~~sh
python3 -B ch32-flat-log-hessian-classification.py
~~~
