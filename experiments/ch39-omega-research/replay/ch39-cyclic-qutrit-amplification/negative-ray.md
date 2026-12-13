# Sharp negative cyclic slope at rank three

For the fixed cyclic ray \(K=-uP_{\rm cyc}\), \(u\ge0\), in the calibrated \(XY,YZ,ZX\) model, the sharp sector slope on complex tests of rank at most three is \(\lambda_*=1+\sqrt2/2\). The minimum normalized Choi pairing over Frobenius-unit tests of rank at most three is \((1-4u\lambda_*)/16\). Three-dimensional amplification is positive exactly for \(0\le u\le(2-\sqrt2)/4\).

## Sector pairing and adjoint support

Let \(F=E_{00}\), \(T=I-F\), and use the Frobenius inner product \(\langle X,Y\rangle=\operatorname{tr}(X^*Y)\), linear in \(Y\). For a sector matrix \(A\) put
\[
n=\|FA\|_F^2,\quad m=\|TA\|_F^2,\quad
a=A_{00},\quad z=\operatorname{tr}(TA),\quad
\sigma=\sum_{j=1}^3|A_{0j}+A_{j0}|^2.
\]
Let \(\Pi_{\rm sk}\) be the orthogonal projection onto the transpose-antisymmetric triplet matrices, with orthonormal basis \(X_{ij}=(E_{ij}-E_{ji})/\sqrt2\), \(1\le i<j\le3\). The sign-reversed sector square completion is
\[
Q(A)=-\tfrac12\operatorname{Re}\langle\operatorname{vec}A,\mathrm{sector2}\operatorname{vec}A\rangle
=\tfrac32|a|^2+\operatorname{Re}(\bar a z)-\tfrac12|z|^2
+\|\Pi_{\rm sk}TA\|_F^2-\tfrac12\sigma.
\tag{1}
\]

Extend \((\ker A)^\perp\) to a three-dimensional subspace and take its orthogonal projection \(P=I-qq^*\), \(\|q\|=1\). This covers all ranks from zero through three. Put \(v=Tq\) and \(\tau=P_{00}=\|v\|^2\in[0,1]\). Since \(A=AP\), the test \(FP\) gives \(|a|^2\le\tau n\) by Cauchy–Schwarz. Set \(C=TA\), \(H=TP\). Then \(z=\langle H,C\rangle\) and \(\|H\|_F^2=3-\tau\).

## Joint trace and skew bound

On the Hilbert space of matrices \(C=TC=CP\), define \(Je_{ij}=X_{ij}P\). Right multiplication by \(P\) is an orthogonal projection, so \(J\) is a contraction and \(\|J^*C\|^2=\|\Pi_{\rm sk}C\|_F^2\). For \(\lambda>1\), let \(D=\lambda I-JJ^*\succ0\) and \(h=\langle H,D^{-1}H\rangle>0\). Weighted Cauchy–Schwarz gives
\[
\lambda m-\|\Pi_{\rm sk} C\|_F^2\ge |z|^2/h.
\tag{2}
\]

A real orthogonal triplet change of coordinates sends the span of \(\operatorname{Re}v,\operatorname{Im}v\) into the \(1,2\) plane. Conjugation by \(1\oplus O\) preserves (1) and the support identities. In these coordinates the triplet block of \(S=TPT\) is \(I_3-vv^*\) with \(v_3=0\). The Gram entries of \(J\) are \(\operatorname{tr}(X_{ij}^*X_{kl}S)\). The \(12\) direction is orthogonal to the \(13,23\) directions because the relevant products have their sole entry between site \(3\) and sites \(1,2\). Its Gram diagonal is \(\alpha=1-\tau/2\). Likewise \(\langle X_{ij}P,H\rangle=\operatorname{tr}(X_{ij}^*S)\) vanishes for \(ij=13,23\). Writing \(g=\langle X_{12}P,H\rangle\), one has
\[
|g|^2=2\bigl(\operatorname{Im}(\bar v_1v_2)\bigr)^2
=\tfrac12(\tau^2-|v^{\mathsf T}v|^2)\le\tfrac12\tau^2.
\]
Thus \(H\) splits into its component along \(X_{12}P\), where \(JJ^*\) acts by \(\alpha\), and a component in \(\ker J^*\). The first component has squared norm \(|g|^2/\alpha\), so
\[
h=\frac{3-\tau}{\lambda}+\frac{|g|^2}{\lambda(\lambda-1+\tau/2)}.
\tag{3}
\]

The function \(\tau^2/(\lambda-1+\tau/2)\) is increasing on \([0,1]\), with derivative \(\tau(2(\lambda-1)+\tau/2)/(\lambda-1+\tau/2)^2\). Therefore \(h\le h_*+(1-\tau)/\lambda\), where \(h_*=1/(\lambda-1/2)+1/\lambda\). Inserting (2) in the deficit of (1) and completing the square in \(z\) gives
\[
\lambda(n+m)-Q(A)\ge \lambda n-\bigl(\tfrac32+f(h)\bigr)|a|^2,\qquad
f(h)=\frac{h}{2(h+2)}.
\]
For \(\lambda=\lambda_*\) one has \(h_*=\sqrt2\) and \(\tfrac32+f(h_*)=\lambda_*\). The function \(f\) is increasing with \(f'(h)\le1/4\) for \(h\ge0\). Using the singlet support bound yields
\[
\lambda_*(n+m)-Q(A)
\ge (1-\tau)\left(\lambda_*-\frac{\tau}{4\lambda_*}\right)n\ge0 .
\]
The argument keeps the full triplet-row energy \(m\), including the singlet column, and applies to nonnormal tests.

## Exact witnesses and transport

Write \(r=\sqrt2\) and \(w_\pm=(e_1\pm i e_2)/\sqrt2\). The two matrices
\[
A_\pm=(1+r)F+(2-r)w_\pm w_\pm^*+(r-1)E_{33}
\]
have rank three since the three projections are orthogonal and the coefficients are positive. Their kernels are the lines spanned by \(w_\mp\). On the family \(aF+bw_\pm w_\pm^*+cE_{33}\) with real coefficients, \(z=b+c\), \(\sigma=0\), and \(\|\Pi_{\rm sk}TA\|_F^2=b^2/2\). Hence
\[
\|A_\pm\|_F^2=12-4r,\qquad Q(A_\pm)=8+2r=\lambda_*\|A_\pm\|_F^2 .
\]
The Gaussian-rational witnesses given by \((a,b,c)=(12,3,2)\) have rank three, squared norm \(157\), and \(Q=268\). Their slope \(268/157\) exceeds the rank-two optimum \((3+\sqrt{13})/4\).

For either calibrated orientation \(c\), the physical unit test is \(\mathrm{unitFrame}(c) A_\pm\mathrm{unitFrame}(c)^*/\sqrt{12-4r}\). At \(t=-u\), normalized-rank transport gives \(\|A\|_F^2/16-uQ(A)/4\) for an unnormalized test. The bound and either witness give the exact unit-norm floor. The all-PSD-input rank-test equivalence at \(k=3\) yields the amplification cutoff.

## Independent scalar relaxation

The rank-two estimates \(|a|^2\le\tau n\), \(|z|^2\le km\), \(s\le km\), where \(s=2\|\Pi_{\rm sk}C\|_F^2\), extend with \(k=3-\tau\). For the skew estimate use the triplet matrix \(K_{ij}=A_{ij}-A_{ji}\), zero off that block. The rank-two Gram identity \(K^*K=sT-pp^*\), \(p=(0,-K_{23},K_{13},-K_{12})\), gives \(\|KP\|_F^2\le ks\). Also \(\langle KP,C\rangle=s\), so Cauchy–Schwarz gives \(s\le km\), with the case \(s=0\) immediate.

The scalar relaxation that drops the mixed penalty and uses those independent constraints has exact optimum \(L=(3+\sqrt{17})/4\). In fact for \(x=L\), its deficit after maximizing the skew and the trace cross terms is bounded below by
\[
(x-\tfrac32\tau)n-\sqrt{\tau n}|z|+\frac{x}{k}|z|^2,
\]
using \((x-k/2)m\ge(x-k/2)|z|^2/k\). This quadratic is nonnegative because
\[
4x(x-\tfrac32\tau)-\tau k=(1-\tau)(6x+2-\tau)\ge0.
\]
The tuple \(\tau=1,\ a=2L,\ n=4L^2,\ z=2,\ m=2,\ s=4\) attains \(L\) in the relaxation. In a genuine matrix, trace saturation at \(\tau=1\) forces \(C=\beta H\), \(m=2|\beta|^2\), and \(s=2|\beta|^2|g|^2\le m/2\). The relaxed tuple requires \(s=2m\). Equation (3) retains the coupling and yields the strict improvement \(\lambda_*<L\), since \(4\lambda_*^2-6\lambda_*-2=\sqrt2-2<0\). Also \(\lambda_*^2=3/2+\sqrt2<3\), so the bound improves on the full-cone slope \(\sqrt3\) from the unconstrained singlet–trace block.

## Verification scope

The proof uses the supplied r439 rank-two adjoint-support audit and the local CyclicChoiModel.lean sector and transport identities. Their paths and hashes are recorded in the result envelope. The witness and scalar arithmetic replay is python3 verify.py. The rank-three proof is mathematical, with an exact arithmetic replay of its constants.

For a prescribed complex right-kernel line, the sharp pairing depends on the relative singlet–triplet phase. The characteristic polynomial and exact witnesses give a criterion for every such line. [Prescribed right-kernel formula and replay](negative-phase.md)
