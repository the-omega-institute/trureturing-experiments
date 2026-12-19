# Finite differences of the compact matched ratio

Use the expanding LRS Bianchi I model and bare minimally coupled null matching. Count every nonzero signed lattice entry in the unweighted Euclidean sphere of real radius \(R\) once. Match each ray to \(J^2(k^t)^2/v^2\), and form \(P_R=S_R^{\rm ray}/S_R^N\), with the unit longitudinal reference evaluated at the same slice as the oblique ray. See [the borderline experiment](oblique-borderline.md).

## Fixed preparation and exact slices

Take \(R\ge\max(256,R_0)\), with \(R_0\) from the compact remainder for this family, and \(p=\ell R\in[1,2]\). Fix \(S=v_*=a_*=\hbar=P_\perp=1\), \(\kappa=1/2\), \(A=3\), \(\mu=0\), \(p_\perp=(1,0)\), \(a=1/4\), the label interval \(K=[1,2]\), and the Hankel band \(B=[1/2,2]\). For each \(p\) set \(\ell=p/R\), \(\nu=1-3\ell/2\), \(L=1/\nu\), and \(J=+\sqrt{4(L^2-1)/3}\). Then \(\kappa J^2/[L(L+S)]=\ell\). See [the compact remainder](oblique-compact-remainder.md).

At every charge use the same instantaneous oscillator prescription at the fixed preparation volume \(x=v/v_*=1\). The data for each mode are \((u,u')=(1,-\mathrm i w_*)/\sqrt{2w_*}\), \(w_*=\sqrt{q(1)}\), with \(q\) and the derivative in oscillator time \(T\) as in the borderline experiment. The normalization and prescription are fixed. The mode frequency and preparation proper time can depend on charge. At each charge use the same prepared state for both rays and all slices and affine endpoints.

With \(A_R(x)=R x^\ell/\ell\), write \(x(D)=(\ell D/R)^{1/\ell}\), \(x_1=x(1)\), \(x_+=x(R^{1/4})\), and \(\lambda=c^2/L\). Set \(x_c=x(1/\lambda)\) and choose the positive longitudinal ray momentum \(m=P_\perp\beta(x_c)\). Here \(\beta=(v_*/c^3)x^\nu f^{-3}\) as in the borderline experiment. Thus \(z(x_c)=P_\perp\beta(x_c)/m=1\) and \(b_c=\lambda A_R(x_c)=1\) for each charge. The ray momentum \(m\) varies with \(p\) according to this rule. Use the affine origin \(\xi(0)=0\). For each charge, evaluate the matched ratio at the exact inverse of \(\zeta_R(x)=\xi(x)/\xi(x_c)\) at a common label \(\zeta\in K\).

To verify the exact slow-window inclusion, use \(0<\ell\le 1/12\), \(7/8\le\nu\le1\), \(L\ge1\) and \(1\le g\le3/2\) on \(0<x\le1\), hence \(1\le f=g^\nu\le3/2\). It follows that \(7/18\le\lambda=\nu/f(1)^2\le1\) and \(1\le A_R(x_c)\le18/7<4\le R^{1/4}\). Therefore \(x_1\le x_c\le x_+<1\) and \(0<m\le P_\perp\beta(x_+)\) by the strict increase of \(\beta\). Positivity of the affine measure gives \(\zeta_R(x_1)\le1\). For the other end, put \(\tau_+=x_+/x_c=(R^{1/4}\lambda)^{1/\ell}\ge(14/9)^{12}>64\). Substitute \(x=x_c u\) in the exact affine integral for the numerator and denominator of \(\zeta_R(x_+)\). After cancelling the common prefactor, the denominator integral is at most \(1/d\), where \(d=2-\ell\), since \((L/y)f^{-2}\le1\) and \(W(z)=\sqrt{1+z^2}\ge1\). For \(1\le u\le \tau_+\), the monotonicity of \(f\) gives \(z(x_cu)=u^\nu[f(x_c)/f(x_cu)]^3\le u\), hence \(W(z(x_cu))\le2u\). Also \((L/y)f^{-2}\ge2/9\) and \(u^{d-2}\ge u^{-1/2}\). Integrating over this interval yields
\[
\zeta_R(x_+)\ge \frac{2d}{9}(\sqrt{\tau_+}-1)\ge\frac{161}{54}>2 .
\]
The two inverse slices at any shared label lie in their respective exact slow windows.

## Finite-\(R\) comparison

Write \(i=I(1)/\pi\), \(i_L=I_L(1)/\pi\) using the Hankel integrals of the borderline experiment, and \(w_0=1-[1+(\sqrt2-1)\zeta]^{-2}\). Use the R140 endpoint error budget with the instantaneous reference \((\eta,b_*)=(p,1)\) at each charge. In this specialization its budget before the common factor \(C\) is
\[
e_R(p)=\frac{p}{1+p}
  \big[R^{-1+\alpha}\log^2(2+R)+\ell+x_+^{2/3}\big]
  +\frac{p}{(1+p)^2}R^{-1/5},
\qquad \alpha=\frac{\ell}{1-\ell/2}.
\]
Here \(\ell\), \(x_+\) and \(\alpha\) are evaluated separately at the two endpoint charges. \(C\) and \(R_0\) are shared over this fixed family.

For \(1\le p_1<p_2\le2\), with the same \(R\) and \(\zeta\), let \(h=p_2-p_1\) and \(E=C[e_R(p_1)+e_R(p_2)]\). The profile \(P_*(p,\zeta)=1-pw_0 i_L/(1+p\,i)\) gives
\[
P_*(p_2,\zeta)-P_*(p_1,\zeta)=-\frac{h\,w_0 i_L}{(1+p_1 i)(1+p_2 i)}.
\]
The finite difference is \(-\frac{h\,w_0 i_L}{(1+p_1 i)(1+p_2 i)}\) plus the difference of the two residuals. Applying the R140 endpoint bounds and the triangle inequality gives
\[
-\frac{h\,w_0 i_L}{(1+p_1 i)(1+p_2 i)}-E\le P_R(p_2,\zeta)-P_R(p_1,\zeta)\le -\frac{h\,w_0 i_L}{(1+p_1 i)(1+p_2 i)}+E.
\]
The exact separation condition for strict decrease certified by these endpoint budgets is **\(\frac{h\,w_0 i_L}{(1+p_1 i)(1+p_2 i)}>E\)**. At equality the bound certifies nonincrease. For residuals constrained only by their two budgets, opposite signs attain the upper bound.

The coefficient bounds \(1/3<i_L\le i<10\) follow from the retained kernels. For the upper bound use \(V=\sqrt{\pi z/2}\,e^{-\mathrm i\pi/4}H_0^{(2)}(z)\) and \(Q=1+1/(4z^2)\). Then \(V''+QV=0\). For \(U=|V'|^2+Q|V|^2\), the derivative \((U/Q)'=-Q'|V'|^2/Q^2\ge0\) and the traveling asymptotics give \(U/Q\to2\), so \(U(1)\le5/2\). Using \(H_1^{(2)}=-(H_0^{(2)})'\), at \(z=1\) the kernel is \(F(1)=(\pi/2)[U(1)-\operatorname{Re}(V'(1)\overline{V(1)})]\le15\pi/8\). Since \(F\) is increasing, \(i\le(4/3)F(1)\le5\pi/2<10\). The alternating order-zero series yields \(J_0(z)\ge1-z^2/4\ge3/4\) on \([0,1]\). Integrating \(F_L(z)\ge(\pi^2/4)z^2(3/4)^2\) against \(2(1-z^2)\) gives \(i_L\ge3\pi^2/80>1/3\). The nonnegative squared kernels give \(i_L\le i\). See [the slow Hankel experiment](slow-hankel.md).

Together with \(1/2\le w_0\le1\) these bounds give \(h/2646\le \frac{h\,w_0 i_L}{(1+p_1 i)(1+p_2 i)}\le h/4\), where the upper bound uses \(i/(1+i)^2\le1/4\). In particular,
\[
-\frac h4-E\le P_R(p_2,\zeta)-P_R(p_1,\zeta)\le-\frac h{2646}+E .
\]
In particular, using R141's evaluated endpoint budgets, the sufficient separation \(h\ge76\cdot2646\,C R^{-1/5}\) gives \(P_R(p_2,\zeta)-P_R(p_1,\zeta)\le-h/5292\) throughout \(K\). Every fixed positive separation satisfies this condition at sufficiently large common \(R\). The endpoint budgets leave the finite-\(R\) derivative and strict sign at finer separations undetermined. The constants \(C\) and \(R_0\) retain their inherited dependence on the fixed family.

## Replay

Run `python3 -IB oblique-compact-monotonicity-check.py` and compare its output with `oblique-compact-monotonicity-check.txt`. This adaptation of the R141 arithmetic replay checks the charge mapping, the explicit inclusion and slope constants, the profile difference and signed endpoint perturbations.
