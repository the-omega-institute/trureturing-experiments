# Scalar and heavy-vector weak-doublet quadratic response

At the six original actual zeta zeros, the specified five-term locking action and fundamental portal yield a positive bosonic one-loop coefficient of $h^\dagger h$ at the fixed color–weak locking background and subtraction scale $\mu=v$. With canonical kinetic terms and the Landau-gauge $\overline{\mathrm{MS}}$ effective potential, the coefficient in units of the locking scale squared is

$$
 \frac{\Delta_S}{v^2}=0.922122276183595\ldots,\qquad
 \frac{\Delta_V}{v^2}\simeq0.436058866171001,\qquad
 1.35818114235459<\frac{\Delta_S+\Delta_V}{v^2}<1.35818114235460.
$$

The evidence comprises a conditional written derivation, a reconstruction of the two integer Hessian blocks with exact trace moments, and directed Arb interval evaluations. The chosen sextic coefficients, portal and equal high gauge couplings are inherited from the fixed continuum benchmark. The original calibration uses measured gauge inputs at 1 TeV and the cubic 19-site shell response. The replay uses all six specified actual zeros and introduces no additional fit. [Fixed action and normalization][action] · [Spectrum census][spectrum] · [Independent published vector contribution][vector]

## Canonical scalar Hessian

Let $E=\wedge^2\mathbb C^5$, $P=\Pi_{\wedge^2 C}$, $Q=I-P$, and $K_k u=u\wedge e_k$. The locking fields are two complex matrices $X,Y\colon E\to\mathbb C^{10}$. Set $T=\sum K_k^\dagger X^\dagger X K_k$, $x=h^\dagger h$, and choose a unit weak vector $e\in W$, so $h=\sqrt x\,e$. At the locking vacuum $X=vP,Y=vQ$ we have $T=2v^2\Pi_C$. The portal is exactly

$$
 V_h=\tfrac12h^\dagger T h=\tfrac12\sum_k\|XK_k h\|^2.
$$

Its residuals vanish along the weak branch because $PK_k e=0$. The five locking terms are nonnegative and vanish there as well. Hence the entire branch consists of classical minima and the locking displacement induced by the weak field vanishes. The portal has zero locking gradient there, including the gradient of its weak quadratic coefficient. A one-loop shift of the locking vacuum consequently contributes to the weak potential at higher loop order, provided the shift is treated within a perturbative expansion about the classical trough.

Use $v=1$ in dimensionless matrices. For a fluctuation denoted $(U,Z,H)$, the physical complex variations are $(U,Z,H)/\sqrt2$, with the real and imaginary parts of $(U,Z,H)$ the canonical real fields. Equivalently a homogeneous quadratic potential is $\tfrac12\phi^\mathsf{T}M^2\phi$. At unit $v$, put

$$
 D=P U+U^\dagger P,\qquad dT=\sum K_k^\dagger D K_k.
$$

The locking Jacobian $J$ consists of the realified linearizations of the five square residuals

$$
 D+Z^\dagger Q+QZ,\quad UQ+PZ^\dagger,\quad
 U^\dagger Q+PZ,\quad\operatorname{tr} D,\quad
 UK_k(2\Pi_C-2I)+PK_kdT.
$$

The last residual follows from $v^{-2}\operatorname{tr}[T(T-2v^2I)^2]$ written as a sum of norms. With the specified coefficients and real fields the locking Hessian is $A=J^\mathsf{T}J$, of size $400\times400$. Put $L(U,Z)=(UK_k e)_k$, $R(H)=(PK_k H)_k$. Writing $t=\sqrt{x}/v$, the exact scalar quadratic form at this background has Hessian

$$
 \frac{M_S^2(t)}{v^2}=
 \begin{pmatrix}
 A+t^2B&tC_1\\
 tC_1^\mathsf{T}&D_h
 \end{pmatrix},\qquad
 B=\tfrac12 L^\mathsf{T}L,\quad
 C_1=\tfrac12 L^\mathsf{T}R,\quad
 D_h=\tfrac12 R^\mathsf{T}R=I_6\oplus0_4 .
$$

Here $C_1$ denotes a mixing matrix and $C$ in the definition of $P$ denotes the color plane. Each realification has 200 locking and five fundamental coordinates. The factor of one half in $B,C_1,D_h$ comes from the portal coefficient and the canonical real mass convention.

The four weak columns of $C_1$ vanish. For the six color columns $R^\mathsf{T}R=2I_6$. Therefore the Schur complement after eliminating the color fluctuations is $A+t^2(B-C_1C_1^\mathsf{T})$. The residual projection implies $B-C_1C_1^\mathsf{T}\succeq0$. The exact integer check below establishes that it annihilates every vector in $\ker A$. The kernel of the full Hessian thus has dimension $112+4=116$ along the whole branch. At $h=0$, the 112 locking zero directions comprise 111 gauge orbit directions and a singlet phase. The six color components are massive at $v$, while four weak components are massless. At nonzero weak background the broken gauge orbit has dimension 114, leaving the weak radial and common phase moduli. The scalar determinant is taken before elimination of the color partner.

## Trace moments and the cross-Hessian divided difference

Let $\Pi_s$ be the spectral projector of $A$ for eigenvalue $s$. Define $b_s=\operatorname{tr}(\Pi_s B)$ and $c_s=\operatorname{tr}(C_1^\mathsf{T}\Pi_s C_1)$. The replay constructs $J,L,R$ from integer wedge entries. It checks the annihilating polynomial

$$
 s(s-2)(s-4)(s-6)(s-10)(s-12)(s-48)(s^2-10s+12)
$$

on each real and imaginary $200\times200$ Gram matrix over the integers. Its eight positive roots and zero are distinct. Nine exact moments $\operatorname{tr}(A^k),\operatorname{tr}(A^kB),\operatorname{tr}(C_1^\mathsf{T}A^kC_1)$, $k=0,\ldots,8$, determine the three lists of spectral weights by a Vandermonde system. The conjugate pair is represented by the sum of weights and $\sqrt{13}$ times their difference. This gives a rational linear system and separately determines both roots. Multiplying the polynomial with the leading $s$ removed by $B-C_1C_1^\mathsf{T}$ gives zero exactly, proving the kernel claim.

| $s$ | Multiplicity | $b_s$ | $c_s$ |
|---|---:|---:|---:|
| 0 | 112 | $3/2$ | $3/2$ |
| 2 | 66 | $3/10$ | 0 |
| 4 | 49 | 0 | 0 |
| $5-\sqrt{13}$ | 24 | $3-6\sqrt{13}/13$ | 0 |
| $5+\sqrt{13}$ | 24 | $3+6\sqrt{13}/13$ | 0 |
| 6 | 96 | $45/2$ | $3/2$ |
| 10 | 14 | 7 | 0 |
| 12 | 14 | $27/10$ | 0 |
| 48 | 1 | 0 | 0 |

Write $r=\mu/v$, $F(s)=s^2(\log(s/r^2)-3/2)$ and $f(s)=F'(s)/2=s(\log(s/r^2)-1)$, both continuously extended at zero. The scalar potential is $v^4\operatorname{tr}F(M_S^2/v^2)/(64\pi^2)$. Its derivative in $x=v^2t^2$ includes a term linear in $B$ and the second-order shift from the off-diagonal $tC_1$. In a locking eigenspace the sum of these second-order eigenvalue shifts is $b_s+c_s/(s-1)$. In the color eigenspace the sum is $-\sum c_s/(s-1)$. All $s$ are distinct from the color eigenvalue 1. Degenerate eigenspaces use the trace of their restricted perturbation, which is independent of the choice of basis. The resulting coefficient is

$$
 \boxed{\frac{\Delta_S}{v^2}=
 \frac1{32\pi^2}\sum_s
 \left[b_sf(s)+c_s\frac{f(s)-f(1)}{s-1}\right]}.
$$

The divided difference is finite at zero. In particular $c_0=3/2$ contributes through the shift of the massive color eigenvalues even though $f(0)=0$. Dropping this cross-Hessian term would omit part of the quadratic coefficient. The $s=6$ mixing has the opposite finite contribution at $r=1$. Their sum at $r=1$ equals $((9/5)\log6-3)/(32\pi^2)\simeq0.00071294348366$. The direct part is $0.92140933269993\ldots$. The exact logarithmic moment is

$$
 \sum_s(s b_s+c_s)=280+3=283,\qquad
 \frac{\partial(\Delta_S/v^2)}{\partial\log r}=-\frac{283}{16\pi^2}.
$$

## Gauge-vector determinant

For canonically normalized Hermitian $SU(5)$ generators with $\operatorname{tr}t_at_b=\delta_{ab}/2$, the fundamental kinetic term gives a source-block Hessian insertion $xg_5^2 D_V$, with $(D_V)_{ab}=e^\dagger\{t_a,t_b\}e$. The replay constructs the normalized 24 generators directly. It checks their Gram matrix, the traces $9/5$ in the unbroken source space and $3$ in the mixed source space, and $\operatorname{tr}D_V^2=66/25$.

For $a=3g_5^2,b=g_{10}^2,d=\sqrt{(a-b)^2+4g_5^2g_{10}^2}$, the locking blocks are $\left(\begin{smallmatrix}a&-\sigma g_5g_{10}\\-\sigma g_5g_{10}&b\end{smallmatrix}\right)$ with $\sigma=\sqrt3,1$. These follow from the exterior-square lift and its block-diagonal projection at $P,Q$. A mixed source root has diagonal projection on just one of its three lifted transitions, whereas an unbroken generator retains all of its lift. The pure target complement has dimension 75. The source weights of the massive eigenprojectors are obtained by the spectral polynomial $(M-\lambda_{\rm other} I)/(\lambda-\lambda_{\rm other})$.

| $M^2/v^2$ | Multiplicity | Source weight | Contraction before projection |
|---|---:|---:|---:|
| $a+b$ | 12 | $a/(a+b)$ | $9/5$ |
| $(a+b+d)/2$ | 12 | $(1+(a-b)/d)/2$ | 3 |
| $(a+b-d)/2$ | 12 | $(1-(a-b)/d)/2$ | 3 |
| $b$ | 75 | 0 | 0 |
| 0 | 12 | $b/(a+b)$ | $9/5$ |

The Landau-gauge one-loop vector term has weight 3 and subtraction constant $5/6$. The ghost and gauge-fixing longitudinal contributions vanish in this homogeneous-background limit. The scalar determinant above contains the Landau-gauge Goldstones. The spectral trace derivative at zero mass vanishes because $s\log s\to0$. Thus for the first three rows $(s_j,p_j,w_j)$,

$$
 \boxed{\frac{\Delta_V}{v^2}=
 \frac{3g_5^2}{32\pi^2}\sum_j w_j p_j s_j
       \left[\log(s_j/r^2)-\tfrac13\right]}.
$$

The multiplicities are already included in $w_j$. The first spectral moment $g_5^2\sum w_jp_js_j=(72/5)g_5^4$ follows from the source diagonal $a$ of each block. Hence the explicit slope is $-27g_5^4/(10\pi^2)$.

## Six fixed zero inputs

The phase $u=1-1/[2(\gamma_n^2+1/4)]$ at $\rho_n=1/2+i\gamma_n$ gives the pinned cubic shell response and thereby the existing matched $v,g_5,g_{10}$. The replay independently checks the 19-point graph and evaluates the prescribed matching separately for $n=11485,\ldots,11490$. For each, $g_5=g_{10}\simeq1.239280459242$ and $760578745020976<v/\mathrm{GeV}<760578745020977$. The table gives the dimensionless coefficients, rounded from the directed intervals. The certificate preserves the individual enclosures.

| Contribution | At $\mu=v/2$ | At $\mu=v$ | At $\mu=2v$ | Coefficient of $\log(\mu/v)$ |
|---|---:|---:|---:|---:|
| Scalar | 2.16432411710 | 0.92212227618 | -0.32007956473 | -1.79211843567 |
| Heavy vector | 0.88332692777 | 0.43605886617 | -0.01120919543 | -0.64527141442 |
| Sum | 3.04765104488 | 1.35818114235 | -0.33128876017 | -2.43738985010 |

The sum at $\mu=v$ lies between $7.856\times10^{29}$ and $7.858\times10^{29}\,\mathrm{GeV}^2$ for all six zeros. The isolated determinant sum vanishes at $\mu/v\simeq1.745825833799$ with fixed inputs. The explicit scale derivative must be compensated by the corresponding renormalized coefficients in a consistent matching calculation. Its zero supplies no scale-independent Higgs mass prediction. The coefficients above concern the prescribed one-loop truncation. [Original zero and shell inputs][cubic] · [Signed spectrum and benchmark mass inputs][spectrum]

## What the literal action determines about the quartic and electroweak minimum

At fixed classical $X,Y$, the displayed weak tree potential vanishes for all $x$. The locking potential and portal give the entire scalar Hessian displayed above, and minimal kinetic coupling gives the entire vector Hessian $M_V^2(0)+xg_5^2D_V$ with the insertion extended by zero to the target. These completely specify the scalar and vector one-loop functions on the trough.

The literal scalar determinant has a finite Taylor coefficient of $x^2$ near the origin because its zero eigenvalues are identically zero and its positive eigenvalues remain separated from zero. For example, an exact expression for that coefficient follows by putting $z$ on a contour enclosing the positive masses of $M_S^2(0)/v^2$, avoiding zero and the logarithm cut. Set $R_A=(zI-A)^{-1}$ and $E(z)=B+C_1(zI-D_h)^{-1}C_1^\mathsf{T}$. The Schur determinant formula expands $\log\det(zI-M_S^2(t)/v^2)$ with its $t^4$ coefficient $-\operatorname{tr}(R_A E R_A E)/2$. Integrating the logarithmic derivative against $F(z)$, and integrating by parts on the contour, gives the scalar $x^2$ coefficient

$$
 \frac{1}{128\pi^2}\frac{1}{2\pi i}
 \oint F'(z)\operatorname{tr}(R_A E R_A E)\,dz.
$$

This formula includes the heavy color partner and its mixing. The corresponding analytic heavy-vector quartic follows from the same trace derivative for $M_V^2/v^2$ with $y=x/v^2$ and linear insertion $yg_5^2D_V$, weight 3, and subtraction constant $5/6$. The present certificate evaluates the quadratic coefficient and exact explicit quartic logarithmic slope, leaving the finite analytic quartic as these trace expressions.

The light vector modes have squared masses $m_W^2=g_{\rm low}^2 x/2+O(x^2/v^2)$ (two) and $m_Z^2=(g_{\rm low}^2+g_Y^2)x/2+O(x^2/v^2)$ (one), with $g_Y^2=3g_{\rm low}^2/5$. Consequently the full potential contains an infrared term

$$
 \frac{3}{64\pi^2}
 \left[2(g_{\rm low}^2/2)^2+
       ((g_{\rm low}^2+g_Y^2)/2)^2\right]x^2\log(x/v^2).
$$

This term has a finite first derivative at $x=0^+$ and a divergent second derivative. A Wilson coefficient for the low-energy Higgs quartic requires subtracting the light determinant in the same matching scheme. At a broken stationary point with a nonflat scalar potential, Landau-gauge Goldstones can also make second derivatives infrared singular. Appropriate infrared treatment, such as consistent Goldstone resummation or self-energy matching, is required before interpreting a curvature as a mass. The identically zero tree modes of the literal trough cause no divergence in its quadratic response.

The explicit quartic scale dependence is already fixed at the level of the ultraviolet logarithms. For the scalar Hessian, the coefficient of $t^4$ in $\operatorname{tr}[(M_S^2/v^2)^2]$ is $\operatorname{tr} B^2=20$. For the vector Hessian it is $g_5^4\operatorname{tr}D_V^2=(66/25)g_5^4$. The total explicit log-scale derivative of the $x^2$ coefficient in the full bosonic potential is therefore

$$
 -\frac{20+3(66/25)g_5^4}{32\pi^2}\simeq-0.122475619432016 .
$$

This is the explicit one-loop logarithm at fixed inputs, including light vectors. The complete renormalization-group equations must also account for field and operator running.

Gauge and discrete symmetries allow independent local coefficients multiplying $h^\dagger h$, $(h^\dagger h)^2$, $(h^\dagger h)\operatorname{tr}(X^\dagger X)$, $(h^\dagger h)\operatorname{tr}(Y^\dagger Y)$ and additional contractions such as $h^\dagger T(Y)h$. Along the weak trough the nonzero logarithmic slopes explicitly require renormalization of quadratic and quartic terms. The sextic action is an effective field theory and its operator coefficients require a microscopic matching prescription. Setting renormalized coefficients to zero at some chosen scale is an additional boundary condition.

As a hypothetical extension, a tree term $+\lambda(h^\dagger h)^2$ leaves the $h=0$ spectrum unchanged but shifts the six color squared masses by $2\lambda x$ on the weak background, adding $12\lambda[\log(v^2/\mu^2)-1]/(32\pi^2)$ to $\Delta_S/v^2$. Its light contributions start at quartic order. This example uses no fitted value and is outside the literal benchmark. A finite Higgs mass term or other portals change the Hessians and may also cause a classical locking displacement. The optional singlet phase-fixing determinant belongs to a different action, with its coefficient to be specified. The bridge masses whose Yukawas depend only on $X,Y$ contribute no direct $h$-dependent determinant on the fixed branch. Additional Higgs Yukawas and their fermion determinants need their own microscopic coefficients.

With the literal tree coefficients at $\mu=v$ and just the calculated determinant, $x=0$ is locally stable in the weak direction at this order. There is no predicted small nonzero electroweak vacuum from that positive coefficient. In an effective theory $V=m^2x+\lambda x^2+\cdots$, a stable small broken minimum at leading order needs $m^2<0,\lambda>0$, giving $v_{\rm EW}^2=2x_{\min}=-m^2/\lambda$ and canonical radial tree curvature $2\lambda v_{\rm EW}^2$. A mass scale of order $100\,\mathrm{GeV}$ would require resolving a quadratic coefficient of order $10^4\,\mathrm{GeV}^2$ against the displayed $7.86\times10^{29}\,\mathrm{GeV}^2$. This is a hierarchy diagnostic, with no use of electroweak observables as fit inputs. Higher loops, running and complete matching must be controlled at the required accuracy.

The canonical normalization used here is the tree kinetic normalization. At the symmetric point the weak tree mass is zero, so a perturbative one-loop wave-function factor multiplying it gives zero at that order. A full electroweak determination requires the renormalized field normalization, vacuum conditions and matching of light and heavy fields. The off-shell potential and its curvature are gauge-dependent. With the convention that the inverse propagator is $p^2-m_0^2-\Sigma(p^2)$, a single canonically normalized scalar has $m_{\rm curv}^2=m_0^2+\Sigma(0)$ and a pole satisfying $m_{\rm pole}^2=m_{\rm curv}^2+\Sigma(m_{\rm pole}^2)-\Sigma(0)$, at a properly matched stationary point. Mixing requires the corresponding matrix equation. The physical pole requires consistent tadpoles, momentum-dependent self-energies and field normalization. [Effective potential conventions][martin] · [Nielsen identity and pole masses][pole]

## Scope of the four questions

Question 1 has a verified conditional fixed-input bosonic potential coefficient and explicit quadratic and quartic logarithms. The original coupled gauge-flow trial still leaves an additional gauge-matching projection of magnitude above $3.61752158$. The electroweak mass and quartic boundary data, full light and heavy matching, and microscopic derivation of the hierarchy remain open. Question 2 still needs the interacting chiral measure and unique three-family index. Question 3 still needs flavor and baryon-operator dynamics. Question 4 still needs the spin-two continuum limit and gravitational coefficients from the same action. [Coupled gauge-flow trial][flow] · [Original four questions][questions]

## Replay

Run `python3 -B replay.py` with Python 3.12, NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0. The script downloads four fixed public source files and checks their SHA-256 digests before using them. For an offline replay supply the same files with `--pins DIRECTORY`. It reconstructs the scalar moments independently of the source spectrum routine, verifies the vector generator traces, and evaluates the cubic matching at the six actual indexed zeros. [Reproducible source](replay.py) · [Arb certificate](certificate.json). The bounds cover arithmetic within the stated benchmark and perturbative prescription.

[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#L5102
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[vector]: https://github.com/the-omega-institute/trureturing-experiments/blob/6fcfbb4c4b64a41eb9421ddd207ad6bda2eff96c/experiments/ch39-omega-research/standalone/ch39-locking-vector-doublet-threshold/README.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[martin]: https://arxiv.org/abs/hep-ph/0111209
[pole]: https://arxiv.org/abs/hep-ph/9907254
