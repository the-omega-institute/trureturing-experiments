# Can the unit magnetic shell generate the three-copy bridge thresholds?

An isometric rank-three compression of each of \(H_{-4}\) and \(H_2\), followed by a square root and multiplication by a common mass unit, gives \(R=(|\det M_X|/|\det M_Y|)^{1/3}<26.17651\). The published cubic chord-weight branch of the \(SU(5)\times SU(10)\) one-loop matching requires \(R>21691.97\) at its central inputs. Actual bridge hypercharges give an exclusion as well. The bound is \(R<4.586\) if the two \(Y\) components share their masses and \(R_{\rm eff}<7.740\) for the effective ratio when they are split.

The evidence is a conditional analytic proof, exact rational spectral certificates, and directed Arb checks of the numerical inequalities. The shell bounds apply at every clock phase, including the phases of every actual Riemann zero, with the unpinned 19 sites, 135 unit edges, the original Berry transport on the 123 zero-clock edges, and arbitrary unitary factors on the other 12 edges. The use of \(\sqrt{H}\) to set physical masses is an additional hypothesis. [Fixed shell certificate and assumptions][shell] · [Fixed bridge spectrum and matching][bridge]

## Which charges enter the threshold?

In the published locking vacuum \(X=vP,\ Y=v(I-P)\), \(P\) projects onto \(\wedge^2 C\) for the color plane \(C\). The weak plane is \(W\). The three source Weyl multiplets \(S_a=(\wedge^2 5,1)_a\) pair with target duals \(T_{-a-1}\) through \(X\), and with \(T_{-a}\) through \(Y\), with \(a\) modulo three. The pairings are permutations, so their determinant moduli are products of three masses **per component of the gauge representation**. Representation dimensions enter through the Dynkin indices. The published one-loop equations use the same three masses for both components of \(Y\), because both are multiplied by \(y_a\). They set additional light–heavy mixing to zero.

The integer hypercharge \(6Y_{\rm SM}\) on the fundamental is \(\operatorname{diag}(-2,-2,-2,3,3)\). Exterior-square weights are pair sums. The two Weyl sides of a Dirac pair have opposite hypercharges, and the table uses the source side. These continuous charges are distinct from the external threefold charges that select the pairings.

| Space | Representation | \(6Y_{\rm SM}\) | Indices \((I_1,I_2,I_3)\) |
| --- | --- | ---: | --- |
| \(P\), color–color | \((\bar 3,1)_{-2/3}\) | \(-4\) | \(p=(4/5,0,1/2)\) |
| \(I-P\), color–weak | \((3,2)_{1/6}\) | \(+1\) | \(c=(1/10,3/2,1)\) |
| \(I-P\), weak–weak | \((1,1)_1\) | \(+6\) | \(e=(3/5,0,0)\) |

Here \(I_1=(3/5)\dim(R)Y_{\rm SM}^2\), and the two nonabelian indices use fundamental index \(1/2\). The \((\bar 3,1)_{1/3}\) charge \(+2\) occurs in the light \(\bar 5\). Substituting its shell spectrum for the three \(Y\) masses is a trial correspondence. Keeping the above index vectors in that trial tests a proposed source of mass values. Assigning the \(Y\) fields the light \(\bar 5\) charge would change the threshold calculation. [Source pairings and index calculation][pairs]

## Eliminate the common coupling and running scale

Use the published sextic locking potential, the Higgs color partner mass \(v\), the vector finite terms in \(\overline{\rm MS}\), and input \(g_i(1\,{\rm TeV})=(0.467453,0.63811,1.0583)\). Write \(A_i=4\pi/g_i(1\,{\rm TeV})^2\), \(b=(41/10,-19/6,-7)\), \(t=\log(v/1\,{\rm TeV})\), \(h=(0,2,3)\), and \(z=\log(\sqrt{2}g_{\rm low})\), with \(g_{\rm low}^{-2}=g_5^{-2}+3g_{10}^{-2}\). In units of \(2\pi A_i\), the source equation is
\[
 2\pi A_i=b_i t+\frac{8\pi^2}{g_{\rm low}^2}+S_i+V_i+F_i,
 \qquad V_i=V_{\mathrm{common}}+h_i(-7z/2+1/6).
\]
\(S_i\) is the published scalar threshold. If \(m_X,m_C,m_E\) are the respective three-copy geometric mean masses, then
\[
 F_i=4\left[p_i\log(v/m_X)+c_i\log(v/m_C)+e_i\log(v/m_E)\right].
\]
The factor \(4\) combines the Dirac coefficient \(4/3\) with three copies. The vector \(w=(5,3,-8)\) evaluates to \((0,-3,3)\) on \((p,c,e)\). Its fermion threshold vanishes for a common \(Y\) mean. Splitting the two means gives \(w\cdot F=12\log(m_C/m_E)\), so the old scale equation for \(t\) changes.

The vector \(L=(115,-333,218)\) annihilates both \((1,1,1)\) and \(b\), and evaluates to \((201,-270,69)\) on \((p,c,e)\). Also \(L\cdot h=-12\). Thus the scale-independent condition is
\[
 R_{\rm eff}=\frac{m_X m_E^{23/67}}{m_C^{90/67}},
 \qquad
 L\cdot F=-804\log R_{\rm eff},
 \qquad
 \log R_{\rm eff}=\frac{42z-2-L\cdot(2\pi A-S)}{804}.
\]
With a common \(Y\) mean \(m_C=m_E=m_Y\), this gives \(R_{\rm eff}=m_X/m_Y=R\). The right hand side is unchanged if the \(Y\) components are split but the specified gauge and boson contributions are retained at the same \(g_{\rm low}\). Passing this projection is necessary for all three equations.

The published cubic chord-weight response \(E_3(u)\) prescribes \(\epsilon=m_Y/m_X=E_3(u)\) for \(u\in[0,1]\). Its derivative is positive there and the exact rational value at \(1\) is below \(4.61\times10^{-5}\). The resulting lower bound is \(R>1/(4.61\times10^{-5})>21691.97\). This fixes the target on that branch, including its actual-zero samples, even if one tries to replace the mass prescription while retaining the branch's \(g_{\rm low}\) and boson thresholds. For the wider published one-loop range \(0.3\le g_{\rm low}\le1.5\), the published weaker bound \(R_{\rm eff}>1/(4.9\times10^{-5})\) already suffices. For instance, at \(g_{\rm low}=0.61\) with equal high-energy couplings and unsplit masses, the same central-input equations instead admit \(21680<R<21681\), with \(|x_a|\in(2.92,2.93)\) and all bridge masses above \(1\,{\rm TeV}\). [One-loop scalar and vector inputs][bridge] · [Cubic phase response at the fixed source][weighted]

## Bounds on the compressed masses

For each magnetic charge \(q\), let \(K_q\) be the shell Laplacian on the zero-clock edges and \(D_{\rm clk}\) the degree diagonal for the clock edges. Every clock edge contributes between zero and twice the squared endpoint norms. Tensoring the resulting scalar bounds with the identity in the color space yields
\[
 K_q\otimes I\preceq H_q\preceq(K_q+2D_{\rm clk})\otimes I .
\]
The fixed certificate supplies \(\lambda_{\max}(H_{-4})<23.32\) and \(\lambda_{\min}(H_2)>0.03403338\). For the physical \(Y\) charges the same graph gives the following strict bounds.

| \(q\) | Spectral lower bound | Spectral upper bound |
| ---: | ---: | ---: |
| \(+1\) | \(1.109\) | \(25.71\) |
| \(+6\) | \(0.301\) | \(23.40\) |

For \(+6\), cube the exact \(+2\) phase in \(\mathbb Q(\sqrt{-3})\). For \(+1\) on an edge with primitive pair \((a,b)\), put \(N=a^2+3b^2\) and \(s=10^8\). Replace the normalization denominator by \(\lfloor s\sqrt N\rfloor/s\), computed with an integer square root. The modulus of the phase error is less than \(1/\lfloor s\sqrt N\rfloor\le1/s\). If \(D_0\) counts the zero-clock edges at each vertex, the Hermitian matrix error lies between \(-D_0/s\) and \(D_0/s\) as quadratic forms, using \(2|x_i||x_j|\le |x_i|^2+|x_j|^2\) on each edge. The replay uses this diagonal allowance on both sides. Exact Schur elimination, with strictly positive real pivots, certifies the lower and upper comparisons. [Original edge construction][edges]

For any isometry \(J_q\) from \(\mathbb C^3\), \(J_q^*J_q=I\) preserves the spectral interval under compression. The three physical masses in the proposed prescription are \(s_m\) times the eigenvalues of \((J_q^*H_qJ_q)^{1/2}\), where \(s_m>0\) is a common physical mass unit. Their geometric mean lies in the same interval of square roots times \(s_m\). Unitary reordering, the pairings, and the choice of three-dimensional subspace leave this bound valid. The trial ratio therefore satisfies
\[
 R_{\rm trial}<B=\sqrt{\frac{23.32}{0.03403338}}<26.17651 .
\]
For a common \(Y\) mean constructed from both of its physical charges, the \(+1\) lower bound already gives \(R<\sqrt{23.32/1.109}<4.586\). For independent physical-charge spectra the split projection instead gives
\[
 R_{\rm eff}<\sqrt{\frac{23.32}{1.109}}
                 \left(\frac{23.40}{1.109}\right)^{23/134}
                 <7.740 .
\]
The common unit cancels in both cases. This latter inequality is a conditional test of independently assigned masses and the specified one-loop field content.

## Size of the missing contribution

For the trial pair on the cubic branch, the additional relative unit \(s_X/s_Y\) would have to exceed \(21691.97/B>828.68\). With the \(X\) masses fixed, a multiplicative correction would have to make the \(Y\) mass geometric mean less than \(0.001206738\) times its compressed-shell value. For uniform \(Y\)-sector mass-squared rescaling, the factor must be below \(1.456215\times 10^{-6}\). These are necessary inequalities and give no microscopic mechanism for the correction. The same cubic target requires relative unit factors greater than \(4730\) in the unsplit physical-charge test and \(2802\) in the split test when both \(Y\) means are scaled together.

If the mass trial is retained and an extra term is added to the one-loop matching at the same \(g_{\rm low}\) and boson inputs, its projection on \(L/201\) must be negative, with magnitude exceeding \(26.8793\) in units of \(2\pi\alpha_i^{-1}\), or \(4.2779\) in units of \(\alpha_i^{-1}\). This follows from \(4\log(21691.97/B)\). A universal shift of inverse couplings or a change to the running logarithm alone has zero projection.

The result excludes the specified mass prescription in one gauge-threshold subproblem of question 1. A derivation from the microscopic action would still have to give the representations, the heavy mass operator and its dimensionful normalization, the source of the relative hierarchy, and the full gauge and Higgs matching. The nonperturbative chiral construction, the light flavor and proton selection dynamics, and the gravitational continuum and vacuum-energy derivations in questions 2–4 lie outside this test. [Original four questions][questions]

## Replay

From the directory containing this note, run the checker with Python, NumPy, SymPy, and python-flint. It verifies the input file hashes and the original \((-4,2)\) rational certificate, recomputes the new exact pivots and group indices, and checks the numerical bounds with Arb.

~~~sh
python3 -B ch39-bridge-magnetic-mass.py
~~~

[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0ad5e756167bdccf9670916d32b80f50c5a932c/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E7%94%A8%E5%90%8C%E4%B8%80%E7%BB%84%E8%89%B2%E5%BC%B1%E7%9C%9F%E7%A9%BA%E8%B4%A8%E9%87%8F%E5%8C%B9%E9%85%8D%E4%B8%89%E6%94%AF%E4%BD%8E%E8%83%BD%E8%80%A6%E5%90%88
[pairs]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0ad5e756167bdccf9670916d32b80f50c5a932c/experiments/ch39-omega-research/replay/ch39-three-family-locking-masses.py
[weighted]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0ad5e756167bdccf9670916d32b80f50c5a932c/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/8d55834530d485526cdda963bcd9c26ab7b2b307/experiments/ch39-omega-research/replay/%E4%B8%8E%E9%92%9F%E6%97%A0%E5%85%B3%E7%9A%84%E5%8D%81%E4%B9%9D%E7%AB%99%E5%8E%9F%E5%A3%B3%E8%B0%B1%E5%AE%BD%E4%B8%8A%E7%95%8C.md#%E5%8D%95%E4%BD%8D%E8%BE%B9%E6%9D%83%E4%B8%8B%E7%9A%84%E7%B2%BE%E7%A1%AE%E8%B0%B1%E7%95%8C%E4%B8%8E%E8%B4%A8%E9%87%8F%E6%AF%94
[edges]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
