# Retained memory under a pure encoder discard bound

Use the decoded cut \(C=AB\otimes S\) at sites \((0,32,16)\) and the [four certified encoder and decoder pairs](README.md). The payload \(AB\) has dimension four. Both standalone averages are \(D\otimes\operatorname{id}_S\), with \(D(X)=\operatorname{tr}(X)I_4/4\). The matched average uses the calibrated diagonal coefficients \((6/41,6/41,23/164)\).

There are three public input-independent labels \(j\), with positive weights \(p_j\). Given \(j\), the encoder is a pure isometry from \(C\) to \(C\otimes R_j\otimes E_j\). The retained system \(R_j\) has dimension \(m_j\), and the entire encoder discard \(E_j\) has dimension \(e_j\le4\). The decoder may use a separate environment. The standalone encoder traces \(R_j\). The standalone decoder prepares \(R_j\) in a state independent of the tested cut input.

## One bit is necessary and sufficient under this bound

The normalized reset Choi matrix is \(I_{16}/16\otimes|\Omega_S\rangle\langle\Omega_S|\), up to the order of tensor factors. Each positive weighted encoder branch \(p_jJ_j\) is dominated by this reset. It has trace \(p_j\), so \(\operatorname{rank}J_j\ge16p_j\). Resolving \(R_j\otimes E_j\) in an orthonormal basis yields at most \(m_je_j\) Kraus operators. Consequently
\[
 16\le\sum_j\operatorname{rank}J_j\le\sum_jm_je_j,\qquad
 16p_j\le\operatorname{rank}J_j\le m_je_j .
\]
With every \(m_j=1\), the upper sum would be at most twelve. For public weights \((1/2,1/4,1/4)\), the bounds on \(m_j\) are \((2,1,1)\).

The four certified fine branches have equal weight. Group the first two under public label zero and use the other labels individually. For the grouped label, write \(V_0,V_1\) for the certified encoders sharing the same dimension-four discard basis. The isometry
\[
 v\longmapsto\frac{V_0v\otimes|0\rangle+V_1v\otimes|1\rangle}{\sqrt2}
\]
retains one qubit and uses four fresh discarded dimensions. Its isometry equation follows from orthogonality of the flags. The decoder controls the corresponding certified decoder on the flag, then traces the flag. The trace removes cross terms between distinct flags. The encoder standalone and matched averages thus equal their certified averages. The decoder standalone obtains its average with an independent uniform flag on the grouped branch. Three public labels with a retained system of dimensions \((2,1,1)\) therefore attain the lower bound.

Without a retained system, measuring the complement of the encoder Choi support on a maximally entangled input gives a standalone half-diamond distance of at least \(1/4\). The reset has at least four of its sixteen equal eigenvalues on that complement, while the candidate Choi state has zero there.

## Fixed encoder grouping with arbitrary decoders

Keep the four certified encoder channels, sum an equally weighted pair under one public label, and keep the other two labels separate. Here the merged decoder receives the cut and the label. In the certificate Bell frame, the target Choi kernel contains \(\operatorname{vec}(H)\) with \(H=\operatorname{diag}(-30,64,64,66)\). Positivity of the matched Choi summands gives \(\operatorname{tr}(HBA)=0\) for each matched Kraus product \(BA\).

The Hilbert–Schmidt spaces of the adjoints of the four encoder Kraus sets are orthogonal four-dimensional spaces. For any grouped pair, the allowed decoder Kraus space is the eight-dimensional image of the complementary encoder space by left multiplication by \(H^{-1}\). Write \(P\) for its orthogonal projection. In the unnormalized Choi convention the decoder reset and the grouped weight give \(J_B/2\preceq I_{16}/4\). Trace preservation requires \(\operatorname{tr}(J_B)=4\). On the allowed eight-dimensional support these constraints force \(J_B=P/2\). Hence a necessary condition is \(\operatorname{tr}_{\rm out}(P/2)=I_4\).

The replay computes the projection \(P_0\) using the rational encoder basis from the [four-label serial certificate](../ch39-four-label-serial/README.md). Its certified operator-norm distance from the true encoder basis is at most \(d=18\cdot10^{-21}\). After restricting to complementary columns, taking adjoints, and applying the row scaling \(60H^{-1}\), the true and rounded column matrices are within \(2d\). The scale has singular values between \(10/11\) and \(2\), so the rounded least singular value exceeds \(9/10\). The two off-support projection terms give
\[
 \|P-P_0\|\le 2d\left(\frac{11}{10}+\frac{10}{9}\right)<5d.
\]
The singlet-input diagonal of \(\operatorname{tr}_{\rm out}(P/2)\) differs from the rounded value by less than \(10d\). The replay encloses the resulting diagonal minus one for all six pairs. Every interval excludes zero. The pair \((0,1)\), for example, has defect in \((-5341/100000,-267/5000)\).

This second obstruction allows arbitrary decoders for the fixed encoder grouping. General three-label realizations with different encoders and larger fresh environments remain open.

Run the exact comparison from this directory with Python, NumPy, and SymPy 1.14.0.

    python3 -IBS retained-memory.py
