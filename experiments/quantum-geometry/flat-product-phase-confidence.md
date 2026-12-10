# Finite-sample confidence for signed phase readouts

Let \(\rho=C/25\) for a real symmetric positive semidefinite Gram \(C\) with trace 25 on \(\mathbb R^5\otimes\mathbb R^5\). Write \(C^\Gamma=I+V-X\), with \(V\) the even defect and \(X\) the odd part under the second partial transpose. Use the 25 scheduled product bases, with scores formed from signed local ports. All measurements use independent copies of the same state, calibrated phases, and fixed numbers of copies per setting. [Signed phase protocol](flat-product-phase-readout.md)

## The observed scores

A basis contains four active rectangles, one for each pair of two-dimensional local outcome planes. For rectangle \(r\), record \(Z_r=st\) if both outcomes fall in its planes, with port signs \(s,t\); record zero otherwise. Each shot has at most one nonzero score among the four. The plane probability \(h_r=\mathbb E Z_r^2\) is the sum of the four coordinate probabilities in \(r\). If \(H_b=\sum_{r\in b}h_r\) for basis \(b\), the four-dimensional score is zero with probability \(1-H_b\), and equals \(\pm e_r\) with probability \((h_r\pm\mathbb E Z_r)/2\). Its covariance is \(\operatorname{diag}(h)-\mu\mu^{\mathsf T}\), where \(\mu\) is the vector of means.

At exact quadrature the coefficient estimate is \(-25\overline Z_r/4\). For two settings with actual phases \((\phi_r,\psi_r)\) and \((\phi_r,-\psi_r)\), use the same oriented pairs and the actual signed sine product \(g_r=\sin\phi_r\sin\psi_r\ne0\). The estimate is
\[
 \widehat x_r=-\frac{25}{8g_r}(\overline Z_{r,+}-\overline Z_{r,-}).
\]
In both cases the mean is the true odd coefficient \(x_r\). A certified lower bound on \(|g_r|\) bounds the variance and shot-size parameters below. If the measured phases can deviate from exact conjugation or the reconstruction uses a nominal gain, include a separate bound on the resulting deterministic bias. Write the estimator as \(\widehat x_r=\sum_j a_{rj}\overline Z_{rj}\), where \(j\) indexes the setting or the two conjugate settings in the scheduled basis of \(r\) and \(n_{bj}\) counts its copies. Define
\[
 q_r=\sum_j a_{rj}^2/n_{bj},\qquad w_r=\max_j |a_{rj}|/n_{bj}.
\]

## Simultaneous error bounds

For a sum of independent real variables \(Y_i\) with \(|Y_i|\le w\) and \(\sum_i\mathbb E Y_i^2\le v\), put
\[
 B(v,w,L)=\sqrt{2vL}+wL/3 .
\]
Each one-sided deviation from the mean exceeds \(B\) with probability at most \(e^{-L}\). Indeed
\[
 \log\mathbb E e^{t(Y_i-\mathbb E Y_i)}
 \le \mathbb E(e^{tY_i}-1-tY_i)
 \le \frac{t^2\mathbb E Y_i^2}{2(1-|t|w/3)}
\]
when \(|t|w<3\), by expanding the exponential and using \(k!\ge2\cdot3^{k-2}\) for \(k\ge2\). Sum these bounds and apply Chernoff at \(t=\sqrt{2L/v}/(1+(w/3)\sqrt{2L/v})\) for \(v>0\). The case \(v=0\) gives a deterministic sum.

With a common failure allowance \(\alpha\) for the coefficient intervals, use \(B(q_r h_r,w_r,\log(200/\alpha))\) for each of the 100 coefficients. The factor 200 counts the coordinates and the two tails.

For a basis \(b\), the \(\ell^1\) error of its four coefficients is the maximum of 16 signed sums. For any such choice of signs, the exclusive scores give second-moment proxy \(\sum_{r\in b}q_r h_r\) and largest shot bound \(\max_{r\in b}w_r\). Use \(L=\log(400/\beta)\) to cover all 25 basis errors with failure probability at most \(\beta\).

A matrix row indexed by \(c=(i,j)\) has 16 potentially nonzero entries in \(X\), with coefficient signs fixed by the orientations. Each entry uses the rectangle \(\{i,k\}\times\{j,\ell\}\) for some \(k\ne i\), \(\ell\ne j\). Its local basis midpoints are \(3(i+k)\) and \(3(j+\ell)\) modulo five, so the 16 entries come from 16 distinct product bases. For a fixed sign choice, a row error has second-moment proxy
\[
 v_c=\sum_{r\ni c}q_r h_r,\qquad
 w_c=\max_{r\ni c}w_r .
\]
Here \(r\ni c\) ranges over the 16 rectangles containing \(c\). The signed sums use independent shots across these bases. The maximum over all \(2^{16}\) signs equals the absolute row sum. Taking a union bound over the 25 rows and the sign choices gives
\[
 \|\widehat X-X\|_{\rm op}
 \le \max_c B(v_c,w_c,\log(25\cdot2^{16}/\chi))
\]
with probability at least \(1-\chi\). Each error matrix is real symmetric, so its maximum absolute row sum bounds its operator norm. The row estimates may share shots with each other and with the coefficient estimates. The three reported conclusions therefore hold together with probability at least \(1-\alpha-\beta-\chi\).

## Certified population bounds

Exact real product flatness gives \(h_r=4/25\) for every rectangle. Otherwise, one independent coordinate measurement sample of size \(N_0\) gives empirical masses \(\widehat h_r\), \(\widehat H_b\), and \(\widehat S_c\) for \(S_c=\sum_{r\ni c}h_r\). Each \(\widehat S_c\) is the mean of the number of row-\(c\) rectangles containing the observed cell. For an observation at cell \(d=(d_1,d_2)\), that number is
\[
 (1+3\mathbf 1_{d_1=i})(1+3\mathbf 1_{d_2=j})\in\{1,4,16\}.
\]
Set \(t=\sqrt{\log(150/\alpha_0)/(2N_0)}\). The 150 one-sided Hoeffding bounds hold jointly except with probability \(\alpha_0\). They give caps \(\min(1,\widehat h_r+t)\), \(\min(1,\widehat H_b+t)\), and \(\min(16,\widehat S_c+15t)\), respectively. Substitute the individual mass caps in the second-moment proxies. The group and row proxies can also be bounded by the group or row mass cap times the largest \(q_r\) in that group or row. Use the smaller certified bound for each. For every pilot record whose caps contain the true populations, the conditional probability of a phase failure is at most \(\alpha+\beta+\chi\). If the pilot determines the phase design, fix that design and its counts before measuring fresh copies. Averaging over pilot records gives unconditional failure probability at most \(\alpha_0+\alpha+\beta+\chi\).

At exact flatness, 2,000,000 independent shots per quadrature basis give 50,000,000 shots total. With \((\alpha,\beta,\chi)=(1/50,1/100,1/50)\), simultaneous raw error bounds of \(0.008\) per coefficient, \(0.017\) per group, and \(0.044\) in operator norm hold with probability at least \(0.95\). The associated trace-one bounds divide these numbers by 25. The replay encloses the logarithms and square roots by rational arithmetic.

For a separately certified \(\|V\|_{\rm op}\le\eta\), a row error bound \(R\) and an enclosure \([a,b]\) for \(\lambda_{\max}(\widehat X)\) give a raw partial-transpose minimum eigenvalue interval \([1-b-R-\eta,1-a+R+\eta]\). Its lower endpoint can certify PPT and its upper endpoint can certify NPT. The even bound must hold for the PSD model before establishing PPT. For example, the four real signed ports give \(\eta=\sqrt{25d^2+400\epsilon^2}\) when the true raw coordinate deviation is at most \(d\) and the true raw four-port deviation is at most \(\epsilon\). Add the even calibration failure probability by a union bound. [Real calibration](flat-product-calibration.md) · [Four-port calibration](flat-product-four-port-calibration.md)

## Copy counts for the exact fixtures

With exact flatness, exact quadrature and \(n\) shots per basis, set \(A=25/4\), \(S=64/25\), and \(L=\log(25\cdot2^{16}/\chi)\). The row radius is
\[
 R(n)=K/\sqrt n+D/n,\qquad K=A\sqrt{2SL},\quad D=AL/3.
\]
For target radius \(t>0\), solving the quadratic in \(\sqrt n\) gives \(R(n)<t\) precisely when \(n>((K+\sqrt{K^2+4tD})/(2t))^2\). To guarantee a conclusive decision on the operator event for a fixture with true raw spectral margin \(m\), take \(t=m/2\) using exact spectral arithmetic. One radius covers the movement from the true eigenvalue to the reconstructed one, and a second radius constructs the confidence interval.

For the signed pentagon at magnitude \(1/3\), the PPT margin is \(1-\sqrt5/3\). The smallest equal allocation meeting this radius bound at \(\chi=1/50\) is 225,399 shots per basis, or 5,634,975 total. The all-positive signs have NPT margin \(1/3\), giving 131,649 per basis, or 3,291,225 total. These counts are for a 98 percent operator event in the stated model. [Exact fixture spectra](flat-product-phase-readout.md)

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-confidence.py
~~~
