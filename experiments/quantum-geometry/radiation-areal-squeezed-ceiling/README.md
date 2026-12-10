# Squeezed coherent upper bound for the reciprocal areal spectral bottom

For the logarithmic material areal Hamiltonian, varying the coherent polarization and the prescribed homogeneous means can reduce the growth of the reciprocal quantum spectral bottom to at most \(O(N(\log N)^{1/4})\). A concrete squeezed Gaussian construction gives a deterministic scaled energy limit and a scalar renormalized reciprocal limit on fixed occupation inputs.

## Exact symbol and choice of squeezing

Take the smooth fixed-rest-law homogeneous material areal Hamiltonian on the circle of length \(2\pi\), with both sine and cosine modes of wave numbers \(1,\ldots,N\) retained. Fix \(\hbar>0\) independently of \(N\). Constants in the following estimates may depend on \(\hbar\), the fixed reference coefficients and the compact strictly expanding time interval. Use normalized real Fourier modes \(\cos kx/\sqrt\pi,\sin kx/\sqrt\pi\). The prescribed means of \(q=\log(R/R_*)\) and \(P=Ru\) are allowed to depend deterministically on \(N\).

For \(m_*=C_{\rm mat}D_0^{4/3}>0\), the exact Hamiltonian has the form
\[
 H_N(t)=\mathcal H(t)\int_0^{2\pi}\left[
             R+\frac{3M^2m_*a(t)^2}{R_*}e^{u-q}
                       E_*(\alpha e^{q-u}L)\right]dx,\qquad
 L=\tfrac23 q_x-u_x,\qquad \alpha=R_*/m_* .
\]
Here \(R=R_*e^q>0\), \(u=P/R\), and \(E_*\) is the dimensionless constitutive energy of marked radiation. Its exact inequality \(|d|\le E_*(d)\le1+|d|\) gives
\[
 0\le H_N(t)-\mathcal H(t)
      \left[\int R\,dx+3M^2a(t)^2\int|L|\,dx\right]
       \le \frac{3M^2m_*a(t)^2\mathcal H(t)}{R_*}
                                        \int e^{u-q}dx .          \tag{1}
\]
This uses the cancellation of the two reciprocal exponential factors in the absolute signed slope. [Exact reciprocal areal Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

Choose a fixed \(g>0\). In each of the \(2N\) real canonical pairs, choose the pure squeezed oscillator normalization in which vacuum coherent samples have variance \(\hbar g/N\) in \(q_k\) and \(\hbar N/g\) in \(P_k\). For example obtain them from an unsqueezed normalized pair by the linear symplectic dilation \((Q,D)\mapsto(\sqrt{g/N}\,Q,\sqrt{N/g}\,D)\). The squeezed coherent vacuum and the coherent probe themselves each contribute half the displayed variances. All coefficient samples are centered independent real Gaussians in this normalization, with independence also between the \(q\) and \(P\) samples.

For \(N\ge2\), choose
\[
 S_N=N(\log N)^{1/4},\qquad
 \bar R_N=R_* e^{\bar q_N}=r S_N,\qquad
 \bar P_N=-bN\sqrt{\log N},                                     \tag{2}
\]
where \(r>0\) and \(b>4\sqrt{\hbar/(g\pi)}\) are fixed. Write \(q=\bar q_N+f_N\) and \(P=\bar P_N+p_N\), with the fluctuations in the mean-zero real Fourier space. The pointwise centered Gaussian variances are
\[
 \begin{aligned}
 \operatorname{Var} f_N &=A:=\hbar g/\pi, &
 \operatorname{Var}(f_{N,x}/N)&=\frac{\hbar g}{\pi N^3}
                      \sum_{k=1}^N k^2\ \longrightarrow A/3,\\
 \operatorname{Var} p_N&=\hbar N^2/(g\pi),&
 \operatorname{Var} p_{N,x}&=\frac{\hbar N}{g\pi}
                      \sum_{k=1}^N k^2=O(N^4).
 \end{aligned}                                                    \tag{3}
\]
Each field and its derivative have zero pointwise covariance by sine-cosine cancellation.

## Sign control and the leading slope

The Gaussian fluctuation \(p_N\) is uniformly dominated by the negative momentum mean in probability. Indeed take an evenly spaced grid of \(O(N)\) points with spacing at most \(1/(2N)\). By the trigonometric Bernstein inequality \(\|\partial_x p_N\|_\infty\le N\|p_N\|_\infty\), the supremum is at most twice the grid maximum of \(|p_N|\). The Gaussian union bound at the grid points from (3) gives
\[
 \mathbb P\left(\|p_N\|_\infty>bN\sqrt{\log N}\right)
    \le C N \exp\left(-\frac{b^2g\pi}{8\hbar}\log N\right)
                        \longrightarrow0 .                     \tag{4}
\]
Our choice of \(b\) suffices. Thus \(P\le0\) everywhere on an event whose probability tends to one. On that event, \(u=P/R\le0\) and the upper remainder in (1) is bounded by a fixed time coefficient times \(\int e^{-q} dx\). Its expectation bound before imposing this event is
\[
                 \mathbb E\int e^{-q}dx
                    = \frac{2\pi R_*}{r S_N}e^{A/2}.
\]
The remainder in (1) divided by \(S_N\) therefore tends to zero in probability, using (4) and Markov's inequality on the sign event.

The exact derivative of \(u\) is \(u_x=e^{-f_N}(p_{N,x}-(\bar P_N+p_N)f_{N,x})/(r S_N)\). Equations (2) and (3) yield
\[
 L=-\frac br S_N e^{-f_N}\frac{f_{N,x}}N+\mathcal R_N,\qquad
                \|\mathcal R_N\|_{L^1_x}/S_N\longrightarrow0
                                    \quad\text{in probability}. \tag{5}
\]
Indeed \(\frac23 f_{N,x}\) has mean \(L^1_x\) norm \(O(N)\). The centered fields \(p_N,p_{N,x}\) are independent of \(f_N,f_{N,x}\). The variable \(f_{N,x}\) is independent of \(f_N\) at each point, so \(\mathbb E e^{-f_N}=e^{A/2}\) and \(\mathbb E(e^{-f_N}|f_{N,x}|)=O(N)e^{A/2}\). The contributions of \(e^{-f_N}p_{N,x}/(r S_N)\) and \(e^{-f_N}p_N f_{N,x}/(r S_N)\) have mean \(L^1_x\) norms \(O(N^2/S_N)\). After division by \(S_N\), all these errors vanish. This proves (5). The negative mean term in \(L\) is \(\bar P_N e^{-f_N} f_{N,x}/(r S_N)\), which gives the coefficient and sign shown.

## Deterministic scaled limit

The normalized Gaussian pair \((f_N,f_{N,x}/N)\) is stationary, with limiting pointwise diagonal covariance \(\operatorname{diag}(A,A/3)\). All Fourier coefficients of its lagged covariance matrix are bounded by \(C/N\) since the variance weights in (3) are flat and the derivative adds at most a factor \(k/N\). By Parseval the squared integral of the lagged covariance is \(O(1/N)\). The spatial Gaussian variance argument for the sound-polarized double-scaling model applies to the tests \(e^y\) and \(e^{-y}|z|\) of this pair. To justify the unbounded tests here, their fourth moments are uniformly bounded by Gaussian exponential moments and Gaussian polynomial moments, since all marginal variances are uniformly bounded. At small lagged cross-covariance the joint Gaussian law tends uniformly to the independent product of the two limiting same-point laws. Uniform integrability then forces the test covariance to zero. The set of lags with cross-covariance exceeding \(\varepsilon>0\) has measure \(O(1/(N\varepsilon^2))\) and bounded test covariance. Integrating the covariance over the circle proves the \(L^2\) spatial mean convergence
\[
 \begin{aligned}
 \frac1{2\pi}\int e^{f_N}dx&\longrightarrow e^{A/2},\\
 \frac1{2\pi}\int e^{-f_N}|f_{N,x}/N|dx
                  &\longrightarrow e^{A/2}\sqrt{\frac{2A}{3\pi}} .
 \end{aligned}                                                    \tag{6}
\]
Both expectations follow directly from independent centered Gaussians with variances \(A,A/3\). [Spatial nonlinear Gaussian limit](https://github.com/the-omega-institute/trureturing-experiments/blob/44e7f65f545e020c0d11b3fec50d02692dc22f1b/experiments/quantum-geometry/radiation-areal-double-scaling/README.md)

Combining (1), (4), (5) and (6) gives
\[
 \frac{H_N(t)}{S_N}\longrightarrow
 F(t)=2\pi\mathcal H(t)e^{A/2}
        \left[r+3M^2 a(t)^2\frac br\sqrt{\frac{2A}{3\pi}}\right]
                                   \quad\text{in probability}.  \tag{7}
\]
The limit and probability estimates are uniform on any compact strictly expanding reference interval because all time dependence in (1) is in smooth scalar factors. The fixed squeezing, means and reference \(R_*\) used throughout do not evolve with time. At a fixed reading \(t\), the expression in brackets is minimized over \(r\) by
\[
                 r=\left(3M^2a(t)^2 b\sqrt{\frac{2A}{3\pi}}\right)^{1/2} .
\]
The construction uses a deterministic \(r\), with optimization at one reading only. Equation (7) concerns probability convergence, since the raw positive coherent form can have infinite expectation even on the squeezed vacuum.

## Spectral consequence and a scaled reciprocal limit

Define the reciprocal operator and inverse Hamiltonian using the squeezed coherent isometry,
\[
 B_N(t)=\operatorname{AW}_\hbar((1+H_N(t))^{-1}),
                  \qquad K_N(t)=B_N(t)^{-1}-1 .
\]
The exact scalar term \(H_N(t)\ge\mathcal H(t)\int R\,dx\) and Jensen's inequality for the mean-zero \(f_N\) give the deterministic bound
\[
 H_N(t)\ge 2\pi\mathcal H(t)r S_N .
\]
Consequently \(S_N(1+H_N)^{-1}\) is bounded uniformly in every phase point and \(N\) on the compact expanding time interval. By (7) it tends in probability, and therefore in every finite \(L^p\) vacuum probability norm, to \(1/F(t)\). For the squeezed coherent vacuum \(\Omega_N\),
\[
                   S_N\langle\Omega_N,B_N(t)\Omega_N\rangle
                                         \longrightarrow 1/F(t) .
\]
In particular the inverse operator spectrum satisfies
\[
          \inf\sigma(K_N(t))=\|B_N(t)\|^{-1}-1
                          \le (F(t)+o(1))\,N(\log N)^{1/4}.      \tag{8}
\]
This is an upper bound produced by these prescribed means and coherent polarization, with \(\hbar>0\) fixed.

The scaled reciprocal limit holds in operator norm on each fixed finite squeezed occupation code. Identify the varying finite oscillator spaces through their normalized squeezed occupation labels, with the omitted higher modes embedded in vacuum on a fixed finite occupation input. A fixed finite Hermite vector has coherent probability density equal to a squared polynomial of finitely many normalized complex modes times the squeezed vacuum law. This polynomial has dimension-independent Gaussian moments. The boundedness and \(L^4\) convergence of \(S_N/(1+H_N)\), combined with the coherent isometry estimate and Cauchy–Schwarz, prove
\[
                           S_N B_N(t)\ \longrightarrow\
                            F(t)^{-1}1
                                    \quad\text{strongly}.
\]
Density extends this assertion to the common identified Fock space with the finite operators extended by identity tensor factors in their unretained modes, using the uniform operator norm bound on \(S_N B_N\). The convergence is uniform for time in the compact reference interval. The operator
\[
       (K_N/S_N-i)^{-1}
        =(S_N B_N)[1-(S_N^{-1}+i)S_N B_N]^{-1}
\]
then converges strongly to \((F(t)-i)^{-1}1\) by continuous functional calculus. The scalar functions converge uniformly over the common bounded spectrum of \(S_N B_N\), with the denominator uniformly away from zero for large \(N\). This gives the frozen spectral scaling on the normalized squeezed representation.

The spectral upper estimate leaves open whether one can achieve a linear \(O(N)\) bound by a different coherent seed and mean selection.

## Replay

The NumPy companion uses the pinned exact constitutive energy and computes the squeezed Gaussian Fourier field with the means (2). It reports finite numerical samples of the signed slope and exact energy scaled by \(S_N\), alongside the explicit deterministic limit (7). For \(\hbar=g=1\), \(M^2=1/3\), \(\mathcal H=a=R_*=m_*=1\), \(b=3.5\), the minimizing \(r\) is about \(0.95375\). The limit of \(H_N/(2\pi S_N)\) is about \(2.23659\). The median over 128 samples at \(N=8192\) is about \(2.14396\), and the mean of \(S_N/(1+H_N)\) is about \(0.07422\). The convergence is slow at these cutoffs because the mean term and the centered momentum derivative term are separated by a logarithmic factor. The sign-event estimates and asymptotic convergence follow from the analytic proof.

~~~sh
python3 -B ch39-radiation-areal-squeezed-ceiling.py
~~~

Use the optional `--baseline` argument for the pinned homogeneous double-scaling replay when it is outside the sibling layout.
