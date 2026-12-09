# Hard occupation cutoffs at the first critical radiation background

Fix the autonomous one-standing-mode marked radiation Hamiltonian at its first critical background \(X_1=0.109821496730463\ldots\), with pure quartic Wick ordering, positive free frequency \(\omega>0\), and real nonzero coupling. The quartic is negative semidefinite with one double real projective zero and two remaining nonreal conjugate directions. The minimal oscillator operator has deficiency indices \((2,2)\). Its hard occupation cutoffs have a circle of distinct strong resolvent subsequential limits. In each parity sector the boundary phase winds as a nonzero constant times the square root of the occupation cutoff. The two parity phases synchronize in the limit, in bases normalized as below. [Critical-background analysis](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md) · [Simple-root occupation regimes](https://github.com/the-omega-institute/trureturing-experiments/issues/2292)

## The splitting from the actual Wick coefficients

Write the Hamiltonian, up to the free constant, as
\[
     H=\sum_{l=0}^4 h_l(a^\dagger)^l a^{4-l}+\omega a^\dagger a,\qquad h_{4-l}=\bar h_l.
\]
The \(h_l\) incorporate the square of the coupling. On parity \(\epsilon=0,1\), set \(n=2k+\epsilon\) and \(j=2-l\). The row \(A_j(k)\) multiplies \(u_{k+j}\). For \(k\) large, the Wick matrix element is exactly
\[
      h_l\frac{\sqrt{(n+2j)!\,n!}}{(n-l)!}.
\]
Expanding the finite product gives \(h_l(n^2+b_l n+O(1))\), where \(b_l=(l^2-8l+10)/2=(j^2+4j-2)/2\). Including the free term,
\[
 \begin{split}
     A_j(k)&=\alpha_j k^2+\beta_j k+O(1),\\
     \alpha_j&=4h_{2-j},\\
     \beta_j&=(\epsilon-\tfrac12+j+\tfrac14j^2)\alpha_j
                 +2\omega\,\mathbf 1_{j=0}.
 \end{split}
\]
All normalized entries \(A_j(k)/k^2\) have expansions to every inverse integer power. If \(\alpha_2=0\), the two outer shifts vanish identically and the exact recurrence has width one with \(\alpha_1\ne0\).

As for the simple-root sectors, let \(P(\rho)=\sum_j\alpha_j\rho^j\), \(p(\theta)=P(e^{i\theta})\), \(Q(\rho)=\sum_j\beta_j\rho^j\). The leading angular symbol is the classical quartic restricted to the oscillator circle with a positive overall scaling. The double projective direction corresponds to the unique double unit root \(r=e^{i\theta_*}\), with \(p''(\theta_*)<0\). Put
\[
          S_m=\sum_j j^m\alpha_j r^j,\qquad S_0=S_1=0,\qquad S_2=-p''(\theta_*)>0.
\]
The formula for \(\beta_j\) gives the real positive correction
\[
           Q(r)=S_2/4+2\omega>0.
\]
It is independent of occupation parity. In the width-two case the complementary two roots are a simple growing root \(g\), \(|g|>1\), and its reciprocal conjugate.

## Two slow oscillatory branches

For \(z\in\mathbb C\) fixed, insert \(u_k=r^k e^{s\sqrt k}k^\gamma\) into \((J-z)u=0\). With \(t=k^{-1/2}\),
\[
 \frac{u_{k+j}}{r^j u_k}=1+\frac{sj}{2}t+
       \left(\gamma j+\frac{s^2j^2}{8}\right)t^2+
       \left[\left(\frac{s\gamma}{2}-\frac{s}{8}\right)j^2
                         +\frac{s^3j^3}{48}\right]t^3+O(t^4).
\]
The first two residual conditions vanish by the double root. At orders \(t^2,t^3\) in the normalized recurrence the equations are
\[
  Q(r)+s^2S_2/8=0,\qquad
  (s\gamma/2-s/8)S_2+s^3S_3/48+(s/2)\sum_j j\beta_jr^j=0.
\]
Thus
\[
       s_\pm=\pm i\sigma,\qquad \sigma=\sqrt{8Q(r)/S_2}>0,\qquad
       \gamma=-\tfrac34-\left(\tfrac14+\tfrac{s^2}{24}\right)S_3/S_2.
\]
Here \(S_3\) is imaginary by Hermitian symmetry, so \(\operatorname{Re}\gamma=-3/4\). The two branches share the same \(\gamma\). The free constant and \(z\) enter only in order \(t^4\), leaving these phase and power parameters fixed.

To justify asymptotic solutions including the relative errors, take slow approximate solutions
\[
       r^k e^{s\sqrt k}k^\gamma\left(1+\sum_{\ell=1}^m c_\ell t^\ell\right).
\]
After the leading equations are satisfied, each next coefficient first enters the normalized residual at order \(t^{\ell+3}\) with nonzero multiplier \(-\ell sS_2/4\). The earlier coefficients are known and the residual can be made arbitrarily small in inverse powers of \(k\). For the simple fast roots, the corresponding approximations have the form \(\rho^k k^{\gamma_\rho}\) times an inverse integer-power series. The multipliers there are nonzero because \(\rho P'(\rho)\ne0\).

Use the state vector \((u_k,\ldots,u_{k+2m-1})\), where now \(m\) denotes the recurrence width. The matrix formed from the approximate state columns, divided by their scalar factors, has inverse \(O(\sqrt k)\). The limiting columns at the double root coincide, but their difference modulo that common direction is \(t(s_+-s_-)/2\) times the derivative Vandermonde vector \((j r^j)_j\). This vector, the common root vector \((r^j)_j\), and (for width two) the two simple-root vectors are independent. The determinant is therefore of order \(t\). Taking sufficiently many series terms produces a conjugated transfer system with diagonal entries equal to successive scalar-factor ratios and with remainder \(O(k^{-M})\) for arbitrarily chosen \(M\).

For any target column, divide the coordinates by that column's scalar factor and solve for the corresponding unit vector plus error. For the two slow columns the kernels of the scalar ratio products have modulus one, because both \(s_\pm\) are imaginary and \(\gamma\) is common. At width two all other pairs have strictly separated exponential moduli. Use backward summation for peers with equal or greater moduli and forward summation from a fixed large index for peers with smaller moduli. On bounded errors the remainder gives a contraction with norm \(O(K^{1-M})\) from index \(K\). The tail error is \(O(k^{1-M})\): backwards sums have a summable power tail and forward sums are exponentially concentrated near \(k\). Consequently the exact solutions have the prescribed approximations up to arbitrarily small normalized errors. In particular the two slow branches satisfy the shifted expansion for every fixed integer \(l\),
\[
      u_s(k+l)=r^{k+l}e^{s\sqrt k}k^\gamma
                   [1+(sl/2+c_{1,s})k^{-1/2}+O(k^{-1})].
\]
Both have square-summable magnitude of order \(k^{-3/4}\).

## The boundary form

The endpoint Green expression through \(K\), for sequences \(u,v\), is
\[
 W_K(u,v)=\sum_{j>0}\sum_{l=1-j}^{0}
 \left[\bar u_{K+l}A_j(K+l)v_{K+l+j}
       -\bar u_{K+l+j}\overline{A_j(K+l)}v_{K+l}\right].
\]
Its limit times \(i\) is Hermitian. For two slow solutions with parameters \(s_i,s_j\), the leading normalized sum vanishes by \(S_1=0\). In the next order the terms proportional to the first series coefficients cancel by that same identity. Summing the \(l\)-dependent terms using \(\sum_{l=1-j}^0 l=j(1-j)/2\) leaves \((s_i+s_j)S_2/4\). The product of the hopping growth, the branch magnitudes and the correction scale is \(K^2 K^{-3/2}K^{-1/2}=1\). Therefore the limiting diagonal flux entries are \(-\sigma S_2/2\) and \(+\sigma S_2/2\), up to overall orientation. The cross entry vanishes since the two \(s\) are opposites. Any decaying fast branch contributes zero to all these pairings.

In particular, the two zero-energy references at each parity, cut off near the initial occupation, span a nondegenerate two-dimensional boundary pairing. The full oscillator has total maximal/minimal quotient dimension four by the critical-background deficiency calculation, and the parity sum is direct. Hence each quotient has dimension two and the displayed two reference traces exhaust it. This gives indices \((1,1)\) on each parity and all self-adjoint extensions of that parity are given by \(c_-=w c_+\) for \(|w|=1\) in leading-amplitude coordinates. The two flux magnitudes are equal. Pairing any nonreal-energy square-summable tail against those fixed zero-energy references gives its slow coefficients because the above leading asymptotics are independent of \(z\).

## The sharp occupation wall

Let \(K\) denote the top retained parity index and \(M=K+1\). At width one the wall is \(u_M=0\). At width two the wall is \(u_M=u_{M+1}=0\). In the latter case eliminate the growing fast branch \(v_g\) by the functional
\[
                    v_{M+1}-[v_g(M+1)/v_g(M)]v_M .
\]
Its ratio on the two slow branches is \(e^{2i\sigma\sqrt M}(1+O(M^{-1/2}))\), since their limiting shift ratios both equal \(r\ne g\) and their powers \(\gamma\) agree. The same relative value follows directly from the single wall in width one. Any decaying branch has negligible relative value. With bounded tail coefficients the asymptotic wall line is therefore
\[
                 c_-=w_Kc_+,\qquad w_K=-e^{2i\sigma\sqrt{K+1}} .
\]
This sequence has every unit-modulus phase as a subsequential limit, since the unwrapped argument tends to infinity with successive increments tending to zero. The leading parameters are parity independent, so the phases at \(K\) and \(K-1\) differ by \(o(1)\). In the two parity bases fixed by the same leading-amplitude convention, every joint phase limit is \((w,w)\).

For a fixed finite source and nonreal \(z\), extend the finite matrix by zero on the removed occupations and solve its resolvent equation. The uniform resolvent bound implies uniform bounds on the tail coefficients from a fixed block of \(2m\) entries beyond the source and any isolated vanishing width-one link. The block of recurrence initial data has an invertible evaluation matrix independent of the wall. Every weak subsequential limit solves the full recurrence and is square summable, so it has no growing branch. Along a phase subsequence its boundary trace satisfies the limiting wall relation. This identifies the weak limit by the self-adjoint extension's resolvent. The resolvent identity
\[
  \operatorname{Im}\langle f,(J_K-z)^{-1}f\rangle
         =\operatorname{Im}(z)\|(J_K-z)^{-1}f\|^2
\]
(up to the stated convention that the inner product is linear in its second slot) gives convergence of norms and hence strong convergence. Uniform bounds extend this to arbitrary square-summable sources. Distinct phase limits give distinct domains by the surjectivity of the trace map. Compactness of the phase circle and the parity synchronization also identify every strong resolvent cluster point.

## Replay

    python3 -B ch39-radiation-occupation-critical.py

The NumPy/SciPy replay uses two representative normalized quartic symbols with pure Wick ordering and \(\omega=1\). They are \(-q^2\xi^2-\xi^4\), of parity width one, and \(-q^2\xi^2-2\xi^4\), of parity width two. In Wick letters their respective terms are
\[
 (a^\dagger)^3a+a^\dagger a^3-2(a^\dagger)^2a^2,\qquad
 -[(a^\dagger)^4+a^4]/4+2[(a^\dagger)^3a+a^\dagger a^3]
       -\tfrac72(a^\dagger)^2a^2 .
\]
Both have \(S_2=8\), \(Q(r)=4\), and \(\sigma=2\) at \(r=1\). The predicted wall phase is \(-e^{4i\sqrt{K+1}}\). On the odd parity, whose initial vector has \(n=1\), the script chooses wall indices close to the two opposite phases. At the largest cutoffs \(K=10105,10264\) the two resolvent observables differ by about \(0.4110\) at width one and \(0.2132\) at width two. These are numerical illustrations of the asymptotic phase mechanism. The analytic proof applies to the actual critical radiation quartic. The other two thresholds, with two additional simple real projective directions, and a physical rule selecting the boundary domain remain separate questions.
