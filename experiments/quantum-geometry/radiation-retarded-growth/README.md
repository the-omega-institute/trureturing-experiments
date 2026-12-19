# Sharp late growth of the causal radiation response

Use the homogeneous continuum radiation model \(a_0(\eta)=A\eta\) with the incoming minimally coupled massless scalar vacuum and positive Einstein coupling \(\kappa\). Fix the Hadamard scale \(M>0\) and write \(\mathfrak h=\hbar/(4\pi^2)>0\). Keep the full linear retarded matter response in the energy constraint. The background and any compensating source are treated as in the causal radiation constraint experiment.

Let \(S\le0\) be a nonzero real smooth compactly supported conformal-energy variation, supported strictly after \(\eta_i>0\). Assume
\[
 \eta_i^4\ge\frac{\kappa\mathfrak h}{360A^2}.
\]
For the unique retarded solution with zero incoming data, write \(V=u''+2u'/\eta\) where \(u\) is the relative scale-factor perturbation. Both \(V\) and \(u\) are eventually strictly positive. Define
\[
 c_*=\sqrt2 M A \exp(19/30-\gamma_{\rm E}),\qquad
 H(k)=\log(c_*/k)+\frac{24A^2}{\kappa\mathfrak h\,k^2}.
\]
There is a unique \(k_*>0\) with \(H(k_*)=0\). The solution has sharp logarithmic growth rates
\[
 \lim_{\eta\to\infty}\frac{\log V(\eta)}{\eta^2}
 =\lim_{\eta\to\infty}\frac{\log u(\eta)}{\eta^2}
 =\frac{k_*}{2}.
 \tag{1}
\]
The linear scalar curvature perturbation is \(6V/(A^2\eta^2)\), so it grows at the same logarithmic rate. The result describes the unexpanded linear response about the fixed radiation background. It applies to any finite nonzero amplitude of the external variation within this linear equation. The perturbative approximation to the geometry eventually leaves its small-amplitude regime.

## Positivity of the retarded solution

Write the integrated constraint as
\[
 (\mathcal K_T+c+\mathcal B)V=G,\qquad
 c(\eta)=\log(\sqrt2 MA\eta T)+19/30,\qquad
 G=\frac{4\eta}{\mathfrak h}\int_{\eta_i}^{\eta}S(s)\,ds .
 \tag{2}
\]
The Volterra operator \(\mathcal B\) acts by
\[
 (\mathcal B V)(\eta)=
 C\eta^2 u(\eta)-\frac{\eta}{15}\int_{\eta_i}^{\eta}u'(s)s^{-3}\,ds,
 \qquad C=\frac{24A^2}{\kappa\mathfrak h},
 \qquad u(\eta)=\int_{\eta_i}^{\eta}(s-s^2/\eta)V(s)\,ds .
\]
In the kernel of \(\mathcal B\) the two terms have the common factor \(\eta s^2\). The remaining difference is \(C\eta\int_s^\eta t^{-2}\,dt-\frac1{15}\int_s^\eta t^{-5}\,dt\), which is nonnegative since \(C\eta\ge s^{-3}/15\) for \(\eta\ge s\ge\eta_i\).

Choose the subtraction length \(T\) large enough that \(c\ge0\) throughout the interval \([\eta_i,\infty)\). This leaves (2) invariant. With the positive locally integrable inverse kernel \(J_T\) of \(-\mathcal K_T\), the integral equation is \(V=J_T*(cV+\mathcal B V-G)\). Each term of the convergent Neumann series on a finite interval is nonnegative. Moreover \(V\ge J_T*(-G)\) there. Since \(G\le0\) and becomes strictly negative after any time at which \(\int_{\eta_i}^\eta S<0\), the positive kernel gives strict positivity from then on. Uniqueness of the causal solution makes these finite-interval bounds apply on the whole regular half-line.

## Comparison with growing functions

Let \(v_k(\eta)=\chi(\eta)e^{k\eta^2/2}\), where \(\chi\) is a smooth nonnegative cutoff changing from zero to one on a fixed finite interval after \(\eta_i\). Then
\[
 \frac{(\mathcal K_T+c+\mathcal B)v_k}{v_k}
       \ \longrightarrow\ H(k).
 \tag{3}
\]
To check the finite part, its instantaneous exponential comparison is
\(\int_0^\infty(e^{-k\eta \tau}-\mathbf 1_{\tau<T})\,d\tau/\tau
  =-\gamma_{\rm E}-\log(Tk\eta)\).
For \(0\le\tau\le\eta/2\), the cutoff is one for large \(\eta\) and the exact ratio is \(e^{-k\eta\tau+k\tau^2/2}\). The error divided by \(\tau\) is bounded by \(C_k \tau e^{-k\eta\tau/2}\) and integrates to \(O(\eta^{-2})\). For \(\tau>\eta/2\) the ratio is exponentially small up to the end of the support in the past, and zero earlier. The exponential comparison tail is also negligible. Adding \(c\) gives \(\log(c_*/k)+o(1)\).

For the integral \(u[v_k]\), use \(x=\eta(\eta-s)\). The kernel \(\eta^2(s-s^2/\eta)\,ds\) becomes \(x(1-x/\eta^2)\,dx\) with reversed limits, and the ratio \(v_k(s)/v_k(\eta)\) tends to \(e^{-kx}\) for each \(x\). It is bounded by \(e^{-kx/2}\) for \(s\ge\eta_i\), so dominated convergence gives \(\eta^2u[v_k]/v_k\to\int_0^\infty x e^{-kx}dx=k^{-2}\). The subtraction with \(u'\) in \(\mathcal B\) tends to zero after division by \(v_k\). Its kernel is \((\eta/15)s^2\int_s^\eta t^{-5}dt\). For \(s\ge\eta/2\) it is bounded by \(C_0(\eta-s)/\eta^2\), which integrates against \(v_k(s)/v_k(\eta)\) to \(O(\eta^{-4})\). For \(s<\eta/2\) the kernel is bounded by a constant times \(\eta\) since \(s\ge\eta_i\), and the ratio is exponentially small. This proves (3).

Put \(\mathcal L=\mathcal K_T+c+\mathcal B\). At a first zero of a smooth difference \(w\) that has been nonnegative in the past and positive on an earlier interval, the contact terms in \(\mathcal K_T w\) and \(c w\) vanish. The remaining integral of the past of \(w\) against \(1/\tau\) is strictly positive and finite. Also \(\mathcal B w\ge0\). Consequently \(\mathcal Lw>0\) at that zero.

The function \(H\) decreases strictly from \(+\infty\) to \(-\infty\). For \(k_+>k_*\), take an upper comparison proportional to \(v_{k_+}\), with cutoff already one at \(\eta_i\) and zero on a regular interval earlier than \(\eta_i\). In (2) use zero support before \(\eta_i\) for \(V\), while allowing this smooth comparison a positive earlier history. The operator \(\mathcal B\) still only uses times \(\ge\eta_i\). The asymptotic (3) holds unchanged, and \(\mathcal L v_{k_+}\le -d_+v_{k_+}\) beyond some time, with \(d_+>0\). Since \(G=O(\eta)\), a large multiplier makes \(\mathcal L(\text{upper})\le G\) there. It also makes the upper function strictly exceed \(V\) on the intervening compact interval. If the difference ever first vanishes, the preceding positivity contradicts its \(\mathcal L\)-inequality.

For \(0<k_-<k_*\), start the lower cutoff only after \(V\) becomes strictly positive. The asymptotic (3) gives \(\mathcal L v_{k_-}>0\ge G\) beyond a fixed time. A sufficiently small positive multiplier keeps it strictly below \(V\) on the compact interval from its start through that time. The identical comparison applied to \(V-\text{lower}\) precludes contact afterward. The two comparisons sandwich \(\log V/\eta^2\) between \(k_-/2\) and \(k_+/2\) in the limit. The kernel for \(u\) is nonnegative. Its integral against either comparison on the tail is asymptotic to \(v_{k_\pm}/(k_\pm^2\eta^2)\), and the contribution of the bounded early interval is bounded. This gives the same limiting exponent for \(u\) and proves (1).

## The power multiplying the exponential

In fact \(V(\eta)\asymp\eta^{1/2}e^{k_*\eta^2/2}\) and \(u(\eta)\asymp\eta^{-3/2}e^{k_*\eta^2/2}\) at late times. Both comparisons have finite positive constants that can depend on the source. To prove them use \(k=k_*\) and comparison functions \(v_q=\chi\eta^{1/2}\exp(k\eta^2/2+q/\eta^2)\) for fixed real \(q\), with the same cutoff choices as above. Write \(h=\eta^{-2}\). In the variable \(x=\eta(\eta-s)\) their ratio expands as
\[
 \frac{v_q(s)}{v_q(\eta)}
 =e^{-kx}\left[1+h(kx^2/2-x/2)
     +h^2(k^2x^4/8-kx^3/4-x^2/8+2qx)\right]+o(h^2).
\]
For \(x\le\eta^{1/3}\), the Taylor error is bounded by \(Ch^3e^{-kx/2}\) times a polynomial in \(x\). It vanishes at least linearly in \(x\) for the finite-part difference with measure \(dx/x\). For \(x>\eta^{1/3}\), the ratio is bounded by \(Ce^{-kx/2}\) since \(s\) is bounded below by the regular start time. The integrals there are exponentially small. These bounds justify integrating the expansion.

The order \(h\) coefficient vanishes separately in \(\mathcal K_T+c\) and \(C\eta^2 u[v_q]\). Their order \(h^2\) coefficients are \(1/(8k^2)+2q/k\) and \(C[-3/(4k^4)+4q/k^3]\). In the latter integral the measure contributes \(x(1-hx)\,dx\). The remaining integral in \(\mathcal B\), before its minus sign, contributes \(h^2/(15k^2)\), by the same substitution in \((\eta/15)s^2\int_s^\eta t^{-5}dt\). Therefore
\[
 \frac{\mathcal L v_q}{v_q}
   =\eta^{-4}\left[\frac{1}{8k^2}-\frac{3C}{4k^4}
       -\frac{1}{15k^2}+2q\left(\frac1k+\frac{2C}{k^3}\right)\right]+o(\eta^{-4}).
\]
Choose sufficiently negative and positive \(q\) for the upper and lower comparisons, respectively. The upper comparison still grows faster than \(|G|\) after multiplication by \(\eta^{-4}\), so the same first-contact proof applies. The positive integral for \(u\) adds a factor asymptotic to \(1/(k^2\eta^2)\). This proves both estimates.

## Replay

The companion compares the first nonzero term of the retarded operator on the two growing bounds with direct quadrature. It also checks the sign of the Volterra kernel at the allowed initial-time threshold. [Causal linear radiation constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/413098de83b548d05cbf1065d9f2193e69859dca/experiments/quantum-geometry/radiation-linear-retarded-constraint/README.md)

~~~sh
python3 -B ch39-radiation-retarded-growth.py
~~~
