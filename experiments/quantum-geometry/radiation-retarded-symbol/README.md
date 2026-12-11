# Poles and the causal inverse of the radiation growth symbol

The homogeneous radiation growth experiment yields the positive proper-time rate \(p_*\) defined by \(p_*^2\log(p_*/\mu)=C\), with \(C=24/(\kappa\mathfrak h)>0\) and the invariant scale \(\mu>0\). Consider the time-translation-invariant response obtained by retaining the limiting symbol, \(D(p)=p^2\operatorname{Log}(p/\mu)-C\), where \(\operatorname{Log}\) is the principal logarithm. This is the frozen proper-time response. Its complex poles and spectral remainder can be computed exactly. The expanding radiation equation has time-dependent coefficients and is treated separately in the growth proof.

There are three simple zeros of \(D\) on its cut plane. One is the positive root \(p_*\). The other two form a conjugate pair \(p_\pm\) in the left half-plane. In particular every complex characteristic of this frozen causal symbol in the closed right half-plane is accounted for by the single positive root.

## The zeros on the principal sheet

For \(p=r e^{i\theta}\) with \(0<\theta<\pi\), put \(\ell=\log(r/\mu)\). The imaginary part of \(D(p)=0\) gives \(\ell=-\theta\cot(2\theta)\) whenever \(\sin(2\theta)\ne0\). At \(\theta=\pi/2\) its imaginary part is \(-r^2\pi/2\), so there is no zero. In the remaining cases the real equation becomes
\[
 \frac{C}{\mu^2}=-\frac{\theta}{\sin(2\theta)}
                  \exp[-2\theta\cot(2\theta)] .
\]
The right side is negative for \(0<\theta<\pi/2\). In the left half-plane put \(\varphi=2\theta\in(\pi,2\pi)\). The logarithmic derivative of the positive right side with respect to \(\varphi\) is
\[
 \frac1{\varphi}-2\cot\varphi+\varphi\csc^2\varphi
 =\frac{(\varphi\cot\varphi-1)^2+\varphi^2}{\varphi}>0 .
\]
Its limits are zero and infinity before taking the logarithm. Thus exactly one upper-left zero exists, and the lower-left zero is its conjugate. The positive real root follows by monotonicity above \(\mu\). All zeros are simple because \(D'(p)=p[1+2\operatorname{Log}(p/\mu)]\), whose only zero off the cut is positive real with \(\operatorname{Log}(p/\mu)=-1/2\), where \(D(p)<0\).

## Retarded inverse and its late tail

For \(j=*,+,-\), let \(A_j=1/D'(p_j)\). On the cut plane,
\[
 \frac1{D(p)}
 =\sum_{j=*,+,-}\frac{A_j}{p-p_j}
       +\int_0^\infty\frac{\rho(s)}{p+s}\,ds,
 \qquad
 \rho(s)=
 \frac{s^2}{[s^2\log(s/\mu)-C]^2+\pi^2s^4}.
 \tag{1}
\]
The representation follows from Cauchy's formula applied around the cut and the three poles. At large radius the reciprocal is \(O(|p|^{-2}/\log|p|)\) uniformly on the cut plane. At zero it tends to \(-1/C\), so the small circle vanishes. On the upper bank at \(-s+i0\), the imaginary part of \(1/D\) is \(-\pi\rho(s)\). The pole terms have the stated residues. The cut integral is absolutely convergent since \(\rho(s)=O(s^2)\) at zero and \(O(s^{-2}\log^{-2}s)\) at infinity. In fact \(\int s\rho(s)ds<\infty\) as well.

For \(t>0\) the causal kernel determined by this transform is
\[
 r(t)= A_*e^{p_*t}+2\operatorname{Re}(A_+e^{p_+t})
                         +\int_0^\infty e^{-st}\rho(s)\,ds .
 \tag{2}
\]
Taking the one-sided Laplace transform in \(\operatorname{Re}p>p_*\) verifies (1) directly. The formula has \(r(0)=r'(0)=0\). Multiplying (1) by \(p\) and sending \(p\to+\infty\) gives \(\sum_j A_j+\int\rho=0\). Subtract those terms from (1), multiply by \(p^2\), and use the first moment bound to get \(\sum_j p_j A_j-\int s\rho(s)ds=0\). They give the two stated initial values by dominated convergence.

The bounded remainder \(r(t)-A_*e^{p_*t}\) satisfies
\[
 r(t)-A_*e^{p_*t}\sim\frac{2}{C^2 t^3}\quad(t\to\infty).
 \tag{3}
\]
The conjugate modes decay exponentially. Since \(\rho(s)/s^2\to1/C^2\) at zero, scale \(s=x/t\) in a fixed small interval. Dominated convergence gives \(\int_0^\infty x^2 e^{-x}dx/C^2=2/C^2\), and the integral beyond the interval is exponentially small. This tail comes from the continuous part of the retarded response.

## Which smooth sources excite the growing pole

Let \(f\) be a smooth compactly supported proper-time source on the positive half-line. For \(t\) beyond its support, the causal response \(r*f\) has growing coefficient \(A_*\int e^{-p_*s} f(s)ds\). The causal response is bounded exactly when this single weighted moment vanishes. In the bounded case, if the ordinary integral of \(f\) is nonzero, the response is asymptotic to \(2\int f/(C^2t^3)\) by (3), uniformly across translations by the compact support. If the first nonzero ordinary moment is \(m_n=\int s^n f(s)ds\), the stable response is asymptotic to \((n+1)(n+2)m_n/(C^2t^{n+3})\). The cut integral contains the factor \(\int e^{s v}f(v)dv=m_n s^n/n!+O(s^{n+1})\) at \(s=0\), and the rescaling in (3) now gives \(\Gamma(n+3)/n!\).

For general \(f\), the inverse using the stable remainder causally and the positive pole toward the past has pole term \(-A_*\int_t^\infty e^{p_*(t-s)}f(s)ds\). It is bounded and differs from the retarded response by the homogeneous exponential times \(-A_*\int e^{-p_*s}f(s)ds\). Hence zero response throughout the incoming interval and absence of the late exponential are compatible exactly when the weighted moment vanishes. These conclusions apply to the frozen symbol. For the original time-dependent constraint a separate argument is required to construct the corresponding source functional.

## Connection to the expanding model

The change to proper time also gives an exact variable-coefficient equation. Write \(t=A\eta^2/2\), \(q=As^2/2\) and \(W(t)=\eta^{-1/2}V(\eta)\). Use a fixed proper-time subtraction length \(T_0>0\) in the causal finite part. The exact conjugated operator acting on \(W\) is the sum of
\[
  \mathcal K_{T_0}W+
    [\log(\mu T_0)+\gamma_{\rm E}]W+
      C\int_{t_i}^t(t-q) W(q)\,dq
\]
and the integral with kernel
\[
 \frac{\cosh(\tfrac14\log(t/q))-1}{t-q}
 +C(t-q)\,[\operatorname{sech}(\tfrac14\log(t/q))-1]
 -\frac{t^{1/4}}{120q^{5/4}}\left[1-\left(\frac qt\right)^2\right].
 \tag{4}
\]
The first displayed operator has Laplace symbol \(\log(\mu/p)+C/p^2=-D(p)/p^2\). Equations (1)–(3) describe the kernel for the normalized symbol \(D\). In a distributional inverse for the integrated equation its impulse response is \(-r''\), since \(r(0)=r'(0)=0\). In particular the growing-pole compatibility condition on a compact forcing is the same.

To obtain (4), changing variables in \(\eta^{-1/2}V(s)\,ds/(\eta-s)\) gives \(\cosh(\tfrac14\log(t/q))W(q)\,dq/(t-q)\). The near-end cutoff in conformal time \(\delta\) becomes \(A\eta\delta+O(\delta^2)\) in proper time. The subtraction difference therefore supplies the local shift \(\log(T_0/(A\eta T))\). This cancels the time-dependent logarithm in the local coefficient. Changing variables in the positive integral \(CA^2\eta^2u\) gives \(C(t-q)\operatorname{sech}(\tfrac14\log(t/q))W(q)\,dq\). Changing variables in its subtracted term \(-\eta\int u'(s)s^{-3}ds/15\) gives the last term of (4). The incoming scale is regular with \(t_i>0\).

On \(q\ge t/2\) the first two terms of (4) are bounded in absolute value by constants times \((t-q)t^{-2}\) and \((t-q)^3t^{-2}\), and the third by a constant times \((t-q)t^{-2}\). On \(q<t/2\) with \(q\ge t_i\), the kernel has at most polynomial growth in \(t\). Hence each row integrated against \(e^{-a(t-q)}\) has norm \(O(t^{-2})\) for every fixed \(a>0\). This identifies the frozen symbol through an exact conjugation and quantifies the error in a growing weighted norm. Constructing a stable causal source space for the variable-coefficient problem requires control of this remainder on that space.

## The growing coefficient in the expanding model

Let \(\widehat G(t)=\eta^{-1/2}G(\eta)\) be the conjugated source of the integrated constraint. Assume the external source \(S\) is smooth and compactly supported strictly after the regular initial time. Then \(\widehat G\) has polynomial growth. Denote by \(\mathcal E\) the Volterra operator with kernel (4). Write \(a_*=-p_*^2 A_*\) and
\[
 k_{\rm s}(x)=-2\operatorname{Re}(p_+^2 A_+e^{p_+x})
               -\int_0^\infty s^2\rho(s)e^{-sx}\,ds,\qquad x>0 .
\]
This is an integrable kernel, since the integral of the absolute cut term over time is \(\int_0^\infty s\rho(s)ds\). The integrated symbol has causal inverse \(a_* e^{p_*x}+k_{\rm s}(x)\). The original causal equation has the equivalent convolution form
\[
 W=(a_*e^{p_*\cdot}+k_{\rm s})*(\widehat G-\mathcal E W).
 \tag{5}
\]
On finite intervals the causal solution already constructed is unique. This equivalence uses the zero incoming extension, the Laplace convolution identity, and arbitrary continuations of the functions beyond the observation interval.

The following limit exists and gives a linear functional of the source:
\[
 \mathcal P(S)=\lim_{t\to\infty}e^{-p_*t}W(t)
 =a_*\int_{t_i}^\infty e^{-p_*q}[\widehat G(q)-(\mathcal E W)(q)]\,dq .
 \tag{6}
\]
The normalized solution equals \(\mathcal P(S)+O(t^{-1})\). To see this, first solve (5) on a late interval \([T,\infty)\) in the space \(X_{p_*}\) with norm \(\sup_{t\ge T} e^{-p_*(t-T)}|W(t)|\). Subtract a smooth cutoff of the known causal finite-interval solution. Choose the cutoff equal to one through \(T\) and for a short interval beyond \(T\), and equal to zero beyond a later finite time. This leaves a zero-history unknown \(U\) on \([T,\infty)\). The new forcing \(f\) is \(\widehat G\) minus the full variable-coefficient operator on the cutoff solution, and has polynomial growth. It vanishes near \(T\). Only the kernel acting on the new unknown is truncated to \(q\ge T\), yielding \(\mathcal E_T\).

The exponentially weighted row bound for \(\mathcal E_T\) in \(X_{p_*}\) is \(C_0 t^{-2}\). The normalized growing-exponential part of the causal convolution inverse contributes at most \(|a_*|C_0/T\) to the operator norm of its composition with \(\mathcal E_T\). The contribution of \(k_{\rm s}\) is \(O(T^{-2})\), because its exponentially weighted kernel is integrable. For large \(T\) the resulting map is a contraction and gives the actual solution by finite-interval uniqueness. Adding back the cutoff shows that \(W\) has finite \(X_{p_*}\) norm. Thus \(e^{-p_*q}(\widehat G-\mathcal E W)(q)=O(q^{-2})\) at late times. In (5), the normalized growing part tends to (6), with an \(O(t^{-1})\) error from its missing upper integration tail. The normalized \(k_{\rm s}\) part is \(O(t^{-2})\) plus an exponentially small term, by dividing its convolution at \(q=t/2\).

The first correction to the normalized amplitude is also fixed by the near-diagonal kernel. For proper-time lag \(x=t-q\), multiplying (4) by \(t^2\) and holding \(x\) fixed gives \(7x/480-Cx^3/32\). On \(x\le t/2\) a bound \(C_1(x+x^3)\) dominates the scaled kernel, and the remaining exponentially weighted tail vanishes. Since \(e^{-p_*q}W(q)\to\mathcal P(S)\), dominated convergence yields
\[
 t^2e^{-p_*t}(\mathcal E W)(t)\ \longrightarrow\
 \mathcal P(S)\Lambda,\qquad
 \Lambda=\frac{7}{480p_*^2}-\frac{3C}{16p_*^4}.
\]
The normalized source is exponentially small. Integrating the remaining \(q^{-2}\) term in the growing convolution gives
\[
 e^{-p_*t}W(t)=\mathcal P(S)\left(1+\frac{a_*\Lambda}{t}\right)+o(t^{-1}).
\]
The stable convolution contributes only \(O(t^{-2})\) in this normalization.

If \(\mathcal P(S)\ne0\), the original relative metric perturbation satisfies
\[
 u(\eta)\sim\frac{\mathcal P(S)}{A^2p_*^2}
                  \eta^{-3/2} e^{p_* A\eta^2/2}.
\]
Indeed \(V(\eta)=\eta^{1/2}W(A\eta^2/2)\). In the integral for \(u\), change variables to \(x=\eta(\eta-s)\). The ratio of the leading profile at \(s\) to that at \(\eta\) tends to \(e^{-A p_*x}\), and the remaining integral gives \(1/(A^2p_*^2\eta^2)\) by dominated convergence. The earlier two-sided bound for compact nonpositive sources with the stated initial-time condition makes \(\mathcal P\) strictly positive on such sources, so it is a nonzero functional.

## Compatibility with subexponential growth

For \(0<a<p_*\), define the inverse on \(X_a\) by
\[
 (\mathcal BF)(t)=\int_T^t k_{\rm s}(t-q)F(q)dq
                    -a_*\int_t^\infty e^{p_*(t-q)}F(q)dq .
 \tag{7}
\]
Its operator norm is bounded by \(\|k_{\rm s}\|_1+|a_*|/(p_*-a)\). The map \(U\mapsto\mathcal B(f-\mathcal E_T U)\) is a contraction on \(X_a\) for a sufficiently late cutoff, so there is one fixed point in this space. Equation (7) differs from the causal convolution by an exponential with coefficient \(-a_*\int_T^\infty e^{-p_*(q-T)}F(q)dq\).

For the causal solution, if (6) is zero, that integral is zero for \(F=f-\mathcal E_T U\). This follows by applying the same normalized convolution limit to \(U\), whose normalized limit equals the one of \(W\) up to the fixed time-origin factor. Hence the causal solution also solves the fixed-point equation with (7). Although \(\mathcal B\) acting alone need not be bounded at \(a=p_*\), its composition with \(\mathcal E_T\) is small on \(X_{p_*}\). Its advanced part is bounded by \(|a_*|\int_t^\infty C_0 q^{-2}dq\) in the normalized norm. Its causal stable part is bounded by \(O(T^{-2})\). The term \(\mathcal B f\) belongs to \(X_{p_*}\) because \(f\) is polynomially bounded. Therefore the thin-weight fixed point and the actual solution agree by uniqueness in \(X_{p_*}\). Conversely any causal solution belonging to an \(X_a\) with \(a<p_*\) has zero normalized limit in (6).

Thus the sources with causal response bounded by \(O(e^{at})\) for every \(a>0\) form the kernel of the single nonzero functional (6). This describes a subexponential bound and leaves the finer late-time behavior of the compatible solutions open.

## Replay

The companion checks all three roots, the cut representation at three complex arguments, and the normalization of the polynomial tail for three parameter choices. It also compares the three proper-time kernels against the original conformal kernels at three time pairs. The fixed-point estimates above establish the compatibility condition. [Invariant proper-time growth rate](https://github.com/the-omega-institute/trureturing-experiments/blob/02d40e15f9bd59b05178895d47d23e9f033c52eb/experiments/quantum-geometry/radiation-retarded-counterterms/README.md)

~~~sh
python3 -B ch39-radiation-retarded-symbol.py
~~~
