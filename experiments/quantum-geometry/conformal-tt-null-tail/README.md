# Late transverse-traceless vacuum stress and compact wave powers

For a fixed conformal vacuum, consider the linear, one-loop, nonlocal tensor response to a smooth real transverse-traceless (TT) metric history \(h\) on spatial \(\mathbb R^3\). Take the support inside \([a,b]\times\overline B_R\) and assume no independent incoming state perturbation. Local terms vanish after \(b\). Write \(W=\partial_t^2-\Delta_x\), \(P=W^2h\), \(k=|q|\), and write \(P_x(u,q)\) for the unitary spatial Fourier transform. The earlier response calculation gives, for \(t>b\),
\[
G(t,q)=\int_a^b\frac{\cos(k(t-u))}{t-u}P_x(u,q)\,du.
\]
The mixed spatial stress in Fourier space is \(2b_0 a_{\mathrm{bg}}(t)^{-4}G(t,q)\), with \(b_0=1/(1920\pi^2)\) for one real massless conformally coupled scalar. All norms below sum the tensor components and use the Lebesgue measure in the comoving spatial variables. [Fixed-vacuum response](https://github.com/the-omega-institute/trureturing-experiments/blob/f8fef75397ba33fb835fd3751269e18b04ca9aad/experiments/quantum-geometry/conformal-vacuum-tt-return/README.md)

## Exact first surviving order

Use \(\widehat h(\omega,q)=\int e^{-i\omega u}h_x(u,q)\,du\). For \(h\ne0\), let \(m\) be the largest integer for which both functions \(\partial_\omega^j\widehat h(\pm k,q)\) vanish for \(j<m\) and all \(q\ne0\). Then
\[
\lim_{t\to+\infty} t^{m+3}\lVert G(t)\rVert_2
= \frac{2(m+2)!}{m!}
\left(\sum_{\pm}\left\|k^2\partial_\omega^m\widehat h(\pm k,q)\right\|_2^2\right)^{1/2}
>0. \tag{1}
\]
In particular the coefficient at \(t^{-3}\) is \(4(\sum_\pm\|k^2\widehat h(\pm k,q)\|_2^2)^{1/2}\): it is positive whenever the zeroth null restriction survives. For the expanding corrected radiation branch with \(a_{\mathrm{bg}}(t)/t\to A>0\) in conformal time, the mixed stress has exponent \(7+m\), with coefficient \(2b_0A^{-4}\) times the right side of (1). The corresponding Minkowski mixed stress with \(a_{\mathrm{bg}}=1\) has exponent \(3+m\). [Corrected radiation branch](https://github.com/the-omega-institute/trureturing-experiments/blob/67b742017742393aace6a7346c0afe0bcc6469d3/experiments/quantum-geometry/anomaly-radiation-tt-return/README.md)

Indeed, set \(M_{j,\pm}=i^j\partial_\omega^j\widehat P(\pm k,q)\). For any fixed \(N\), a finite geometric expansion of the Cauchy denominator gives
\[
G(t,q)=\frac12\sum_{j=0}^{N}t^{-j-1}
 \big(e^{ikt}M_{j,+}(q)+e^{-ikt}M_{j,-}(q)\big)+O_{L^2}(t^{-N-2}).
\]
The remainder is bounded by \(C_N t^{-N-2}\int_a^b\|P_x(u,\cdot)\|_2\,du\) for \(t>2\max(|a|,|b|)+1\). Since \(\widehat P=(k^2-\omega^2)^2\widehat h\), the moments through \(m+1\) vanish. At \(z_0=\pm k\) the multiplier has coefficient \(4k^2\) at degree two in \(\omega-z_0\), so
\[
M_{m+2,\pm}=i^{m+2}\,\frac{4k^2(m+2)!}{m!}\,
 \partial_\omega^m\widehat h(\pm k,q).
\]
If all orders vanished, the entire time Fourier transform would vanish for each \(q\ne0\), and Plancherel would give \(h=0\). Continuity for \(q\ne0\) turns a surviving derivative into a nonzero \(L^2\) profile. The interference integral between the two profiles tends to zero. In spatial polar coordinates it is the Fourier transform at \(2t\) of the \(L^1(dr)\) function \(r^2\int_{\mathbb S^2}\langle M_{m+2,+}(r\theta),M_{m+2,-}(r\theta)\rangle\,d\theta\), extended by zero to \(r<0\), where the inner product is linear in the first argument. The \(L^1\) bound follows from Cauchy–Schwarz. The limit is therefore \(\frac12(\sum_\pm\|M_{m+2,\pm}\|_2^2)^{1/2}\), which yields (1). The calculation uses the continuum \(\mathbb R^3\) spatial spectrum. [Analytic power derivative in Mathlib](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/Analysis/Calculus/IteratedDeriv/Analytic.lean#L31) · [Riemann–Lebesgue lemma in Mathlib](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/Analysis/Fourier/RiemannLebesgueLemma.lean#L212)

Each complex leading half-wave is also separately identifiable from the late field.
\[
\frac{2}{T}\int_T^{2T}t^{m+3}e^{\mp ikt}G(t,q)\,dt
 \longrightarrow M_{m+2,\pm}(q)\quad\text{in }L^2_q.
\]
The error in the inverse-time expansion is \(O(T^{-1})\) after averaging. The other half-wave has averaging multiplier of modulus at most \(1\), converging to zero for every \(k>0\). Dominated convergence with the square of the other profile proves the claim.

## Which histories cancel a specified number of orders?

For every integer \(n\ge0\), the following are equivalent:

1. \(\lVert G(t)\rVert_2=o(t^{-n-2})\).
2. Both null restrictions \(\partial_\omega^j\widehat h(\pm k,q)\) vanish for \(j<n\), for every \(q\ne0\).
3. \(h=W^n f\) for a smooth real TT history \(f\) supported in the **same** \([a,b]\times\overline B_R\).

The first equivalence follows from (1), including \(h=0\) directly. The wave multiplier gives 3 ⇒ 2. For 2 ⇒ 3, solve \(Wv=h\) with zero retarded data. After \(b\), for \(k>0\),
\[
 v_x(t,q)=\frac{e^{ikt}\widehat h(k,q)-e^{-ikt}\widehat h(-k,q)}{2ik}.
\]
For \(n>0\) this vanishes, so \(v=0\) after \(b\) by spatial Plancherel. Finite propagation first gives compact spatial support in the time band, and traces and divergences solve the zero-data homogeneous wave equation. Thus \(v\) is real, smooth and TT with compact spacetime support. To keep the same spatial ball, choose a unit vector \(\nu\) and set \(y=x\cdot\nu\). On \(y>R\) take the partial Fourier transform in time and the two orthogonal spatial coordinates. The result solves \(v_{yy}=(|q_{\rm tan}|^2-\omega^2)v\) on that half-line and is identically zero for large \(y\). ODE uniqueness and inverse Fourier transform give vanishing on \(y>R\). Intersecting the half-spaces \(y\le R\) proves the same-ball claim. Now \(\widehat h=(k^2-\omega^2)\widehat v\); the simple roots \(\pm k\) remove one order from the required null vanishing, so the argument iterates. [Earlier scalar one-step retarded division](https://github.com/the-omega-institute/trureturing-experiments/blob/9675c05bd0fbb7737a6ff5f47b804a4c64194cb1/experiments/quantum-geometry/radiation-wick-null-infinity/README.md)

Every exponent occurs in any time band and ball with nonempty interior. Fix a unit vector \(e\), \(u=k^2e-(q\cdot e)q\), \(v=q\times e\), and the polynomial symbol \(H(q)=u\otimes u-k^2v\otimes v\). It is real, even, symmetric, transverse and trace free, and is nonzero along any nonzero direction orthogonal to \(e\). Apply \(H(-i\nabla_x)\) to a real product of smooth bumps with nonzero integrals to get \(f\). Its Fourier transform has nonzero null restriction at sufficiently small nonzero \(q\perp e\). The histories \(W^n f\) stay in the same support, and at either such light-cone frequency have an exact order-\(n\) zero by the simple wave factors. [Earlier compact TT construction](https://github.com/the-omega-institute/trureturing-experiments/blob/d8bce4f5724b58ebf36213e8d5b2f6affede281e/experiments/quantum-geometry/radiation-tt-source/README.md)

This characterizes the late stress of prescribed compact histories in a particular response model. Existence and asymptotic behavior of the coupled semiclassical tensor evolution with compact external forcing remain open here.

## Reproduce

Run the script from this directory.

```sh
python3 ch39-conformal-tt-null-tail.py
```

The script checks rational enclosures for the first surviving moment at \(m=0,1,2,3\), at four signed frequencies. It integrates the complex moments of a positive compact polynomial fixture with exact rational bounds for the Taylor remainder of the exponential. It also checks the polynomial TT construction over exact integer directions. The finite calculations accompany the continuum norm, support and extraction proofs above.

The replay also compares the first moment on each of the two phase profiles
with the time transform of the metric history. Its rational enclosures
verify the factor of one half from the cosine decomposition before taking
the spatial norm.
