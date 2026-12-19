# Lapse concentration in the large-amplitude radiation fan

The separating radiation fan becomes almost null at the large-amplitude cusp of the exact four-standing trace. In the edge region the material width of the fan tends to zero at the scale of the squared velocity deficit. At its center the proper particle density is smaller on a different scale. The symmetric constant-volume leaves approach two null segments joined at the center and spacelike exterior plateaus. On each leaf the lapse has a measure limit consisting of an ordinary density and an atom at the cusp label.

The calculation starts from the flat Riemann comparison for each fixed amplitude, with the conformal metric frozen at the cusp. The last step takes the large-amplitude limit of these comparisons. [Signed radiation fan](https://github.com/the-omega-institute/trureturing-experiments/pull/2799) · [Flat volume leaves](https://github.com/the-omega-institute/trureturing-experiments/pull/2813) · [Exact trace and cusp speed](https://github.com/the-omega-institute/trureturing-experiments/pull/2758)

## Two scales in the material fan

Use the unit flat comparison metric and normalize the initial material volume to one. Multiplying by the constant conformal factors restores the frozen physical metric below. Write \(c=1/\sqrt3\), \(p=1/c\), \(v_0>0\) for the initial right velocity, \(\delta=1-v_0^2\), and
\[
  u=e^{-\operatorname{artanh} v_0}=\frac{\sqrt\delta}{1+v_0},
  \qquad r=e^{-\operatorname{artanh} v},
  \qquad \kappa=\frac{1-c}{1+c}.
\]
On the right fan \(c\le\xi=x/t\le\xi_e=(v_0+c)/(1+cv_0)\), one has \(u\le r\le1\). The rarefaction law \(n/n_1=e^{p(\operatorname{artanh}v-\operatorname{artanh}v_0)}\) follows from \(n=(\rho/C_{\rm mat})^{3/4}\). Let \(D_0\) be the common initial material mass per coordinate volume. In the normalized flat comparison \(D=n\gamma\). The material coordinate \(Z=t\zeta\) is given by \(\zeta=(\xi-v)D/D_0\), which is increasing in \(\xi\). Thus
\[
 \begin{split}
  1-\xi&=\frac{2\kappa r^2}{1+\kappa r^2},\
  \frac n{n_1}&=(u/r)^p,\
  \frac{D}{D_0}&=(u/r)^{p+1}\frac{1+r^2}{1+u^2},\
  \zeta&=\frac{4c u^{p+1}r^{1-p}}
                {(1+u^2)(1+c+(1-c)r^2)} .
 \end{split}
\]
Set \(\sigma=n_c/D_0=2u^{p+1}/(1+u^2)\), where \(n_c\) is the central proper density. In the central strip \(\zeta=\sigma\xi\), with edge \(\zeta=c\sigma\). The exterior edge satisfies \(\zeta_e=c\delta/(1+cv_0)\). With \(r=u z\) and fixed \(z\ge1\), locally uniformly in \(z\),
\[
  \frac{1-\xi}{\delta}\longrightarrow \frac{\kappa z^2}{2},\qquad
  \frac{\zeta}{\delta}\longrightarrow \frac{c}{1+c}z^{1-p},\qquad
  \frac{D}{D_0}\longrightarrow z^{-p-1}.
\]
Thus the inner material width is of order \(\delta^{(p+1)/2}\) and the exterior edge lies at width of order \(\delta\). Their ratio tends to zero.

## Limit of the symmetric volume leaves

Parametrize each leaf by \(s=t\) at \(x=0\). In the right half, let \(b=\sqrt{1-(n/D_0)^2}\) and choose the Eulerian slope
\[
                       P_u(\xi)=\frac{v-b}{1-vb}.
\]
The left half is its reflection, with opposite slope. Since \(n\le n_1\) and \(v\le v_0\), the right branch satisfies \(-1<P_u\le0\) and is zero on the exterior. This is the same branch as the symmetric material-space Lipschitz leaf. Indeed \(V=D_0\sqrt{1-P_u^2}/(n\gamma(1-vP_u))=1\) and the spatial change of labels is increasing. The similarity representation is
\[
  t=sA_u(\xi),\qquad x=s\xi A_u(\xi),\qquad
  A_u(\xi)=\exp\left(\int_0^\xi\frac{P_u(q)}{1-qP_u(q)}\,dq\right),
  \qquad \xi\ge0 .
\]
For every \(0\le\xi<1\), the flat limiting velocity is strictly subluminal and \(b\to1\), so \(P_u(\xi)\to-1\). For \(\xi\ge1\) it is zero. The integrand is bounded by one in absolute value and is supported in \([0,1]\). Hence \(A_u\to A_\infty\) uniformly on the half-line, with
\[
         A_\infty(\xi)=(1+\min\{\xi,1\})^{-1}.
\]
The map \(\xi\mapsto \xi A_u(\xi)\) is strictly increasing, with derivative \(A_u/(1-\xi P_u)\) bounded below by a fixed positive number. This follows from the bounded exponent and the support of \(P_u\). Its inverse converges uniformly on compact intervals to the inverse of \(\xi A_\infty\). In Eulerian position,
\[
        \frac{t(s,x)}s \longrightarrow \max\{1-|x|/s,1/2\}
quad\text{locally uniformly in }x/s .
\]
In particular the limiting internal graph is null and occupies \(|x|<s/2\). The exterior keeps the limit height \(s/2\).

The material inner profile remains nontrivial at \(Z/(\sigma s)\) fixed. Parametrize it on the right half by \(0\le\xi<1\). Then \(t/s\to 1/(1+\xi)\) and
\[
 \frac{Z}{\sigma s}\ \longrightarrow\ \frac1{1+\xi}\,
   \begin{cases}
       \xi, & 0\le\xi\le c,\\
       \dfrac{2c r^{1-p}}{1+c+(1-c)r^2}, & c\le\xi<1.
   \end{cases}
\]
In the second line \(r\) is the corresponding limiting rapidity coordinate, determined by the first identity above. This profile is strictly increasing in \(\xi\) and ranges from zero to infinity. On \([0,c]\) this follows by differentiation. On the fan, the second line divided by \(1+\xi\) simplifies to \(c r^{1-p}/(1+c)\) since \(1+\xi=2/(1+\kappa r^2)\). It increases because \(p>1\) and \(r\) decreases. The convergence of the parameterizations is uniform on compact subsets of \([0,1)\); inverting yields local uniform convergence of the inner height profile. Its excess above \(1/2\) tends to zero at order \((Z/(\sigma s))^{-2/(p-1)}\) for large positive rescaled position.

## Lapse and its measure limit

For the unit flat metric the lapse at fixed Eulerian position is
\[
          N_u=\frac{g_s}{\sqrt{1-P_u^2}},\qquad
          g_s=A_u(1-\xi P_u) ,
\]
where \(g(s,x)=t(s,x)\) is the graph from above. It has the same value at the corresponding material position after the spatial coordinate change. On the central strip \(v=0\), so \(N_u=1/\sigma\) exactly: there \(P_u=-\sqrt{1-\sigma^2}\) is constant and \(g_s=1\). At any fixed \(0\le\xi<1\) on the right,
\[
                         \sigma N_u\longrightarrow r^{p+1}.
\]
Here use \(r=1\) in the central strip. In fact \(1-P_u^2=(1-v^2)(1-b^2)/(1-vb)^2\), so on the fan \(\sigma N_u=g_s\gamma(1-vb)r^p\). For fixed \(\xi<1\), \(g_s\to1\), \(\gamma(1-v)=r\), and \(b\to1\). The convergence is uniform on the closed half-line in \(\xi\) if the limit is set to zero on \([1,\infty)\). For the missing end, \(\gamma(1-b)\le C u^{2p+2}r^{-2p-1}\le C u\) on \(u\le r\le1\). Thus \(\sigma N_u\le C(r^{p+1}+u)\) there, and in the exterior \(N_u=A_u(\xi_e)\). This bounds the normalized tails. In particular the present family is positively nondegenerate at each fixed \(u>0\), with an upper lapse bound that diverges at high amplitude.

The central value is the exact supremum of the lapse at every fixed amplitude. On the right fan, \(v\) increases and \(b\) decreases. Hence \(P_u=(v-b)/(1-vb)\) increases from its central value to zero. Differentiating \(g_s=A_u(1-\xi P_u)\) inside the fan gives \(\partial_\xi g_s=-A_u\xi P_u'\le0\). At the same time \(\sqrt{1-P_u^2}\) increases. Their ratio is therefore at most its central value \(1/\sigma\), including on the exterior by continuity and constancy.

There is an exact Jacobian identity for the material lapse measure on a fixed clock leaf:
\[
                    N_u\,dZ=g_s\,dx.
\]
Indeed \(dZ/dx=(D/D_0)(1-vP_u)=\sqrt{1-P_u^2}\), by the volume equation. For each fixed \(s>0\), take a continuous compactly supported test in \(Z\). The material map along the leaf tends pointwise away from the two exterior edges to
\[
  Z_\infty(x)=
  \begin{cases}
      0,& |x|<s/2,\\
      x-\operatorname{sgn}(x)s/2,& |x|>s/2 .
  \end{cases}
\]
Inside, \(Z=t\zeta\) and \(\zeta\to0\). Outside, use the exterior law \(Z=x\mp v_0 t\). Also \(g_s\to1\) inside and \(g_s\to1/2\) outside. The test restricts \(x\) to a bounded interval independent of \(u\), since \(|x-Z|\le t\le s\). Bounded convergence paired with the exact Jacobian gives the local weak limit
\[
             N_u(s,Z)\,dZ\ \rightharpoonup\ \tfrac12\,dZ+s\,\delta_0 .
\]
Here \(\delta_0\) is the unit point mass at the cusp material label. The time integral against compact tests in \((s,Z)\) follows by the same bounded convergence argument for \(s\) in a compact interval. The atom is an integrated lapse surplus. Its mass is the Eulerian width \(s\) of the two internal null parts in the limiting graph.

## Conversion to the exact four-standing amplitude

Let \(\lambda\) denote the trace amplitude, \(U(0)<0\) the normalized shape minimum and \(B=\sqrt{X\lambda U''(0)}\,e^{-\lambda U(0)}\). The exact trace gives \(\delta\sim C_\delta B^{-6}\) with \(C_\delta=(12/(Y(0)^2+3))^3>0\). The preceding formulas give
\[
                  \sigma\sim 2^{-p} C_\delta^{(p+1)/2} B^{-3(p+1)} .
\]
The ratio \(\sigma\) here means proper density divided by the untilted reference density \(D_0/e^{G_c}\) when using the frozen physical metric. Thus that metric has \(n_c=(D_0/e^{G_c})\sigma\), with \(e^{G_c}=a_{\rm ref}^3\). In fixed longitudinal conformal units \(e^{\alpha_c}=a_{\rm ref}e^{\lambda U(0)}\). The physical lapse on a frozen leaf is \(e^{\alpha_c}N_u\). Its central value grows like a positive fixed multiple of
\[
              \lambda^{3(p+1)/2}\exp[-(3(p+1)-1)\lambda U(0)] .
\]
The normalization for the displayed lapse-measure limit is division by the frozen conformal factor \(e^{\alpha_c}\). All limits concern this sequence of frozen comparisons of the exact cusp. The curved material construction at fixed amplitude gives a local clock with coefficient bounds that can depend on amplitude. Quantitative validity of a joint large-amplitude and curved short-time scaling is a further question.

## Replay

The standard-library script checks the source digests, the two material fan edges, and the lapse measure on three compact tent tests by quadrature. The limit formula above follows from the exact Jacobian and bounded convergence.

~~~sh
python3 ch39-radiation-null-fan-lapse-concentration.py
~~~

Use `--sources PATH` if the source experiments are outside the sibling directories.
