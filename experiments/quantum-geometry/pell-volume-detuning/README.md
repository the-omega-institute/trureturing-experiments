# Volume detuning of the mixed tensor resonance

Changing the log volume detunes the fixed-mass Pell resonances of the finite Einstein–æther mediator model. With wave number scale \(w\) along that family, the instantaneous volume-clock detuning decays as \(w^{-3/2}\), while the cubic coupling approaches a positive constant. The first derivative of an instantaneous projector dressing therefore cannot stay bounded as the cutoff includes successively larger triads. [Cubic mixed resonance and canonical chart](https://github.com/the-omega-institute/trureturing-experiments/pull/1771) · [Quadratic volume-clock normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1742)

## Canonical normalization at fixed volume

Use the logarithmic metric chart of the flat marked torus, with \(c_{13}=0\), zero shift, a homogeneous lapse \(N\), and the æther normal to the slices on the evaluated fields. Set \(s=e^{2a}>0\), where \(a=\frac13\log(\operatorname{Vol}/V_0)\) and \(V_0\) is the coordinate volume. The tensor polarization has metric \(\gamma=s\operatorname{diag}(e^{2Q},e^{-2Q},1)\) with \(Q(t,z)\). The mediator is a polar covector \(Y(t,x,z)\,dy\) of zero background value and zero acceleration coupling. Its projected divergence vanishes on these fields. At each frozen \(a\), the vacuum has an elliptic lapse and shift Hessian on nonzero spatial modes. Their linear sources vanish for a tensor plus this covector. Inserting their quadratic corrections therefore has zero cubic contribution on the prescribed fields, as at \(a=0\). The spatial translation reduction keeps the total momentum at zero.

The tensor kinetic term is \(M_P^2e^{3a}\dot Q^2/N\) for the diagonal plus polarization of norm \(\sqrt2\). Its spatial gradient term in the Lagrangian is \(-M_P^2Ne^a Q_z^2\). After multiplying the homogeneous constraint by \(e^{3a}\), the tensor Hamiltonian density is
\[
\frac{\Pi_Q^2}{4M_P^2}+M_P^2s^2 Q_z^2
\]
at quadratic order. The clock term is \(-bp_a^2\) with \(b=[18M_P^2V_0(2/3+c_2)]^{-1}\). The covector kinetic term in the Lagrangian has coefficient \(e^a e^{2Q}/(2N)\) because the spatial volume is \(e^{3a}\) and the inverse \(yy\) component is \(e^{-2a}e^{2Q}\). The \(xy\) curl contribution uses the product of the inverse \(xx\) and \(yy\) components, so it is independent of \(Q\). In the rescaled constraint the covector density is
\[
\frac12\left[
s e^{-2Q}\Pi_Y^2+
c^2s(Y_x^2+e^{2Q}Y_z^2)+M^2s^2e^{2Q}Y^2
\right].
\]
The instantaneous oscillator frequencies and Fourier configuration amplitudes in the free vacuum basis at this volume are
\[
\begin{aligned}
\Omega_T(k)&=s|k|,
& Q_k&:\quad \frac1{M_P\sqrt{4V_0\Omega_T(k)}},\\
\Omega_X(p)&=s\sqrt{c^2|p|^2+M^2s},
& Y_p&:\quad \sqrt{\frac{s}{2V_0\Omega_X(p)}}.
\end{aligned}
\]
The magnitude of the mediator momentum amplitude is \(\sqrt{\Omega_X(p)/(2V_0s)}\). At fixed \(a\) we normal-order the quadratic energy in the instantaneous oscillator basis. The result also allows a common bounded energy contribution, for instance a fixed occupation pattern or common shape energy on a compact interval. These conventions keep the denominators below independent of cutoff-dependent vacuum energy offsets.

## Detuning and the cubic entry

Fix the mediator speed and mass at \(c^2=1/4\), \(M^2=D^2/2\), with a positive integer \(D\). For each positive Pell pair \(x^2-3y^2=-2\) from \((1+\sqrt3)(2+\sqrt3)^j\), put
\[
w=Dy,\qquad K=(0,0,2w),\qquad p=(Dx,0,w),\qquad q=(-Dx,0,w).
\]
Reflecting the incoming tensor by \(K\mapsto -K\) supplies the untouched partner in both states. One state has the tensor pair \(K,-K\). The other replaces \(K\) by two mediator quanta \(p,q\) in the \(dy\) polarization. Each state has zero spatial momentum. The daughter frequency is \(sr\), where
\[
\delta=M^2(s-1),\qquad r=\sqrt{w^2+\delta}.
\]
Writing \(R\ge0\) for a common extra quadratic energy, the energies are \(E_i=4sw+R\) and \(E_f=2s(w+r)+R\). Thus the signed difference of the clock frequencies is
\[
\Delta_G=\frac{\sqrt{E_f}-\sqrt{E_i}}{\sqrt b}
=\frac{2s\delta}{\sqrt b\,(r+w)(\sqrt{E_f}+\sqrt{E_i})}.
\]

The cubic covector Hamiltonian is
\[
\int Q[-s\Pi_Y^2+c^2sY_z^2+M^2s^2Y^2]\,d^3x .
\]
For two distinct outgoing daughter momenta, the two orderings give a factor two. In the oscillator contraction, the \(\Pi_Y^2\) and \(Y_z^2\) products both carry a minus sign from their Fourier factors. The net coefficient is
\[
(H_3)_{fi}
=\frac{\Omega_X^2-c^2s^2w^2+M^2s^3}{M_P\sqrt{4V_0\Omega_T}\,\Omega_X}
=\frac{\sqrt{s}\,[\frac34w^2+M^2(2s-1)]}
{2\sqrt2 M_P\sqrt{V_0}\,r\sqrt w}.
\]
This is positive for all the indicated volumes and Pell pairs because \(w^2\ge 2M^2\). Any common extra occupations are unchanged in this entry. With \(G=\sqrt{H/b}\), the divided difference gives \((G_3)_{fi}=(H_3)_{fi}/[\sqrt b(\sqrt{E_f}+\sqrt{E_i})]\).

On a compact \(a\) interval and for uniformly bounded \(R\), the ratio \(r/w=1+O(w^{-2})\), while \((\sqrt{E_f}+\sqrt{E_i})/(4\sqrt{sw})=1+O(w^{-1})\). Consequently
\[
w^{3/2}\Delta_G=\frac{\sqrt s\,\delta}{4\sqrt b}+O(w^{-1}),
\qquad
(G_3)_{fi}=\frac{3}{32\sqrt{2b}M_P\sqrt{V_0}}+O(w^{-1}).
\]
The limit of the latter is \(9\sqrt7/64\) when \(c_2=13/12\). At \(a=0\) the detuning vanishes exactly, as required by the reference-volume resonance.

## Consequence for instantaneous projector dressing

Let \(P_0\) include the tensor-pair state and exclude the compared mediator state. Suppose a differentiable projection \(P_\lambda=P_0+\lambda P_1+o(\lambda)\) commutes through first order with \(G_0+\lambda G_3\) at one frozen volume. The selected entry of the differentiated commutator obeys \(\Delta_G(P_1)_{fi}=-(G_3)_{fi}\). For every fixed \(a\ne0\),
\[
|(P_1)_{fi}|
\sim\frac{3}{8\sqrt2\,M_P\sqrt{V_0}\sqrt{s}\,|M^2(s-1)|}\, w^{3/2}.
\]
Every cutoff containing the compared occupations therefore requires at least this asymptotic norm. The conclusion uses projectors that separate the parent tensor pair and its compared daughter state along the indicated sequence of growing cutoffs. A projector preserving a single fixed mode can instead use the divisor at that one wave number.

The same lower bound applies if a bounded first derivative can mix shape momenta. Compress its \(fi\) block to the same narrow interval in the common shape energy, centered at \(R_0\) in the observed window. Each diagonal clock energy varies there by \(O(\text{interval width}/\sqrt w)\). The compressed commutator thus has norm at most \((|\Delta_G(R_0)|+O(\text{interval width}/\sqrt w))\|P_1\|\). The compressed cubic entry acts by multiplication and approaches \(|(G_3)_{fi}(R_0)|\) as the window shrinks. Taking the width to zero at fixed \(w\) gives the bound without point evaluation of \(P_1\).

These are instantaneous generator statements. For completeness, in a real canonical oscillator with \(H_2=(A p^2+B q^2)/2\) and \(\Omega=\sqrt{AB}\), differentiating its annihilator in fixed \(q,p\) coordinates gives the squeeze coefficient \(\frac12\partial_a\log(\Omega/A)\). The coefficient is \(1\) in the tensor sector and \(M^2s/(2r^2)\) in the covector sector here. The moving oscillator basis contributes the corresponding quadratic connection to volume evolution, with vanishing direct entry for the selected change of one tensor and two mediator occupations. Finite-interval transport and the second-order clock equation require additional analysis.

## Exact replay

Take \(D=y=1\) and set \(M_P^2 V_0=1\) for the normalized replay. At \(s=1/8\) and \(s=17/8\) the daughter roots \(r\) equal \(3/4\) and \(5/4\). The replay chooses positive common extra energies giving rational \(\sqrt{E_i}\) and \(\sqrt{E_f}\), and checks both signed detunings, the cubic coefficients, and the squared dressing entries. At the tenth Pell step \(y=413403\), rational square-root enclosures verify the two nonzero-volume asymptotics at \(s=1/2,2\) and the growth of the lower bound.

~~~sh
python3 -B ch39-pell-volume-detuning.py
~~~
