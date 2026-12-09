# Five optical screens with drifting regular curvature

The [three-screen readout](measurement-shell-optics.md) integrates the shell kick over the measurement window. A linear combination of two nested windows removes an unknown constant optical background on each side of the crossing. It also bounds the residual from a varying background and the attenuation of an extended shell.

## A signed kernel on the finite window

Let \(f=\log A\) be the log cross-section of a twist-free bundle without a caustic. On an affinely calibrated line, write its second derivative as a finite signed measure
\[
f''=\nu+q(s)\,ds .
\]
Here \(\nu\) is the localized optical impulse, with positive mass \(J\) for a defocusing kick. For a centered infinitesimal shell, \(\nu=J\delta_0\) and \(J=-\operatorname{tr}K\). The smooth-sided optical term is \(q=-R_{NN}^{\rm reg}-\operatorname{tr}(B^2)\), where \(B\) is the screen deformation matrix. To use a distributed shell, the assumed decomposition must include all changes of the optical response assigned to \(\nu\) or \(q\). [Fleury, Pitrou and Uzan, §III](https://arxiv.org/abs/1410.8473)

At spacing \(h>0\), evaluate
\[
F_h(f)=\frac{-f(-2h)/2+2f(-h)-3f(0)+2f(h)-f(2h)/2}{h}.
\]
This is twice the normalized three-screen difference at half-window \(h\) minus that at \(2h\). Integrating the three-screen tent on each window gives \(F_h(f)=\int W_h\,df''\), with
\[
W_h(s)=
\begin{cases}
1-\dfrac{3|s|}{2h},& |s|\le h,\\[3pt]
-1+\dfrac{|s|}{2h},& h\le |s|\le 2h,\\
0,& |s|\ge 2h .
\end{cases}
\]
Each half has integral zero. The positive half-line first moment is \(\int_0^{2h}sW_h(s)\,ds=-h^2/3\).

Suppose \(q\) is twice continuously differentiable up to zero on each half, with possibly different one-sided values and derivatives, and \(|q''|\le M\) on both halves. Taylor's formula with integral remainder on each half shows that
\[
\left|\int W_h q\,ds+\frac{h^2}{3}\bigl(q'(0^+)-q'(0^-)\bigr)\right|
\le \frac{Mh^3}{2}.
\]
Indeed, for \(0\le t\le2h\) the remainder kernel is \(P_h(t)=\int_t^{2h}(s-t)W_h(s)\,ds\). The integral of \(W_h\) from \(t\) to \(2h\) is nonpositive because the half-window has integral zero and the kernel changes sign once there. Thus \(P_h\) increases to zero. Its integral on the positive half equals \(\tfrac12\int_0^{2h}s^2W_h(s)\,ds=-h^3/4\). Apply the same argument to \(q(-s)\) and add. Constant \(q''=M\) attains the bound. Constant offsets on either side cancel, while an unbounded slope jump can produce an arbitrarily large nuisance signal.

With a bound \(D\) on the magnitude of the slope jump and an absolute log-area error at most \(\delta\) in each screen, the total additive uncertainty is
\[
B_h=\frac{Dh^2}{3}+\frac{Mh^3}{2}+\frac{8\delta}{h}.
\]
The last term is the sum of absolute screen coefficients times \(\delta\). The smooth bound applies to the actual combination of Ricci and shear terms. Between impulses the optical equation gives \(q'=-R'_{NN}+2\operatorname{tr}(B^3+B\mathcal R_{\rm reg})\). The jump \(B(0^+)-B(0^-)=-K\) can therefore contribute to \(D\) even when the regular Ricci term has no jump in slope.

## Finite-width response and decision threshold

If a one-sign pulse of mass \(J\) is supported within distance \(w\le h\) of the center and \(J\ne0\), its signed screen contribution is
\[
J\left(1-\frac{3}{2h}\frac{\int |s|\,d|\nu|(s)}{|J|}\right).
\]
The same expression describes timing error for a displaced point impulse. For \(0\le w<2h/3\) the response retains the sign, and its amplitude is at least \(\gamma|J|\) with \(\gamma=1-3w/(2h)>0\). An atom at an admissible endpoint attains this minimum. At \(2h/3\) the kernel has a zero, and pulses beyond this radius can reverse the expected reading. A centered uniform slab of half-width \(w\le h\) has mean absolute offset \(w/2\) and response factor \(1-3w/(4h)\).

A positive noisy reading above \(B_h\) excludes a zero or negative pulse in the stated model. A predicted positive pulse of mass \(J\) is guaranteed to clear that threshold if \(\gamma J>2B_h\). Both statements concern the finite screen window. In the centered thin limit with \(D=0\), \(M>0\) and \(\delta>0\), the sum of cubic drift and measurement terms is minimized at \(h=(16\delta/(3M))^{1/4}\), when the window fits inside the interval with verified regularity.

## Crossing offset and unresolved pulse width

When the regular background has a level and a slope jump at the actual crossing \(\sigma\), the offset reintroduces sensitivity to the level. The even extension of the remainder kernel is
\[
P_h(s)=
\begin{cases}
-h^2/3+s^2/2-|s|^3/(4h),& |s|\le h,\\
-(2h-|s|)^3/(12h),& h\le |s|\le2h .
\end{cases}
\]
It and its derivative vanish at the outer screens. Integrating by parts on both sides of \(\sigma\) gives the additional terms \(P_h(\sigma)[q']-P_h'(\sigma)[q]\). Since \(|P_h'(\sigma)|\le|\sigma|\) for \(|\sigma|\le h\), a calibrated level change bounds the contribution missed by a centered formula.

There is also exact ambiguity in the total pulse mass if its width is unknown. For a symmetric unit-mass profile supported in \([-h,h]\), write \(\mu\) for its mean absolute offset. With an unrestricted constant regular \(q\), its five screen values agree with those of a point pulse of mass \(J(1-3\mu/(2h))\) after adjusting the log-area intercept by \(J\mu/2\) and the quadratic coefficient by \(J\mu/(4h^2)\). The claim follows by evaluating \(J\,\mathbb E|s-X|/2\) on the five screens. In particular, split impulses at \(\pm2h/3\) can give exactly the same readings as a trace with zero impulse.

## Sharp ambiguity on the five prescribed screens

For a centered point impulse, arbitrary nonlinear estimation cannot improve \(B_h\) when only these five readings and the budgets are supplied. In the trace class
\[
f(s)=a+bs+cs^2+ds^3+\frac{F}{12}|s|^3+\frac{Q}{24}s^4+\frac{J}{2}|s|,
\qquad |F|\le D,\quad |Q|\le M,
\]
the readout returns \(J-Fh^2/3-Qh^3/2\). Set \(R=B_h\) and take
\[
f_+(s)=-\delta
       -\left(\frac{2\delta}{h^2}+\frac{Dh}{4}+\frac{7Mh^2}{24}\right)s^2
       +\frac{D}{12}|s|^3+\frac{M}{24}s^4+\frac{R}{2}|s|,
\qquad f_-=-f_+ .
\]
At the ordered screens, \(f_+\) has values \((-\delta,\delta,-\delta,\delta,-\delta)\). Both traces admit the same all-zero readings with allowed errors, and their jumps are \(+R\) and \(-R\). Thus any estimator makes error at least \(R\) on one trace. The outlying screens and the intermediate screens all enter this lower bound.

These traces can be realized in an optical geometry by an isotropic Jacobi map \(e^{f/2}I\), with regular tidal matrix \(-[f''/2+(f')^2/4]I\) away from zero and the corresponding impulse at zero. The map stays invertible on the entire window. This construction establishes ambiguity in the optical trace class. Independent matter or shear calibrations can further restrict that class.

## Frozen Gaussian comparison

In the [selected Gaussian measurement geometry](measurement-shell-averaging.md), use \(h=0.05L\) so that the outermost screens coincide with the earlier three-screen window. In dimensionless affine units with \(\varepsilon=Gm/(c^2 L)\), the shell contributes approximately \(7.2\varepsilon\) to \(F_h(f)\). The regular Ricci term alone changes this by at most \(\int |W_h|\,ds\) times the uniform regular Ricci bound. Here \(\int |W_h|\,ds=4h/3\), so the absolute change is less than \(2.0\times10^{-13}\varepsilon\). To interpret this estimate as a first-order optical prediction, take a parallel zeroth-order beam and a perturbative optical matrix so that \(\operatorname{tr}(B^2)\) enters at second order. For a non-perturbative application the shear and apparatus must be included in the independently calibrated budgets.

The replay independently assembles screen values from the second-derivative source and compares them with the signed-kernel integral and the sharp ambiguity examples. It uses the same normalization and prior Gaussian source code as the three-screen replay.

Run the replay with `python3 ch39-measurement-shell-five-screens.py`.
