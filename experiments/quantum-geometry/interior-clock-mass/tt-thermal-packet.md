# Packet identification on a calibrated thermal background

A real thermal population in the **received mode** changes the number of preparations needed to identify an incident one-quantum packet. For fixed added mean occupation $n>0$ and small squared mode transmission $s$, the worst-case number of independent packets at fixed error is of order $s^{-4}$. The competitor can have the same incident mean energy and exactly the same first clock world matrix. The receiver may perform any joint measurement on the received packets. A calibrated pair of ordinary Ramsey fringes attains the exponent. With a vacuum background the corresponding ideal number receiver attains order $s^{-2}$. [Vacuum-background experiment](https://github.com/the-omega-institute/trureturing-experiments/pull/1358)

## Channel and matching preparation

Apply pure loss of transmission $s$ followed by an independent circular Gaussian displacement with $\mathbb E|z|^2=n$. Equivalently, mix the input with a thermal oscillator of mean occupation $n/(1-s)$ on a beam splitter of transmission $s$. The symmetric characteristic function of the input vacuum at the receiver is $V(r)=\exp[-(n+1/2)r^2]$. Prepare the same input mode and the same independent environment each trial. Both the loss port and any purification or classical record of the thermal displacement remain inaccessible to the receiver. An uncorrelated private ancilla and collective measurements on the outputs are allowed. Detector dark events occur downstream of state preparation and require a separate receiver model. [Thermal Gaussian channels, one-mode attenuation](https://arxiv.org/abs/quant-ph/0607051) · [Detector dark-count analysis](https://github.com/the-omega-institute/trureturing-experiments/issues/1354#issuecomment-7461065169)

A single quantum gives $M(r)=(1-sr^2)V(r)$. Choose the positive solution of $M(r)=1/2$ and put $t=sr^2$. Then $0<t<1/2$. An incident classical mixture draws $\alpha$ with independent centered Gaussian real and imaginary parts of respective variance $1-b$ and $b$, with

$$b=-\log(1-t)/(2t).$$

Here $1/2<b<\log 2<1$, and $\mathbb E|\alpha|^2=1$. Thus both sources carry mean energy $\hbar\omega$ above vacuum in the same mode. Energy fluctuates between classical preparations. Their received mean occupation is $s+n$. At real $r$ the classical drive gives $\mathbb E e^{-2ir\sqrt{s}\operatorname{Im}\alpha}=\exp(-2tb)=1-t$. Both full first fringes are real and equal $1/2$, giving diagonals $1/2$ and off-diagonals $1/4$ in the balanced clock record.

## What any joint receiver can distinguish

Write $G_n(z)=e^{-|z|^2/n}/(\pi n)$ and $h=s/n$. The one-quantum output has Glauber–Sudarshan density $P_Q=G_n[1+h(|z|^2/n-1)]$, obtained by applying $1+s\partial_z\partial_{\bar z}$ to the blank density. This is nonnegative for $s\le n$. The competitor has an elliptical Gaussian density $P_C$. In the coordinates $(X,Y)=\sqrt{2/n}(\operatorname{Re}z,\operatorname{Im}z)$, the blank variances are one and the competitor variances are $v_x=1+2h(1-b)$, $v_y=1+2hb$.

The Pearson divergence $D=\int(P_Q-P_C)^2/P_C\,d^2z$ has a finite expression. Set $\tau_j=v_j/(2v_j-1)$. In $P_Q^2/P_C$, the product of Gaussian factors is a Gaussian with coordinate variances $\tau_j$, multiplied by $\prod_j v_j/\sqrt{2v_j-1}$. Integrating the remaining squared polynomial gives

$$1+D=\prod_j\frac{v_j}{\sqrt{2v_j-1}}\left[
 \left(1-h+\frac h2\sum_j\tau_j\right)^2+
 \frac{h^2}2\sum_j\tau_j^2\right].$$

For fixed $n>0$, let $r_0^2=\log 2/(n+1/2)$. Since $b=1/2+sr_0^2/4+O(s^2)$, expansion yields

$$D=h^4\big[1+(nr_0^2/2)^2+O(h)\big].$$

One can check the coefficient from the density difference. Under the standard normal blank let $U=(X^2+Y^2)/2$. The order-$h^2$ difference, divided by the blank, is the negative sum of $1-2U+U^2/2$ and $(nr_0^2/4)(Y^2-X^2)$. The two terms are orthogonal by exchange symmetry. Their squared norms are $1$ and $(nr_0^2/2)^2$.

A classical draw of $z$ followed by preparation of $|z\rangle$ produces each physical output. Data processing and Cauchy–Schwarz bound the total variation of outcomes of any measurement on $N$ independent outputs by $\tfrac12\sqrt{(1+D)^N-1}$. To keep both decision errors at most $\delta<1/2$ this variation must reach $1-2\delta$. Hence $N\ge\log(1+4(1-2\delta)^2)/\log(1+D)$, of order $s^{-4}$. The argument exhibits one matched classical opponent. Separate blank trials carry the same state under both hypotheses.

## An operational upper bound

Use fresh packets at $r$ and $2r$ and independent blank trials with the same thermal channel. Write $V_1=V(r)$, $V_2=V(2r)$ and $M_j$ for the real parts of the two signal fringes. They are signed, binary-port means. A positive coherent input on this common background gives $c_j=M_j/V_j=\mathbb E\cos(j\phi)$ at one real probe phase. Thus $1+c_2-2c_1^2\ge0$. This holds for every positive input distribution, including inputs with arbitrary intensity tails or nonzero imaginary fringes. The one quantum gives $c_1=1-t,\ c_2=1-4t$. The difference from the boundary is $-2t^2$. [Calibrated harmonic readout](tt-calibrated-harmonics.md)

For an explicit design compute $T=(V_2+M_2)V_1^2-2M_1^2V_2$ from the four sample means. The null has $T\ge0$, and the quantum target gives $T=-g$ with $g=2t^2 V_1^2V_2$. Decide for the one quantum when the estimate falls below $-g/2$. On the cube of possible means the sum of the four absolute first derivatives is at most 11. If $m$ trials per block satisfy $m\ge2(22/g)^2\log(8/\delta)$, four Hoeffding bounds control either decision error by $\delta$. As $s\to0$, $V_1\to1/2$ and $V_2\to1/16$, so the trial count is $O(s^{-4})$. This is a conservative sufficient count. Two blocks use signal and two use blank. The calculation presumes known channel parameters for choosing the settings and decision threshold.

For $n=1,s=0.01$, the all-measurement bound requires at least **142,558,986** signal packets at 5% error. The four-block construction gives $1.072\times10^{16}$ trials per block. The [replay](tt_thermal_packet.py) evaluates the exact integral by Gaussian moments and independently by two-dimensional quadrature at two resolutions, at $n=0.2,1,3$. It produces these design counts and tests the limiting coefficient.

At $s\le n$ an observer allowed to choose any positive coherent mixture **at the output** can reproduce the one-quantum output state exactly. The rejection uses the constraint that a positive input passes through the same independent thermal channel as the blank. A source-dependent change in the bath, correlated preparations, or access to a bath record changes the identification problem. The fixed-$n$ exponent need not hold if $n$ tends to zero with $s$. These counts are model predictions for a specified mode, with its source, geometry, channel and Ramsey calibration supplied separately.
