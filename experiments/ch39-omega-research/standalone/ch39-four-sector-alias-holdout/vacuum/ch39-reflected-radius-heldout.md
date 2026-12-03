# The fixed reflected action on the held-out zero 766838725799

The action calibrated at zero \(2852211511\) fails two necessary conditions for a physically tested vacuum on the holdout. Let \(x=\log(M/M_0)\) with \(M_0=2\times10^{16}\) GeV, \(H=I+\mathbf 1\mathbf 1^t\), \(e=(0,0,1,-1)\), and \(b_0=d e\) with the held-out difference clock \(d\). Throughout
\[
 |x|\le 1/5,\qquad \|b-b_0\|_H\le 2\times10^{-5},
\]
adding an infinitesimal prime-three share to pure two strictly lowers the potential. At every local minimum over finite prime shares, \((\partial_x-12)V>10^{-13}\) in units of \(M_0^4\). Radial stationarity there requires \(V<-10^{-13}/12\). The Wilson region contains \(\|b-d_*e\|_H\le 10^{-5}\) about the original reference phases, with \(d_*\) the reference difference clock. The proof uses necessary conditions on the action itself throughout this region. [Fixed action](https://github.com/the-omega-institute/trureturing-experiments/blob/1a0d471afb998e76471822706e48643404d6bf94/experiments/ch39-omega-research/replay/ch39-reflected-shared-radius.md) · [Holdout input](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md)

## Action and calibration

Let \(b_+=b\), \(b_-=2b_0-b\), and \(\theta_i=(b_i)_3\) for \(i\in\{+,-\}\). Write \(\lambda=1/20000000\), \(T=29/21\), \(\tau=T\lambda^2\), and \(\alpha=\tau e^{10x}\). For a finite probability vector \(r\) over prime labels, with \(\gamma\) the zero height, define
\[
 \begin{aligned}
 k_{ipj} &= \frac{e^x}{T\lambda}
  \Re\big[(e^{2\pi i\theta_i}-1)\exp(i\gamma\log p+2\pi i j/3)\big],\\
 Z_i^{(p)}&=\frac{1}{19p}\sum_{j=0}^2 m_j e^{k_{ipj}},
 \qquad (m_0,m_1,m_2)=(7,6,6),\qquad Z_i=\sum_p r_p Z_i^{(p)},\\
 B_i&=U(x,b_i)-\alpha\log Z_i,\qquad
 L=-\log\frac{e^{-B_+}+e^{-B_-}}2,\qquad
 V=a e^{4x}+c e^{12x}+L .
 \end{aligned}
\]
Here \(U\) is the original matter winding potential on the stable first-clock background with the original shape, masses and field table. The two-register acceptance factor is \(1/p\). The reflection weight is \(1/2\) and \(K=1\). At the reference reflection center the two branches coincide with the pure-two potential \(B_*\). The reference equations \(V_*=5\times10^{-16}\), \(V_x=0\) at \(x=0\) fix
\[
 Q=\partial_x-12,\qquad 8a=12V_*+(QB)_*,\qquad c=V_*-B_*-a.
\]
The same \(a,c\) enter the holdout, and \(Q\) cancels the \(c e^{12x}\) term identically. The source uses fixed masses in the vacuum potential and varies the top input in the gauge flow over \([0.86198,0.86213]\) at 1 TeV. The bounds below hold for every top choice in that prescription. [Equal reflection](https://github.com/the-omega-institute/trureturing-experiments/blob/1a0d471afb998e76471822706e48643404d6bf94/experiments/ch39-omega-research/replay/ch39-clock-reflected-sign-vacuum.md) · [Residue normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/1a0d471afb998e76471822706e48643404d6bf94/experiments/ch39-omega-research/replay/ch39-finite-residue-prime-vacuum.md) · [Four-angle extension](https://github.com/the-omega-institute/trureturing-experiments/blob/1a0d471afb998e76471822706e48643404d6bf94/experiments/ch39-omega-research/replay/ch39-outer-four-wilson-vacuum.md)

The replay checks consecutive full-strip counts and opposite Hardy signs at the two published dyadic endpoints for each zero. It recomputes the first clock \(\{(\theta_{724}-\theta_{244})\gamma/(2\pi)\}\) and the negative centered lift of \((\theta_{804}-\theta_{724})\gamma/(2\pi)\), where \(\theta_j=\arccos(1-j/1734)\). The first clocks are about \(0.66082244122865\) and \(0.66081926349674\), on the same stable branch. The difference clocks are about \(+93.4152325955\) and \(-6485.38108460\) nanoturns. The holdout prime-two and prime-three phase turns are approximately \(-0.24881112775433\) and \(-0.38049710340349\).

## A descent direction from pure two

Set \(s_i=2e^x|\sin(\pi\theta_i)|/(T\lambda)\) and \(\pi_i=e^{-B_i}/\sum_h e^{-B_h}\). Then \(|k_{ipj}|\le s_i\). The replay computes the diameter-12 sum of \(q_*^{-3}\) and adds the tail \(80/12^2+20/12^4\). In the original Hessian estimate the factor \(2214=60+1194+960\) accounts for the light scalars, heavy scalars and absolute fermion bound. Bounding positive-mass kernels by their zero-mass values gives \(\|D_b^2U\|_H<17e^{12x}\) throughout. The half-integral spin and real winding coefficients give \(U(x,-b)=U(x,b)\).

Write \(h=b-b_0\). Subtract \(U(x,h)=U(x,-h)\) and integrate the difference of the gradients on the translations by \(b_0\) to obtain
\[
 |U(x,b_0+h)-U(x,b_0-h)|\le 2\|D_b^2U\|_{H,\sup}\|b_0\|_H\|h\|_H .
\]
Also \(|\log Z_+-\log Z_-|\le s_++s_-\), since \(\log\sum_p r_p/p\) cancels in the difference of the two exponent bounds. Together these give \(|B_+-B_-|<6.870\times10^{-8}\) and hence \(\pi_i>0.49\). [Matter Hessian and symmetries](https://github.com/the-omega-institute/trureturing-experiments/blob/1a0d471afb998e76471822706e48643404d6bf94/experiments/ch39-omega-research/replay/ch39-outer-four-wilson-vacuum.md)

Both \(|\theta_i|<3\times10^{-5}\), and at least one \(\theta_i\le d<0\). On this negative branch all three prime-two projections satisfy \(k_{i,2,j}<0.51s_i\), while \(k_{i,3,2}>0.97s_i\). The phase of \(e^{2\pi i\theta_i}-1\) has turns \(-1/4+\theta_i/2\) for negative \(\theta_i\). Adding the actual prime phase turns and \(j/3\) gives the projection enclosures. Using \(s_i\ge 2e^{-1/5}\sin(\pi|d|)/(T\lambda)\) gives
\[
 \log(Z_i^{(3)}/Z_i^{(2)})>0.46s_i-\log(19/4)>220.
\]
At \(r=\delta_2\), the one-sided potential derivative toward \(\delta_3\) is
\[
 -\alpha\Big(\sum_i\pi_i Z_i^{(3)}/Z_i^{(2)}-1\Big)<0 .
\]
It is strictly negative for every radius and phase vector in the region.

## A radial obstruction even with another prime prior

At a local minimum over admissible finite shares, the one-sided derivative toward each pure prime must be nonnegative. It follows that \(\sum_i\pi_i Z_i^{(p)}/Z_i\le1\) for each \(p\). Every summand is positive, so \(Z_i\ge\pi_i Z_i^{(p)}\) separately for each branch and label.

On a positive branch test \(p=2,j=0\), whose projection is at least \(0.97s_i\). On a negative branch test \(p=3,j=2\), with the same bound. Either test works at \(\theta_i=0\). The coefficient of the test exponential is at least \(6/(19\cdot3)=2/19\). Let \(\mu_i\le s_i\) be the tilted mean of \(k_{ipj}\) on the branch. Since \(\partial_x k_{ipj}=k_{ipj}\),
\[
 Q(-\alpha\log Z_i)=\alpha(2\log Z_i-\mu_i),\qquad
 2\log Z_i-\mu_i\ge 0.94s_i-2\log(19/2)+2\log\pi_i .
\]
Averaging uses \(\sum_i\pi_i\log\pi_i\ge-\log 2\). Since \(\theta_++\theta_-=2d\), the sum \(s_++s_-\) is at least \(4\pi |d|e^{-1/5}(1-(3\pi\times10^{-5})^2/6)/(T\lambda)\). The weighted thermal term \(\sum_i\pi_i Q(-\alpha\log Z_i)\) thus exceeds \(2.0521\times10^{-13}\).

The massless matter contributions to \(QU\) vanish. For a massive scalar, \(s_m=\lambda^2 e^{-2x}\), \(\ell=\pi^2q_*\), and \(\partial_x I_0=2s_m I_1\). The integral bound \(I_1(s_m,\ell)\le2\ell^{-3}\) bounds \(|QU|\) by \(2\times10^{-15}e^{10x}\). The replay bounds the coefficient by \(1.951572\times10^{-15}\) using 153 massive complex components and the same winding sum. The reference \(QW_*=\tau(2\log Z_*-\mu_*)\) is about \(1.57464\times10^{-14}\), using \(Z_*=Z_*^{(2)}\) with the factor \(1/2\) included. The reference bound on \(|QU|\) and \(12V_*\) then give \(0<8a<2.6\times10^{-14}\). [Matter scale and integral](https://github.com/the-omega-institute/trureturing-experiments/blob/1a0d471afb998e76471822706e48643404d6bf94/experiments/ch39-omega-research/replay/ch39-shell-statistics-radial-vacuum.md)

The exact reflection identity is
\[
 QV=-8a e^{4x}+\sum_i\pi_i QB_i-12D_{\mathrm{KL}}(\pi\|(1/2,1/2)).
\]
For a tilt by the difference \(t=B_+-B_-\) of an equal binary distribution the relative entropy is \(t f'(t)-f(t)\), with \(f(t)=\log((1+e^t)/2)\), after interchanging the labels if needed. Since \(f''\le1/4\), the entropy is at most \(t^2/8\). The replay bounds the respective costs from \(QU\), \(8ae^{4x}\) and the entropy term by \(1.443\times10^{-14}\), \(5.275\times10^{-14}\) and \(7.079\times10^{-15}\). The resulting strict bound \(QV>10^{-13}\) contradicts \(V_x=0\) and \(V\ge0\). It applies to any finite prior at which the first variations toward the available pure labels are nonnegative.

## Evidence and scope

Run the replay with python-flint 0.9.0 and FLINT 3.6.0.

~~~sh
python3 -B ch39-reflected-radius-heldout.py
~~~

The proof uses analytical inequalities and 192-bit Arb enclosures. The pure-two descent is independent of the energy requirement. Other radius or angle regions, negative-energy stationary points with other labels, and gauge crossing considered independently of the vacuum remain open. All four Chapter 39 common-action questions remain open. [Replay](ch39-reflected-radius-heldout.py) · [Interval output](ch39-reflected-radius-heldout.json)
