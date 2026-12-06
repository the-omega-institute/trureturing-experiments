# Five absolute lag readings after an orthogonal first step

Let $F\in SO(4)$, let $x$ be a unit vector and write $h_n=\langle x,F^nx\rangle$. A projective observer reads $|h_n|$. If $h_1=0$, the first five positive-lag readings always determine the full sequence of absolute readings. In some realizable cases the first four leave two possibilities for the fifth.

## Which initial readings are possible?

Choose the lift of the gate so that $h_3=\gamma\ge0$. Write $\beta=|h_2|$ and let $s=h_2$ be one of the two signed candidates. A unit change $F\mapsto-F$ preserves all even readings and negates every odd signed reading, so the choice of $\gamma$ retains all projective data. The exact attainable set is

$$
0\le\beta\le1,\qquad 0\le\gamma\le1-\beta^2.
$$

For $-1<s<1$, let $a,b$ be the cosines of the two rotation angles. For a marked vector the spectral weights are nonnegative and sum to one. Their weighted mean is $h_1=0$, and the weighted second moment is $v=(1+s)/2>0$. Both weights are positive and the cosines have opposite signs. Taking the weighted mean of $(c-a)(c-b)=0$ gives $ab=-v$. The trace relation at the first three readings gives $2(a+b)=\gamma/(1+s)$. Thus the two cosines are the roots of $z^2-\sigma z-v$, where $\sigma=\gamma/[2(1+s)]$. They belong to $[-1,1]$ precisely when both endpoint values of that polynomial are nonnegative, equivalently $|\sigma|\le1-v$. This is $\gamma\le1-s^2$. Conversely, under this inequality choose the two roots as the plane cosines and the unique positive weights giving mean zero. They realize the prescribed $h_2,h_3$. This also gives the case $\gamma=0$ in the interior. At $s=1$ use cosines $+1,-1$ with equal weights, and at $s=-1$ choose a marked ray in a plane rotating by $\pi/2$. Both endpoints force $\gamma=0$ because $F^2x=\pm x$. [Signed three-reading reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/3e5938e6a003257a8f5ea407b97a0754bde72c6f/experiments/ch39-omega-research/replay/native-axis-order/three-orbit-readings.md)

## Why one of the next two measurements separates the candidates

For $|s|<1$, the rotation polynomial has trace coefficient $T=\gamma/(1+s)$ and middle coefficient $-2s$. The recurrence yields

$$
h_4(s)=\frac{\gamma^2}{1+s}+2s^2-1,\qquad
h_5(s)=\gamma\left(4s-1+\frac{\gamma^2}{(1+s)^2}\right).
$$

If $\beta=0$, the second signed reading is already fixed. If $\gamma=0$ and $|s|<1$, the odd readings all vanish and the even readings are $h_{2m}=T_m(s)$ for Chebyshev polynomials $T_m$. Replacing $s$ by $-s$ therefore preserves every absolute reading. At either endpoint $\beta=1$ the absolute readings likewise alternate between zero and one.

Take $0<\beta<1$, $\gamma>0$, and put $r=\beta^2$, $u=\gamma^2$. The two signed fourth readings differ by $-2\beta u/(1-r)$. The two signed fifth readings differ by $4\beta\gamma(2-u/(1-r)^2)$, which is strictly positive since feasibility gives $u\le(1-r)^2$. Equal absolute fourth readings would therefore require the two signed fourth readings to sum to zero, and similarly for the fifth. The two zero-sum equations respectively reduce to

$$
A=u-(1-r)(1-2r)=0,\qquad B=(1+r)u-(1-r)^2=0.
$$

But $B-(1+r)A=-2r^2(1-r)<0$. At least one of the two measured absolute lags therefore identifies the sign of $h_2$. With that sign and the chosen coherent lift of $\gamma$, the signed recurrence gives every subsequent absolute reading. This recovers the **observable sequence**. Further geometric properties, including orientation of a marked four-vector frame, may require other measurements.

For sharpness take $\beta=1/2$ and $\gamma=\sqrt6/4$. Both signs $s=\pm1/2$ are feasible. They give $h_4=-1/4,+1/4$, followed by $h_5=7\sqrt6/24,-3\sqrt6/8$. The two models agree on the first four projective readings and differ on the fifth. The simpler choice $\beta=\gamma=1/2$ gives two fourth absolute readings $1/3,0$, already distinguishable at that lag.

## Verification

The strict OmegaMath roots prove the homogeneous integer elimination identity and check its exceptional fourth-lag witness at scale eight. With $t=8$, $r=2$, $u=3$, the two homogeneous collision expressions are respectively zero and $-6$. At [the pinned strict library](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8), two roots replay with 176 transitive declarations and zero axioms. Their imports close through OmegaInit arithmetic and the OmegaMath quaternion polynomial module. The full feasibility and reconstruction results use the real two-plane arguments above. [Integer elimination](OmegaProjectiveLags.lean) · [Fresh-kernel replay](ReplayProjectiveLags.lean) · [Exact rational checks](five-projective-readings.py)

With Lean 4.35.0 and the [strict and hosted library paths](arbitrary-starting-ray-counts.md), run

~~~sh
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaProjectiveLags.olean" "$PROOF_DIR/OmegaProjectiveLags.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayProjectiveLags.lean" "$result_dir:$strict_lib"
~~~
