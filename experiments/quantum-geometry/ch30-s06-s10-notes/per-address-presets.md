# Reading the bridge defect from one unlabelled sweep with presets

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the paragraph giving the ratios $(1-A)/(1-B)=722/25921$ at closure and $37584594450/809148823729$ at $H=3/4$, their monotonicity in $H$, and the error statement (arm weights at least $1/4$, raw error at most $10^{-6}g$).

Program: [`per-address-presets.py`](per-address-presets.py).

## Model (as in the book)

Unit spins $q_1=(745+144i)/\sqrt{575761}$, $q_2=(756+65i)/\sqrt{575761}$; the defect acts as $q_2\mapsto q_2K(H)$, $K(H)=(57-iH)/(57+iH)$; both arms get the same prime-2 clock (classical RH, frozen theorem `D5/S3/Zeros/GRH.riemannHypothesis`). Each raw row has common gain $g>0$, common offset, absolute error at most $g\eta$ and no clipping. Arm weights $w,1-w$ are positive and constant over a sweep.

## Derivation

1. **Address classes.** With $a,b$ four times $\operatorname{Re}(L\bar R)$, $\operatorname{Re}(Li\bar R)$ and $n=a^2+b^2$, one has $(\operatorname{Re}Lq\bar R)^2=(n/32)[1+\operatorname{Re}(\chi q^2)]$ for a unit planar spin, $\chi=(a-ib)^2/n$. Hamilton multiplication gives $n=0,8,16$ with multiplicities $16,32,16$.
2. **Presets.** Cycling the presets $V=1,i,-1,-i$ within each nonzero class (a unit square root of $V/\chi$, with an extra factor $i$ on the second arm in the $n=16$ class) makes the two classes read $(n/32)[1+\operatorname{Re}(Vv_j)]$, with $v_0=wz_1+(1-w)z_2$ and $v_1=wz_1+i(1-w)z_2$, where $z_1,z_2$ are the doubled phases.
3. **Recovering the radii.** The ideal rows have minimum $0$ and sum $16$. After subtracting the minimum and rescaling to sum $16$, the top eight rows $s_j$ are the upper axial values and $B=\sum_{j=57}^{64}(2s_j-1)^2/4=|v_1|^2$; summing squares over the classes gives $A=\sum s_j^2-6-2B=|v_0|^2$. Both are invariant under a common phase.
4. **The ratio.** With $\mu=2w(1-w)$ and $\theta=\arg(z_1\bar z_2)=2\arctan(19/180)+4\arctan(H/57)$, $(1-A,1-B)=\mu(1-\cos\theta,1-\sin\theta)$. So the ratio is $(1-\cos\theta)/(1-\sin\theta)$, independent of the origin and of $w$. For $0\le H\le3$, $0<\theta<1/2$ and the derivative $(\sin\theta+\cos\theta-1)/(1-\sin\theta)^2$ is positive, so the ratio determines $H$. At $H=0$ it is $722/25921$ and at $H=3/4$ it is $37584594450/809148823729$ (exact).
5. **Errors.** Sorting is a sup-norm contraction; subtracting the minimum costs at most $2\eta$ per row and rescaling at most $10\eta$ for $\eta\le1/630$. With $c_0=32039/32761$, $s_0=6840/32761$ the score $L=(1-s_0)(1-A)-(1-c_0)(1-B)$ vanishes at $H=0$, has error below $390\eta$, and at $H=3/4$ with $\mu\ge3/8$ (that is, $w\in[1/4,3/4]$) is at least $4464433572/1093356735769$. Hence the gap between the two defects stays positive (above $0.0033$) for $\eta\le10^{-6}$.

The program checks steps 1 to 4 exactly on $80$ sweeps (five bridge stations, four origins, four weights), the two ratios, the clean score gap, the bridge cochain identities, and a rational enclosure of $k=|N^{-1}\sum e^{i\gamma\log2}|^2$ used in the book's population variant.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/per-address-presets.py
```

Standard library only; about five seconds. Last line `PASS 440 checks`.

First posted as a discussion comment on the book repository.
