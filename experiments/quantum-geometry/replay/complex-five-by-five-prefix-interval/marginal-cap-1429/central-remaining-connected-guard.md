# Two closed low fifth-square panels at trial 14.29

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear with \(\|P(v)\|_{\rm op}\le\|v\|_2\) for every \(v\), and let its squared tensor Frobenius mass be \(\tau\ge1429/100\). Fix a least-spread coefficient slot \(C\), including ties. For the actual marginal Grams set \(h_i=\|H_i-(\tau/5)I\|_F^2\), \(y^2=4h_C/5\) and \(\Delta=h_L+h_R-2h_C\ge0\). In a matching singular frame of a unit coefficient direction use the ordered squares \(1\ge x_1\ge\cdots\ge x_5\ge0\) and the closed guards
\[
y\in[147/500,153/500],\qquad z\in[11/200,13/200],\qquad
T=\sum_i x_i=1429/500-y+z\in[2607/1000,2629/1000].
\]

These hypotheses exclude both closed panels below. In each panel \(x_1\in[x_2,1]\) and \(x_3=T-x_1-x_2-x_4-x_5\).

| Panel | \(x_2\) | \(x_4\) | \(x_5\) | Radius \(k\) | Closed cells | Margin floor on \(15 A_C\) |
|---|---|---|---|---:|---:|---:|
| Higher head | \([99999/100000,1]\) | \([1/20,137/1000]\) | \([1/1000,1/250]\) | \(501/500\) | 3,494 | \(1001/10^6\) |
| Adjacent head | \([9999/10000,1]\) | \([3/100,137/1000]\) | \([7/2000,11/1000]\) | \(1007/1000\) | 6,379 | \(1/1000\) |

The trace substitution gives \(x_3\in[233/500,28901/50000]\) and \(x_3\in[459/1000,5957/10000]\), respectively. The strict tail ordering \(x_5<x_4<x_3<x_2\) holds throughout, with head ties and saturation included. Each panel is a continuous image of a closed box using \(x_1=x_2+(1-x_2)t\) for \(0\le t\le1\). They overlap on \(x_2\in[99999/100000,1]\), \(x_4\in[1/20,137/1000]\) and \(x_5\in[7/2000,1/250]\) with the same \(x_1,y,z,T\) conditions. Their union is closed and path connected.

## Contribution to the earlier cover

Within the common guards and \(x_4\le137/1000\), the two panels remove the following parts of the residual of #3711 and #3707. The bounds on the remainder in these two rows carry the same fourth-square restrictions as the increment.

| \(x_2\) | \(x_4\) | Newly excluded \(x_5\) | Residual \(x_5\) |
|---|---|---|---|
| \([99999/100000,1]\) | \(x_4>1/20\) | \([1/1000,3/1000)\) | \([0,1/1000)\) |
| \([9999/10000,99999/100000)\) | \(x_4>3/100\) | \([7/2000,11/1000)\) | \([0,7/2000)\) |

The higher-head panel meets #3711 on the box face \(x_4=1/20\) and on the portion with \(x_5\in[3/1000,1/250]\) in its higher-head strip. The adjacent-head panel shares \(x_4=3/100\) and \(x_5=11/1000\) with the corresponding #3711 box and strip. Its full \(x_2\ge99999/100000\) slice lies in the higher-head #3711 strip. The #3714 Gram panel lies in a lower-head row, \(x_2\in[1999/2000,4999/5000]\), with \(x_5\in[1/50,1/25]\). It is disjoint from both low fifth-square panels. The full central and global trial-14.29 exclusions remain open. [#3711 combined-cover residual](adjacent-central-continuity.md#residual-of-the-combined-cover) · [#3707 closed tail union](closed-tail-union.md) · [#3714 Gram panel](actual-coefficient-gram-panel.md)

## Directed bound

Write \(\delta=2-x_1-x_2\), \(u=x_4+x_5\), \(s=x_3+x_4+x_5\), \(H=(2-\delta)\delta\) and \(F_0=2e_2(x)-4T+6\). In the mixed first-minor coefficient, the leading and trailing diagonal vectors are \(a=\sum_{i\le2}\sqrt{x_i}p_{ii}\) and \(b=\sum_{i\ge3}\sqrt{x_i}p_{ii}\), with \(p_{ij}=((P(v_\alpha))_{ij})_\alpha\) in an orthonormal basis of the coefficient complement. The off-diagonal column of the actual coefficient Gram is \(a+b\) up to conjugation. Centering that Gram at \(mI\), \(m=\tau/5\), leaves trace \(m-T\) in the complementary compression. Trace Cauchy–Schwarz and \(m-T\ge y-z>0\) give
\[
h_C\ge\tfrac54(T-m)^2+2\|a+b\|^2,\qquad
\|a+b\|^2\le Q(y,z)=\tfrac58 z(2y-z)\le7111/320000.
\]
The diagonal caps give \(\|a\|^2\le H\). Thus \(2\Re\langle a,b\rangle\ge-2(H+\sqrt{HQ(y,z)})\). In the directional inequality this gives \(E_G=\delta(6+\tau-T)+2(H+\sqrt{HQ(y,z)})\), with the nonnegative transverse Haar term available. [Directional inequality](adjacent-central-continuity.md) · [Actual coefficient Gram derivation](actual-coefficient-gram-panel.md)

For \(j=3,4,5\), let \(N_j\) be the incident masses from the leading two indices, and let \(M\) be the mass within the \(4,5\) block. The rectangle ceilings give \(N_j\le V_j=C(x_1,x_j)+C(x_2,x_j)\), where \(C(a,b)=2-2(\sqrt{ab}-\sqrt{(1-a)(1-b)})_+\). The cross-block ceilings give \(M\ge M_*=(\tau-3-2\delta-u-14+2\sqrt5-V_3)_+\). The phase charge gives \(\sum_{j=3}^5 c_jN_j\le E\), where
\[
 c_j=\frac{k(k+\sqrt{x_2})}{2(k^2-x_j)},\qquad
 E=\big(3+(\sqrt{1+\rho^2}-\rho)^2\big)\left(2+\frac{\delta}{k^2-1}\right),
 \qquad \rho=\frac{\sqrt{x_5}}k.
\]
For \(0\le r\le\theta<x_3\) and \(p\ge0\) put \(U_p=pE+\sum_j(3-T+x_j+r-pc_j)_+V_j\). The necessary inequality becomes
\[
 F_0+8(3-T)-E_G+r(\tau-3-2\delta-u)
 -2\big((r-x_4)_++(r-x_5)_+\big)
 +(\theta-r)M_*-\frac{\theta u(1-x_3)}{x_3-\theta}-U_p
 \ \le\ 15A_C.
\]
The cap and Haar bound give \(\tau\le15\), so \(15A_C=10(3-\tau/5)^2-(5/8)y^2-\Delta/2\le59047/400000\).

For a cell \([T_\ell,T_h]\times[b_\ell,b_h]\times[c_\ell,c_h]\) with head floor \(\ell\), the replay uses \(\delta_*=2(1-\ell)\) and encloses \(x_3\) in \([a_\ell,a_h]=[T_\ell-2-b_h-c_h,T_h-2+\delta_*-b_\ell-c_\ell]\). It bounds \(F_0\) below by \(2e_2(x_3,x_4,x_5)\) since the difference is \(2\delta(1-s)+2(1-x_1)(1-x_2)\ge0\). It bounds the third price weight using \(3-T+x_3+r=1+\delta-x_4-x_5+r\). With the directed interval endpoints, the three costs are lowered and the rectangle caps, charge and losses are raised. The shared fractional fill gives the minimum dual value for those enlarged data and a fixed price for the cell. The shared roots, tail credit and Gram error bound use rational endpoints throughout. Closed midpoint bisection with axis weights \((3,1,5)\) retains each splitting face. Each root has all eight corners covered, hits on all six outer faces and exact conservation of volume.

## Exact spectra

The saturated sample is the residual profile named in #3711, at \(y=3/10,\ z=3/50\). The two strict samples have \(y=3/10,\ z=59671/10^6\). All three lie in the newly excluded portions of the table.

| Spectrum \((x_1,x_2,x_3,x_4,x_5)\) | Point margin floor on \(15A_C\) |
|---|---:|
| \((1,1,139/250,3/50,1/500)\) | \(31561/250000\) |
| \((99991/100000,199981/200000,123189/250000,121/1000,41/10000)\) | \(24321/10^6\) |
| \((99991/100000,199981/200000,143439/250000,1/25,41/10000)\) | \(14669/100000\) |

At the first strict spectrum, \(N=(133/250,2641/1000,189/50)\), \(M=209/500\), \(n_{12}=0\), \(\tau=14290001/10^6\) and \(\Delta=1/10^6\) satisfy the older rectangle, pooled leading trace, all-radius charge and directional scalar tests with the relaxed condition \(M\ge M_*\). Fourteen closed intervals for \(v=1/k\) verify the charge over \(0<v<1\). Maximizing the concave hinge in \(r\) and applying AM–GM to the separate \(\theta\) term bounds the older directional left side by \(14357046673/10^{11}\), with slack \(568270397/312500000000\). This comparison concerns those scalar relaxations. The exclusion concerns directions of actual capped pencils.

## Exact replay

Run both standard-library entry points with Python 3.10 or newer and assertions enabled. They resolve their dependencies beside the script, so they also work by absolute path from another directory.

    python3 -IBS central-remaining-connected-guard.py | diff - central-remaining-connected-guard.json
    python3 -IBS central-remaining-connected-guard-comparison.py | diff - central-remaining-connected-guard-comparison.json

[Cover replay](central-remaining-connected-guard.py) · [Cover receipt](central-remaining-connected-guard.json) · [Scalar comparison replay](central-remaining-connected-guard-comparison.py) · [Scalar comparison receipt](central-remaining-connected-guard-comparison.json)
