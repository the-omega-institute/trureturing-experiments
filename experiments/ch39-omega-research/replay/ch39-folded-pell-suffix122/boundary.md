# Upper retention boundary for native suffix 122

A single exact interval certificate covers $c\in[163/200,20479/25000]=[0.815,0.81916]$ at fixed retention throughout each history. This extends the [previous uniform bound](README.md) at its upper endpoint. For every finite native prefix from $(2,1,1,-2)$ reaching tag 0, including the empty prefix, and every native realization of the appended chronological rows 122, the bounds are
$$
 0.0089<-h_2<0.0115,\qquad |h_3|<0.014,\qquad |S_{\rm lab}|<2.799.
$$
The strict improvement over threefold sign-blind composition also holds. The interval proof covers real retentions in the coefficient chart. The integer native pinch weights realize the rational retentions with a common cancelled normalization factor. The proof uses the established chart transport and terminal forms. [Corrected PSD proof](/tmp/ch39-8453-evidence/sshx-r537-ordered-pair-and-depths.DGsT9R7q/suffix122-physical-transfer/suffix122-proof.md)

## Signed bounds

Use $(u,v,t,h)$ and the side-row map from the original suffix certificate, with $M=3/200$, $e=(1-c)/(1+c)$, $\phi_e(x)=(e+x)/(1+ex)$, and $e_*\le e\le E$. Let $p=\phi_E(M)^2$. Checking $p<M<e_*$ suffices for the same invariant box $0\le t\le M$, $|h|\le M$ at every prefix. Side rows send both magnitudes to at most $p$. Row 3 sends both to at most $M^2$. Let $P=\phi_e(M)$ and $L=\phi_e(-M)>0$. The first side row gives $eL\le h_1\le P^2\le p<e$. Its plus block immediately before squaring is PSD, so its squared plus radius is at most one. Its pinched minus trace coordinate is at least $e$, and hence $t_1\ge e^2/2$.

The next row gives $s=-h_2=\phi_e(t_1)\phi_e(-h_1)$. Since $t_1\le p$, monotonicity in both arguments gives the uniform bounds
$$
 \phi_{e_*}(e_*^2/2)\phi_{e_*}(-p)
 \ \le s\le\
 \phi_E(p)\phi_E(-e_*\phi_{e_*}(-M)).
$$
Call the right side $s_+$ and use $t_2\le p$ to get $|h_3|\le\phi_E(p)\phi_E(s_+)$. The checker verifies the three stated strict cutoff inequalities with outward rational endpoints. Pointwise, $Q_2=\phi_e(P^2)^2$ bounds $t_2$ and $s<Q_2$ because $-h_1<P^2$. Thus $|h_3|<\phi_e(Q_2)^2$, the threefold sign-blind bound.

## Common certificate

Encode the plus coordinates by $R=u^2+v^2$ and $\xi=v^2/R$. For radius zero the share may be arbitrary and every formula involving it is multiplied by zero where required. PSD gives $R\in[0,1]$ and $t\ge |h|\sqrt{R\xi}$. A side row with sign $\sigma$ and $q=\sigma h$ has
$$
 a=(1-e)^2,\quad b=(1+eq)^2,\quad
 r=R\,\frac{a(1-\xi)+b\xi}{(1+et)^2},\quad
 x=\frac{(b/a)\xi}{1-\xi+(b/a)\xi},\quad
 J=\phi_e(t),\quad G=\phi_e(q).
$$
Here $r=U^2+V^2\le 1$ by PSD after the pinch and $x$ is the share there. The subsequent square gives
$$
 R'=\frac{4r}{(1+r)^2},\qquad
 \xi'=x,\qquad t'=(1-z)J^2+zG^2x,\qquad h'=\sigma JG,\qquad z=\frac{r}{1+r}.
$$
The checker propagates two such beats and the third pinch. At the final pinch the squared positive Bell arm sum is
$$
 \frac{16\,C\,r}{(A+D r)^2},\qquad
 C=1+2\sqrt{x(1-x)},\quad A=1+J^2,\quad D=1+G^2 x.
$$
Within each box use an upper endpoint for $C$ and lower endpoints for $A$ and $D$. The former is computed at the share closest to $1/2$ with integer square-root rounding. The rational function in $r$ is increasing up to $A/D$ and decreasing thereafter, so its maximum is at the critical point clipped to the radius interval. Cross multiplication verifies strict separation from $(2799/1000)^2$. The other tag-10 form $x'+z'$ is bounded by $2$ from the normalized PSD coefficients.

The intervals have denominator $10^{15}$ and integer endpoints. Every arithmetic operation rounds outward. The pinched radius is clipped using PSD. Each split covers its parent, and the entry test discards a box only when its upper $t$ is smaller than a lower bound on $|h|\sqrt{R\xi}$. All retained leaves pass the Bell comparison. The reported 694,935 visited boxes include internal nodes and the deepest level is 51. The calculation exhausts a continuum of admissible entry charts and retentions under the same certificate.

## Saturation tests

At $c=0.81917$, the exact chart with $d=817/2500$,
$$
 (u,v,t,h)=\big((1-d^2)/(1+d^2),\,2d/(1+d^2),\,0,\,0\big),
$$
is PSD and has a row-122 arm sum above $2.799$. The replay verifies a positive rational excess. The entry chart is unreachable in the rooted scope. A nonempty prefix returning to tag 0 ends in row 1, so its last square gives $t>0$. The literal seed has different plus coordinates. Thus the certificate based on all PSD entry charts has its limiting upper endpoint bounded between $0.81916$ and $0.81917$.

The native empty-prefix realization with chronological addresses $(0,0),(0,1),(1,7)$ has laboratory score below $2.799$ at $0.819685$ and above it at $0.819686$. Both signs are verified by exact laboratory matrix replay, including the pulled-back row word and positive terminal Bell form. Continuity yields a crossing between those two retentions for that witness. The first loss of the universal native bound remains bounded by the certified endpoint $0.81916$ and the counterexample at $0.819686$. The witness sign below the cap concerns that single realization.

## Reproduction

From the repository root, use the adjacent replay files with Python assertions enabled.

~~~sh
folder=experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122
python3 -EBS "$folder/certify_band.py" > interval.txt
python3 -EBS "$folder/replay_boundary.py" > boundary.txt
cat interval.txt boundary.txt | sha256sum
~~~

Expected SHA-256 is `a0344846968f2f6c7cac0f993e52495ccda2b829fe3dba3473969b4d71cb5119`.
The verifier uses rational interval arithmetic and the standard library.
The native witness replay uses the same matrix operations as the original suffix certificate.

The [reachable tag-0 certificate](reachable.md) extends the proven native retention range through `c=0.819200` and gives a native counterexample at `c=0.819206`.
