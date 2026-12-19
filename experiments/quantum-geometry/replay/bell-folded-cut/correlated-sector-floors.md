# Robust Bell floors with correlated source blocks

The weighted Bell model supplies reference accepted preparations on
$`S,R,T,C`$. This experiment lets the accepted mass and eight conditional
parameters vary over rational intervals around those preparations. It
uses an explicit common-cut model in which $`SR`$ is independent of
$`TC`$ and $`TC`$ is block diagonal in the $`Z_T`$ basis. The two
conditional states of $`C`$ can differ. [Weighted calibration](weighted-sector-floors.md)

Write the unnormalized input as $`X_\pm=wH_\pm(a)\otimes K(u,v,r)`$.
The $`SR`$ factors have the weighted model's form
$`H_+(a)=(1-a)P_{\Phi^+}+a\tau`$ and
$`H_-(a)=(1-a)(I-P_{\Phi^+})/3+a\tau`$.
On the two $`Z_T`$ rays the $`TC`$ factor has blocks

$$
K_\pm=\frac{(1\pm u)I_C+(v\pm r)\cdot\sigma_C}{4}.
$$

The six existing settings supply $`Z_{SR}`$ marginals and the
$`X_C,Z_C`$ moments. Three added Cartesian settings
$`ZZZX,ZZZY,ZZZZ`$ supply the conditional Pauli moments
$`IIIY,IIZI,IIZX,IIZY,IIZZ`$ in factor order $`S,R,T,C`$.
Together these determine the model parameters when the accepted mass
and the relevant conditional means are exact. The interval endpoints
are listed in the replay and specify the finite model's inputs.

On the admitted interval box, the sharp absolute floors in plus and
minus order are

$$
\left(\frac{11939649381}{1300000000000},
      \frac{4074019653}{1300000000000}\right).
$$

The replay checks both $`TC`$ blocks on 512 vertices for each ensemble.
Their positive matrix inequalities extend through the box by convexity.
The $`SR`$ Loewner floors at the upper mixing endpoint are
$`761/800`$ and $`779/2400`$. Multiplication by the least accepted
mass and the common $`TC`$ floor $`439/6250`$ gives the two
absolute floors. The same accepted vertex attains both. In its weaker
$`TC`$ block the unit Bloch axis is $`(108,32,231)/257`$. A rank-one
test on the perpendicular spin state, combined with the sharp
$`SR`$ test and normalized to unit sector trace, gives equality.

The nine settings admit a coherent local countermodel outside this
block-diagonal family. Resetting $`T`$ to the $`X_T=+1`$ state
leaves its $`Z_T`$ distribution unchanged. At the nominal model point
all 192 accepted outcome weights and both wrong weights are preserved,
and the two ambient floors are zero. On the delivered $`X_T=+1`$
input space the model effect and the effect that swaps its sectors on
the unused $`X_T=-1`$ ray agree. Their squared difference has norm one.
The moment $`IIXI`$ distinguishes those two preparations. A regional
bound requires independent evidence for the admitted factorization
and block structure. [Six-setting support gap](observed-floor-gap.md)

~~~sh
set -o pipefail
python3 -IBS verify_correlated_sector_floors.py | cmp - correlated-sector-floors.replay.json
~~~

[Exact replay](correlated-sector-floors.replay.json)
