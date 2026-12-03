# Strict replay of the paired native clock and its return bit

Start from a nonzero integer quaternion \(q\). Each native gate left-multiplies by a coordinate unit. A frame lists the last two distinct axes \(a,b\) and the missing one \(c\). The next decision either returns to \(a\), giving frame \((b,a,c)\), or selects the third axis, giving frame \((b,c,a)\). The two-gate representative is \(U_b(U_aq)\). If \((a,b,c)\) is a cyclic permutation of \((i,j,k)\), it equals \(-U_cq\). In the other three orders it equals \(U_cq\). Thus the paired increment on every nonzero starting ray is the missing-axis increment for the project's signed rational proportionality relation. The [Lean proof](OmegaClockParity.lean) uses the existing quaternion multiplication, scalar transport and ray relation.

For three paired-clock ticks let \((u,v)\) and \((w,z)\) be the decisions in the two intervening blocks, with 1 denoting a return. The increment after the first block equals its predecessor precisely when \(u=v=1\). If neither block repeats the previous coarse increment, the third paired label equals the first precisely when \(u\mathbin{\mathrm{xor}}z=1\). The local equations follow by checking the six possible frames and the 16 choices of four decisions. They apply to each three-tick window in the [same-trajectory survival calculation](clock-survival-rate.md). The estimates for probabilities over long records there also use the stipulated law of the return decisions.

The four selected roots are the signed update equality on arbitrary representatives, the nonzero ray equivalence, the adjacent-repeat bit and the three-tick return bit. The [cold driver](replay-clock-parity.py) rebuilds Lean modules using the strict libraries and verifier extracted from trureturing commit [3c2b40898227cb21e1bb59aaa3060dec83c488d8](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8). From this directory run the command below with a checkout containing that revision.

```sh
python3 replay-clock-parity.py /path/to/trureturing
```

Lean 4.35.0 rebuilt a closure of 16 mathematical modules, including the prior [coordinate-axis proof](strict-native-axis.md), strict OmegaInit, OmegaMath quaternion algebra and ternion heap core. The [verifier entry point](ReplayClockParity.lean) replayed the four root proofs and their dependencies as 291 distinct declarations in a fresh kernel with zero axioms. The native coordinate-axis driver's original five-root replay checks 286 declarations.
