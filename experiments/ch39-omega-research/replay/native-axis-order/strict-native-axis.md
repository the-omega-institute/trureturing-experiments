# Pairwise orthogonality along successive native axis updates

Let the initial representative be any nonzero integer Hamilton quaternion \(q\). Write \(U_a\) for the imaginary coordinate unit with label \(a\in\{i,j,k\}\). Starting at \(q_0=q\), apply each new gate on the left:
\[
 q_1=U_a q_0,\qquad q_2=U_b q_1,\qquad q_3=U_c q_2.
\]
Use the Euclidean dot product of the four integer coordinates. The three representatives \(q_0,q_1,q_2\) are pairwise orthogonal exactly when \(a\ne b\). All four are pairwise orthogonal exactly when \(a\ne b\) and \(a=c\). For example, starting at 1 and taking \((i,j,i)\) gives \((1,i,-k,j)\). Starting with \((i,j,k)\) instead gives \((1,i,-k,1)\). Each coordinate unit has norm one. In particular, these trajectories consist of nonzero representatives, and multiplying any representative by a nonzero scalar preserves the vanishing of its pairwise dot products. [Stationary native axis experiment and its gate convention](stationary-axis-orthogonality.md)

The [proof](OmegaNativeAxisTriples.lean) checks all nine ordered axis pairs and all 27 ordered triples at the unit. For general \(q\), right multiplication by \(q\) multiplies every dot product by the positive integer \(q\cdot q\). The proofs use the pinned quaternion dot-product identity and nonvanishing of the squared norm, then reassociate the products to the indicated left updates. The first two roots check the finite tables. The next two roots prove the criteria for an arbitrary nonzero starting representative. The fifth root replays the existing theorem that \(x\bar x z\) and \(z\) are related by signed rational proportionality whenever \(x,z\) are nonzero. This fifth statement is an equality of rays in the sense of the project's \(\mathrm{RayEquiv}\) relation. The criteria here concern the three coordinate gates and their specified observations. [Pinned definitions of the ternion product and its ray relation](https://github.com/the-omega-institute/trureturing/blob/3c2b40898227cb21e1bb59aaa3060dec83c488d8/src/OmegaMath/Ternion/Heap/Core.lean)

## Rebuild and replay

With Git, Python 3.12 or newer, and the pinned Lean 4.35.0 toolchain installed, supply a trureturing Git checkout containing revision `3c2b40898227cb21e1bb59aaa3060dec83c488d8` to the following command from this directory.

```sh
python3 replay-native-axis-triples.py /path/to/trureturing
```

The [driver](replay-native-axis-triples.py) extracts the strict OmegaInit sources, OmegaMath sources, compiler plugin, and kernel replay utility from that revision into a temporary directory. It rebuilds those sources and checks the mathematical import closure. The [replay entry point](ReplayNativeAxisTriples.lean) passes the five selected roots to the pinned verifier, which rejects axiom, unsafe and partial declarations and replays their full transitive closure in a fresh kernel. The reference result is five roots, 286 transitive declarations, zero axioms. The Lean host supplies the compiler and the verifier. [Pinned kernel verifier](https://github.com/the-omega-institute/trureturing/blob/3c2b40898227cb21e1bb59aaa3060dec83c488d8/src/OmegaChecks/InitPort/StrictReplay.lean)
