# What endpoint frame marks determine about transport

An invertible link that is covariant under independent changes of endpoint frame requires marks with trivial stabilizers at both ends. Two independent directed axes in a positive clock's rest space suffice for the proper orthochronous Lorentz group. Vector marks leave a central sign in the spin group. Once the appropriate marks are supplied, a single endpoint-only rule on one orbit with identity on equal tuples gives identity around every loop. [Experiment #1127](https://github.com/the-omega-institute/trureturing-experiments/issues/1127)

## Independent frame changes and stabilizers

In the frame group $G$, write $L(m_y,m_x)$ for the numerical matrix of a link from the source mark tuple $m_x$ to the target mark tuple $m_y$. Use the convention that a relabeling $g_x$ sends vector components $v_x$ to $g_x v_x$. Representing the same link under independent source and target relabelings gives the covariance law

$$
L(g_y m_y,g_x m_x)=g_y L(m_y,m_x)g_x^{-1}.
$$

The mark tuple is the numerical list in each frame. When the relabeling lies in its stabilizer, that numerical list is exactly the same even though the endpoint components have been relabeled. If $g_y m_y=m_y$, covariance with $g_x=1$ gives $L=g_y L$. Invertibility gives $g_y=1$. The source argument gives $g_x=1$ whenever $g_x m_x=m_x$. For a matrix-valued rule this conclusion uses a faithful matrix action. It applies to the vector representation of the proper Lorentz group and the two-component representation of the spin group.

For the proper orthochronous Lorentz group, a positive clock supplies a future unit timelike vector $T$, equivalently a positive determinant-one spinor form after choosing the spin convention. Its stabilizer acts on the Euclidean three-dimensional space $T^\perp$ as $\mathrm{SO}(3)$. Fixing one directed nonzero axis there leaves $\mathrm{SO}(2)$, the rotations of its orthogonal plane. Two independent directed axes fix their plane pointwise. A rotation then acts as $+1$ on the perpendicular line by determinant one. Thus these two axes and the clock determine an oriented Lorentz frame by Gram–Schmidt and oriented completion. If the axes are supplied as spacelike vectors outside $T^\perp$, use their projections to $T^\perp$ and require independence there. An unoriented line permits sign changes. Allowing improper spatial transformations also permits a reflection on the perpendicular line. The earlier clock-and-null-leg marking fixes one rest-space direction because the normalized null vector decomposes as $T+n$ with $n\in T^\perp$ unit. A directed screen axis supplies the second direction. [Timelike observer spinor form](https://arxiv.org/abs/1108.3896) · [Marked null holonomy #931](https://github.com/the-omega-institute/trureturing-experiments/issues/931)

In $\mathrm{Spin}^+(1,3)\cong\mathrm{SL}(2,\mathbb C)$, the central $-I$ covers the identity Lorentz transformation, so it fixes every vector tuple. The preimages of the three stabilizers above are $\mathrm{SU}(2)$, a circle subgroup, and $\{I,-I\}$. Therefore a faithful spinor link still needs a supplied spin lift of each endpoint frame. If only the projected Lorentz link is required, the central sign acts trivially on that output. Choosing one sign convention across numerical coordinates leaves independent passive spin relabelings as a separate covariance requirement. [Spinor lift of the signed plane-wave fixture](../world-operator-loop-holonomy/README.md)

## A single free orbit gives one constant

Take both endpoint tuples from one free orbit, so for a fixed $m_0$ there is exactly one $g_x\in G$ with $m_x=g_xm_0$. This applies to fixed clock and axis Gram data with the prescribed orientation, or to their completed frames. Assume one rule reads just the two tuples, with no oriented edge, path, or vertex data supplied. Covariance evaluated from $(m_0,m_0)$ forces

$$
L(m_y,m_x)=g_y K g_x^{-1},\qquad K=L(m_0,m_0).
$$

Conversely this formula is covariant for every constant invertible $K$. The diagonal requirement $L(m,m)=I$ makes $K=I$. Hence every closed product telescopes to $I$, even if all its individual links are nonidentity matrices. The same-orbit hypothesis matters. If mark tuples carry extra group-invariant data, different orbits can have different constants for each ordered orbit pair. Diagonal normalization only fixes the constant for a pair from the same orbit. [Endpoint-ratio triangle #919](https://github.com/the-omega-institute/trureturing-experiments/issues/919)

Supplying an oriented transition $K_{yx}$ in the marked endpoint frames gives the covariant link $g_yK_{yx}g_x^{-1}$. Under passive relabelings, the numerical $g_x$ change while the transition between the corresponding marked frames stays the same. If reverse transport is prescribed as the inverse, use $K_{xy}=K_{yx}^{-1}$. For a loop based at $x_0$, its product in numerical frames is $g_{x_0}(\prod K_{yx})g_{x_0}^{-1}$, with the first traversed edge on the right. The edge data determine this product. Their dynamical origin is outside this discrete reconstruction.

## Exact rational replay

Run from the repository root with Python 3 and its standard library.

```sh
python3 experiments/quantum-geometry/endpoint-frame-marks/ch39-endpoint-frame-marks.py
```

The replay checks a spatial half-turn that fixes the clock and one screen axis, then changes an invertible link when applied at either endpoint alone. It also checks the central sign on a faithful rational spin link and its vector marks. For the Brinkmann fixture, it reuses the integrated Levi-Civita transports on each rectangle edge and writes them in marked Lorentz frames. Four distinct endpoint frames give an identity loop when the transitions are all identity. The supplied Brinkmann transitions give signed shear $+1/7$ and squared clock reading $1/49$. Reversing the edge order and directions gives $-1/7$. The spinor lift is checked against the same Lorentz transport. [Brinkmann metric and edge integration](../world-operator-loop-holonomy/README.md) · [Marked readout conventions](../world-operator-holonomy-markings/README.md)
