# How randomizing the initial ray changes the native ambiguity

Fix native word depth $k\ge1$. Draw the two sides of the gate independently using the uniform native word law, and draw a unit quaternion $x$ independently with Haar measure on $S^3$. Put $a=|\langle x,gx\rangle|$, $b=|\langle x,g^2x\rangle|$, $c=|\langle x,g^3x\rangle|$. These three coordinates give the whole absolute sequence, since it repeats $(1,a,b,c,b,a)$. [Native classification and scalar-ray counts](native-projective-ambiguity.md)

Let $p=(1+2(-1/2)^k)/3$. The one-sided probabilities for a scalar, a pure coordinate unit and a half-integer unit are $p/4$, $3p/4$ and $1-p$, respectively. The joint law of the three observations has the following six components. Mixed-pair probabilities include both orders.

| Rotor types | Probability | Observation law |
|---|---|---|
| Scalar/scalar | $p^2/16$ | $(1,1,1)$ |
| Scalar/pure | $3p^2/8$ | $(0,1,0)$ |
| Pure/pure | $9p^2/16$ | $(a,1,a)$, with $a$ uniform on $[0,1]$ |
| Scalar/half | $p(1-p)/2$ | $(1/2,1/2,1)$ |
| Pure/half | $3p(1-p)/2$ | $(a,1/2,0)$, with $a$ uniform on $[0,\sqrt3/2]$ |
| Half/half | $(1-p)^2$ | $(a,a,1)$, with density $4/3$ on $(0,1/2)$ and $2/3$ on $(1/2,1)$ |

For a fixed rotation-plane decomposition, generate $x$ by normalizing four independent standard Gaussian coordinates. The squared lengths of the two planar components before normalization are independent exponentials of the same rate. Their first share $W$ of the sum is uniform on $[0,1]$, by the change of variables from lengths $(u,v)$ to $(u/(u+v),u+v)$. The signed first overlap is therefore uniform between the two plane cosines whenever they differ. For pure/pure these endpoints are $-1,1$. For pure/half they are $-\sqrt3/2,\sqrt3/2$. For half/half they are $-1/2,1$, so taking the absolute value doubles the density below $1/2$. The rows with a scalar have just one observable cosine or are constant in absolute value. This gives both the atoms and the densities in the table.

## A finite observation window

For $0\le\epsilon\le(\sqrt3-1)/2$, let $Q_\epsilon$ require both $|a-1/2|\le\epsilon$ and $|b-1/2|\le\epsilon$. Coordinate/coordinate pairs have $b=1$ and are excluded throughout this window. The pure/half line contributes a fraction $4\epsilon/\sqrt3$, and the half/half diagonal contributes $2\epsilon$. The scalar/half atom contributes its entire mass at every aperture. Thus

$$
 \Pr(Q_\epsilon,c=0)=2\sqrt3\,p(1-p)\epsilon,\qquad
 \Pr(Q_\epsilon,c=1)=\frac{p(1-p)}2+2(1-p)^2\epsilon.
$$

When the window has positive probability, the conditional zero-branch probability is

$$
 \frac{4\sqrt3\,p\epsilon}{p+4(1-p+\sqrt3\,p)\epsilon}.
$$

For $k\ge2$ we have $0<p<1$. The conditional probability at zero aperture is zero and its right derivative is $4\sqrt3$, independent of depth. At the fixed scalar starting ray the same exact window instead gives conditional probability $3p/(1+3p)$. For $k=1$ only half/half pairs occur, the zero-aperture event has mass zero under Haar sampling, and every positive aperture gives conditional zero-branch probability zero. For the joint sampling interpretation, the book's fixed-depth six-prime theorem supplies the gate law on positive zeta-zero occurrences in the height limit, and the independent Haar integral averages the starting ray for each gate. [Fixed-depth six-prime theorem](https://github.com/the-omega-institute/trureturing-books/blob/02498d4825e2dd8216eaa861eb1fc0b28068c39a/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md#ou-six-prime-individual-gate-words)

## Verification

The strict integer roots `Omega.NativeWindow.class_partition` and `Omega.NativeWindow.aperture_difference` certify the class-mass partition and the cross-multiplied comparison of two apertures. With Lean 4.35.0 the two roots replay in a fresh strict kernel with 174 transitive declarations and zero axioms. The Haar integral and probability law are the real calculation above. The exact check intersects all signed affine constraints on $W$ for the nine ordered class pairs at five apertures, including both endpoints. [Integer roots](OmegaNativeWindow.lean) · [Hosted replay](ReplayNativeWindow.lean) · [Window integration](haar-native-observation.py) · [Strict library pin](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8) · [Replay paths](arbitrary-starting-ray-counts.md)
