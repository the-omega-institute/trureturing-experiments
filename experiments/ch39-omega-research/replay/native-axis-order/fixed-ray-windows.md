# The six attainable zero-branch frequencies at a fixed starting ray

For a fixed initial quaternion ray $[x]$, consider the ambiguous pair $|h_1|=|h_2|=1/2$ whose third overlap is zero. At native word depth $k\ge1$, put $p=(1+2(-1/2)^k)/3$. The probability of this event, before conditioning on the first two readings, is precisely $Kp(1-p)/16$, with

$$
 K\in\{0,1,2,6,8,24\}.
$$

All six coefficients occur. They give distinct frequencies for $k\ge2$. The maximum occurs on the 24 projective binary octahedral rays. The measure of rays with $K>0$ under Haar sampling is zero. [Native gate classes](native-projective-ambiguity.md) · [Independent Haar observation law](haar-native-observation.md)

## Incidence formula

Let $R$ be the rotation of the imaginary quaternions by conjugation with the normalized representative of $x$. For each of the three rows and three columns $u$ of $R$, count the cube corners $s\in\{-1,1\}^3$ satisfying $u\cdot s=1$. Let $K$ be the sum of the six counts. In a mixed pure/half gate the signed first overlap is, up to the choice of lift, half one of these row or column dot products. For example $\operatorname{Re}(x^{-1}l x\bar r)$ has this form when $l$ is pure and $r$ has all four coordinates of absolute value $1/2$. Exchanging the two sides exchanges the row and column readings. Every unsigned hit corresponds to two opposite corners, one giving $1$ and the other $-1$. Given one order of the pure and half types, the three axes and eight corners are independent and uniform. The probability of either *specified order* of these types is $3p(1-p)/4$. Thus the contribution of the two orders is $Kp(1-p)/16$. The native classification shows these are all possible gates for this zero branch.

A coordinate unit row contributes four. A noncoordinate unit row contributes at most one. Indeed, suppose two distinct signed corners have dot product $1$ with $u$. If they differ in one coordinate, that component of $u$ vanishes and the weighted sum of the other two components is $1$. Their sum of squares is $1$, so their product vanishes. If they differ in two coordinates, adding the two dot products shows the remaining component has magnitude $1$. Opposite corners cannot both give $1$.

If all three rows are coordinate units, $R$ is a signed permutation matrix of determinant $+1$ and $K=24$. There are 24 such rotations, and each determines one projective quaternion. If exactly one coordinate axis is aligned, precisely one row and one column are coordinate units. The others have one zero and two nonzero entries, so none of them hits a corner. This gives $K=8$. Two aligned axes already force all three to align.

## Classification without aligned axes

Suppose no row or column is a coordinate unit. If two rows hit the same cube corner up to sign, two components of the image of that corner have absolute value $1$. The image has squared norm three, so all three components have absolute value $1$. The same argument applies to two columns. In either case $R$ maps a cube corner to a cube corner. Then each of the three rows and each of the three columns contributes exactly one, giving $K=6$.

It remains to consider rotations with no common corner in this sense. Each simultaneous triple of incidences must use distinct axes and distinct corner lines among the events of each side. Of the 48 signed row or column equations, exactly 7,296 unordered triples obey these restrictions. Left and right cube rotations and transposition reduce these triples to 11 symmetry classes. For each representative the real intersection contains only signed permutation matrices, which are already accounted for. Thus in the remaining case $K\le2$.

The exact elimination uses the homogeneous quaternion formula $R=Q(w,x,y,z)/(w^2+x^2+y^2+z^2)$ and enumerates the four disjoint charts given by scaling the first nonzero coordinate to one. Each incidence gives a homogeneous quadratic equation. Lexicographic Gröbner elimination on each chart gives either the empty set or a zero-dimensional system. At each stage the program divides the univariate elimination polynomial by all its rational linear factors and applies a real-root count to the quotient. No additional real roots occur. The resulting 33 occurrences of solutions across the 11 representative triples and four charts are checked directly as signed permutation matrices. The symmetry generators permute the finite list of all 48 equations, and the orbit enumeration checks it exhausts the 7,296 triples.

For $K=0,1,2,6,8,24$, respective unnormalized quaternion witnesses are
$(0,1,1,3)$, $(1,2,3,5)$, $(0,1,2,5)$, $(0,1,1,1)$, $(0,0,1,2)$ and $(0,0,0,1)$. Whenever $K>0$, the ray belongs to one of 48 proper real algebraic incidence sets. Each set has Haar measure zero, since any fixed row or column is uniform on the sphere and a fixed-corner equation cuts a circle. With the book's critical-line input, the fixed-depth six-prime word law transfers the same frequencies at each fixed starting ray to positive zeta-zero occurrences counted with multiplicity. [Fixed-depth six-prime sampling](https://github.com/the-omega-institute/trureturing-books/blob/02498d4825e2dd8216eaa861eb1fc0b28068c39a/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md#ou-six-prime-individual-gate-words)

## Verification

The strict root `Omega.RayIncidence.six_witnesses` counts all 48 integer incidence tests for each of the six quaternion witnesses. Its fresh Lean 4.35.0 kernel replay has 74 transitive declarations and zero axioms. Exhaustiveness over all real rays is obtained by the geometric reduction and the exact real elimination. [Integer witness root](OmegaRayIncidence.lean) · [Hosted replay](ReplayRayIncidence.lean) · [Symmetry, real elimination and examples](fixed-ray-windows.py) · [Strict library revision](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8) · [Replay paths](arbitrary-starting-ray-counts.md)
