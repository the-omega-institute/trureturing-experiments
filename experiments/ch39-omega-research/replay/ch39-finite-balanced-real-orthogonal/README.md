# A balanced real carrier with local factors of dimensions two and four

The eight-dimensional carrier is \(\mathbb R^2\otimes\mathbb R^4\). The common gates act by tensor products of four explicitly given ordered pairs. Put
\[
S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad Z=\operatorname{diag}(1,-1).
\]
The pairs are \((S,I_4)\), \((Z,I_2\oplus S)\), \((I_2,S\oplus I_2)\), and \((I_2,Z\oplus I_2)\). They generate a finite group of signed permutation matrices.

Solving the exact real commutant equations gives real dimension five. The two projectors onto the \(I_2\)-tensored coordinate planes are central and each has rank four. On the first support the commutant is real scalar. On the second support the replay gives two commuting-with-gates operators \(P,Q\) with \(P^2=Q^2=-I\) there and \(PQ=-QP\). They and their product give the quaternion units. The two projectors and these three quaternion directions form an independent basis of the commutant.

The old points \(p(u)=(1,u)\) for unit quaternions \(u\) span this commutant and satisfy \(p(x)p(y)^*p(z)=p(xy^{-1}z)\). Each of the five basis operators has squared norm \(1/2\) under normalized whole-space trace. Since distinct basis operators are orthogonal, the normalized trace pairing of old points is \((1+\langle x,y\rangle)/2\). Here the point relation uses whole-space trace. A single pair of antipodes has values \(1,-1\) on the two central supports.

The product of local real symmetric observables spans 30 of the 36 global symmetric dimensions. The other six dimensions are tensor products of local skew-symmetric matrices. Put \(D=S\otimes(S\oplus0_2)\). This is a real symmetric matrix with trace zero and spectrum in \(\{-1,0,1\}\). The states \((I_8+D)/8\) and \((I_8-D)/8\) agree on every local symmetric product. Their expectations of \(D\) are \(1/2\) and \(-1/2\), respectively. Trace-one normalization leaves 29 visible affine parameters out of 35. Thus this model satisfies the stated point law and finite gate assumption, while local real product readings fail tomography.

The [three-plane proof](THREE-PLANES.md) independently excludes the same balanced commutant for common gates acting factorwise on three real two-dimensional factors. It uses the determinant map of the actual \(O(2)\) lifts and applies to compact disconnected closures as well.

## Replay

Use Python 3.11 or later without optimization. The standard-library program solves the linear commutant and observable equations over rational numbers. It checks the quaternion relations, mother kernel, rank counts and two density matrices exactly.

~~~sh
run_dir=$(mktemp -d)
python3 -B verify.py > "$run_dir/real-carrier.json"
cmp expected.json "$run_dir/real-carrier.json"
~~~

[Chapter 39 finite gates](https://github.com/the-omega-institute/trureturing-books/issues/9441)
