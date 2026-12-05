# Certifying the optimal four-corner parity error exponent

A single unknown corner permutation acts on every copy of the same normalized complex four-corner state. The even and odd classes have equal priors and the permutation is uniform within its class. Let $E_m$ be the minimum error over preparations and joint measurements for $m$ copies. Its exponential rate is $\lim E_m^{1/m}=\delta^2$, where $\delta$ minimizes the largest overlap with an odd translate. The optimal overlap is $2/(3+c)$, approximately $0.641348924$. Here $c$ is the root in $(0.1184273103,0.1184273104)$ of

$$
c(c+2)^3(1-c)^2+(c+1)^2-4c(c+2)^2=0.
$$

The lower bound on $E_m$ follows by matching each even permutation with a worst-overlap odd translate. Projecting onto the even orbit span supplies the matching upper exponential rate. An explicit algebraic probe attains the displayed overlap and the local equalities used below. [Error exponent proof](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7433425344) · [Algebraic probe and all twelve odd permutations](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7433468555)

From the repository root, run the exact certificate with Python 3 and its standard library.

    python3 experiments/octarcon-parity-rate/verify.py

The program isolates the algebraic root, encloses every feasible probe with overlap at most $T=641348926/10^9$, and tests six determinant signs on the enclosure. The global part uses integer arithmetic. The local derivative bounds use rational arithmetic. The program raises an exception if any box or sign remains unresolved.

## Enclosing every feasible probe

Use the normalized Hadamard coordinates of the four-corner permutation module. Let $a$ be the mass of the constant component and $x\le y\le z$ the masses of the other three components $v_1,v_2,v_3$. Thus $z=1-a-x-y$. For cyclic $(i,j,k)$ put $h_i=\operatorname{Re}(\bar v_j v_k)$ and $(u_1,u_2,u_3)=(x,y,z)$. Two transpositions and two four-cycles fix each partition line. Their maximum magnitudes on this line are

$$
a+u_i+2|h_i|,\qquad
\sqrt{(a-u_i)^2+4(u_j u_k-h_i^2)} .
$$

Write $k_i=4h_i^2$. A feasible input has $T-a-u_i\ge0$ and

$$
\max(0,4u_j u_k+(a-u_i)^2-T^2)
\le k_i\le\min(4u_j u_k,(T-a-u_i)^2).
$$

Three complex numbers are three real planar vectors. Their real Gram matrix has determinant zero. Squaring that identity gives $(4xyz-\sum_i u_i k_i)^2=k_1 k_2 k_3$. The verifier bisects the unit cube in the coordinates $a,x,y$, cycling axes. It discards a box when ordering, the overlap bounds, or the squared identity exclude it. Both closed children include their common boundary. Every feasible box remaining lies in the cube of radius $4/10^6$ in the maximum norm centered at $(33955,71932,286719)/10^6$.

## Proving uniqueness of the minimizer in reduced coordinates

Write $(b,e,d)=(h_1,h_2,h_3)$. Flip the signs of two of the nonconstant amplitudes as needed to take $b,e\ge0$. This preserves all twelve overlap bounds. The overlap and determinant equations bound $b,e,d$ in the intervals used in the program. In the six coordinates $(a,x,y,b,e,d)$ the candidate attains equality on these six functions, in the order used by the verifier:

$$
a+x+2b,\quad a+y+2e,\quad a+z+2d,\quad a+z-2d,\quad
(a-x)^2+4(yz-b^2),\quad (a-z)^2+4(xy-d^2).
$$

The first four equal $\delta$ and the last two equal $\delta^2$. Every feasible probe also satisfies the unsquared equation $G=xyz+2bed-xb^2-ye^2-zd^2=0$. Append the gradient of $G$ as the seventh row of the Jacobian of the six displayed functions.

Compare the algebraic probe with any probe of equal or smaller maximum overlap. Both reduced points lie in the proven box. Integrate each row of the Jacobian on the straight segment joining the two. Each entry of the integrated matrix lies in the interval used by the verifier, including when the segment leaves the Gram surface. For the seventh function, the endpoint difference is zero. For the first six it is nonpositive. The signed maximal minors obtained by omitting each of the first six rows are strictly negative throughout these entry intervals. The cofactor row relation therefore forces all six endpoint differences to vanish. A nonzero maximal minor gives column rank six, so the displacement is zero. This proves global optimality and uniqueness for these ordered masses and signed real Gram coordinates.
