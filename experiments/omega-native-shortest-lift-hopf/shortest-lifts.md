# Two and three Hopf readings under shortest quaternion lifts

In the original guarded quaternion model, two fixed orthogonal Hopf axes can share the 24-station arithmetic Gram matrix with the signed readout while every adjacent quaternion pair uses a shortest lift. Three orthogonal axes force a constant history under the same lift condition. With longer lifts allowed, the probability of a negative adjacent inner product is at least one third of the common lag-one deficit. The previously verified seven-pair law attains this bound. [Frozen common-law construction](https://github.com/the-omega-institute/trureturing-experiments/blob/013bdf7af07e95b0369b610e67f7bd1b57114bf3/experiments/omega-native-cap41-signed-hopf-match/README.md)

## The distinction between two and three axes

For a unit quaternion pair $`(x,y)`$, write $`\bar x y=c+w`$, where $`c=\langle x,y\rangle`$ and $`w`$ is imaginary. The Hopf observation on a unit axis $`a`$ is $`R(x)a=xa\bar x`$. The two lifts of $`R(x)^{\mathsf T}R(y)`$ are $`\pm(c+w)`$. The length of a great-circle arc from $`x`$ to $`y`$ on the unit quaternion sphere is $`\arccos c`$, so a shortest lift has $`c\ge0`$, with a tie at $`c=0`$. This comparison fixes the initial signed quaternion and the next projected rotation.

Using $`w a=-w\cdot a+w\times a`$ in quaternion multiplication gives
~~~math
\langle R(x)a,R(y)a\rangle=2c^2-1+2(w\cdot a)^2.
~~~
In particular the signed deficit is $`1-c`$ and the Hopf deficit is $`2(1-c^2-(w\cdot a)^2)`$. Let $`(a,b,n)`$ be an orthonormal triple. The average of the two deficits along $`a,b`$ is $`(1-c^2)+(w\cdot n)^2`$. Its difference from the signed deficit is
~~~math
c(1-c)+(w\cdot n)^2.
~~~
For shortest lifts this is nonnegative. Equality in expectation holds precisely when, almost surely, either $`c=1`$, or $`c=0`$ and $`w`$ lies in $`\operatorname{span}(a,b)`$. On the latter event the two individual axis deficits agree with the signed deficit in expectation precisely when each of the two axis components of $`w`$ has conditional second moment $`1/2`$. When the event has probability zero the pair is constant. If the adjacent inner product is bounded below by $`\epsilon>0`$, the mean two-axis deficit exceeds the signed deficit by at least $`\epsilon`$ times the signed deficit.

For three orthogonal axes the mean Hopf deficit is $`\tfrac43(1-c^2)`$. On shortest lifts this exceeds or equals $`\tfrac43(1-c)`$. A shared expected deficit can occur only at zero, forcing $`x=y`$ almost surely. Applied to each adjacent pair in a stationary history, the countable union of the exceptional null sets is null, so the history is constant. Requiring $`c>0`$ almost surely would also force a constant history in the two-axis case. The distinction comes from the ties at a projected rotation angle of $`\pi`$.

## An exact two-axis witness

From the pinned 4,971-row certificate, keep the cycles for the two endpoint pairs $`(j,k)`$ and $`(k,i)`$ and the constant orbit. These pairs have relative rotation axes $`i`$ and $`j`$ and signed inner product zero. Their bit changes therefore attain the shortest-lift tie. Unchanged bits have inner product one. Taking the two copies of each cyclic mask with equal weights gives, at each lag, a signed deficit equal to the mean mismatch fraction. The two Hopf deficits on $`i`$ and $`j`$ have the same value. More strongly, on the fixed plane $`\operatorname{span}(i,j)`$, the mean relative rotation is zero at a mismatch and the identity at a match, so every unit axis in that plane gives the same Gram matrix. On the normal axis the deficit is twice the signed one.

The 23 periods sum to 710. Each retained tagged state follows the same legal transition as before, since its designated row is retained and deleting other rows preserves the first passing row. Distinct phase tags still give the first full-state return. The hold stays last and the constant orbit still uses it. This gives 1,421 rows. All support observations are from pairs with nonnegative inner product even across nonadjacent phases of any one cycle.

In the seven-pair construction the deficit matrix is $`6/5`$ times the same mismatch matrix. Thus multiplying each of its nonconstant mask probabilities by $`6/5`$ gives the two-axis solution. The previous total was strictly below $`3/4`$, so the scaled total is strictly below $`9/10`$, with positive constant mass. The interval $`[0.059999999,0.060000001]`$, cap $`41`$, and target $`K(jT/41)/K(0)`$ for $`j=0,\ldots,23`$ are unchanged. The replay also checks the positive mismatch mass at lag one. The three-axis obstruction therefore excludes this target under shortest lifts.

## Sharp probability of a negative step in the original alphabet

At one native step the sign of the state normalization is preserved by every positive rational row scale. A nonidentity letter is $`x\mapsto ax\bar b`$, where $`a=1/2+(\sqrt3/2)u`$ and $`b=1/2+(\sqrt3/2)v`$ for unit imaginary $`u,v`$. Denote left multiplication by $`u`$ by $`U`$ and right multiplication by $`v`$ by $`V`$. These matrices commute and are skew-adjoint with square $`-I`$. The symmetric part of the letter is $`\tfrac14 I-\tfrac34 UV`$. The product $`UV`$ is a self-adjoint involution, so the symmetric part has spectrum in $`\{-1/2,1\}`$. The identity also satisfies the lower bound. Thus the signed inner product $`c`$ of every adjacent pair of normalized states lies in $`[-1/2,1]`$.

Let $`d`$ be the expected signed deficit, $`d_H`$ the mean of the three expected Hopf deficits, and $`p_-=\Pr(c<0)`$. With $`h=1-c`$,
~~~math
0\le h\le3/2,\qquad \mathbb E h=d,\qquad d_H=\tfrac43(2d-\mathbb E h^2).
~~~
Pointwise, $`h^2-h\le0`$ for $`h\in[0,1]`$ and $`h^2-h\le3/4`$ for $`h\in(1,3/2]`$. Taking expectations and substituting gives $`d_H\ge4d/3-p_-`$. When the readings match, this gives $`p_-\ge d/3`$. Equality in the estimate holds precisely for support on $`c\in\{1,0,-1/2\}`$. Equality in the positive interval forces $`c=-1/2`$, and on the nonnegative interval it forces $`c=0`$ or $`c=1`$.

In the verified seven-pair law the three pure pairs give $`c=0`$ with conditional mass $`3/5`$ at a bit change, and the four tetrahedral pairs give $`c=-1/2`$ with conditional mass $`2/5`$. Unchanged bits and the constant orbit give $`c=1`$. The common deficit is $`6/5`$ times the mismatch probability and the negative-step probability is $`2/5`$ times that probability. This attains the bound for the full fixed arithmetic interval. The optimality assertion concerns adjacent original letters. The $`-1/2`$ lower bound need not hold for a product of multiple letters.

With the pinned joint verifier, its launch data and the pinned kernel in the same directory, run `python3 -I -B verify_shortest_lifts.py verify_joint_match.py stationary-cap41-native.py`. The statement is a finite-period comparison of expected Gram matrices on the same trajectory law.
