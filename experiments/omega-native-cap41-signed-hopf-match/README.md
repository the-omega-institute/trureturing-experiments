# One periodic law for signed and Hopf Gram matrices

One fixed 4,971-row integer table, using the original ordered Ω-FRACTRAN guard and tagged period cap 41, gives the frozen arithmetic Gram matrix on 24 consecutive stations for both the signed unit quaternion and every unit-axis Hopf observation. The same stationary law works for all observations at each span in $`[0.059999999,0.060000001]`$. A seven-pair average makes the signed and Hopf lag deficits coincide before the orbit weights are fitted. The earlier 529-row construction matches the signed observation near $`0.0104`$. Its selected 23 cycles have a negative-weight obstruction after a fixed-axis Hopf projection at that span. [Earlier signed match](https://github.com/the-omega-institute/trureturing-experiments/blob/a5c194e4d7ece0efbfa56c20b76a0286957978c6/experiments/omega-native-cap41-fourier-boundary/native24-match.md) · [Exact projected-basis check](check_hopf_basis.py)

## A common lag deficit

Write $`R(x)a=xa\bar x`$ for unit $`x\in\mathbb H`$ and $`a\in\operatorname{Im}\mathbb H`$. For observations $`x`$ and $`y`$ at two times, the signed correlation is $`\langle x,y\rangle`$ and the Hopf correlation on unit axis $`a`$ is $`a^{\mathsf T}R(x)^{\mathsf T}R(y)a`$.

For each cyclic binary word, use three equally weighted pairs of unit pure quaternions $`(i,j),(j,k),(k,i)`$ as its two endpoints. A bit change then has signed correlation zero. The three relative rotation matrices average to $`-I_3/3`$ in either direction of the change. Each relative rotation fixes the unused coordinate axis and negates the other two.

A second family uses four equally weighted pairs $`(1,(-1+s_1i+s_2j+s_3k)/2)`$, where $`s_1s_2s_3=1`$ and each $`s_a\in\{\pm1\}`$. Their signed correlation is $`-1/2`$. Each relative rotation has symmetric part $`-I_3/2+(3/2)nn^{\mathsf T}`$ with $`n=(s_1,s_2,s_3)/\sqrt3`$. The four directions have second moment $`I_3/3`$, so the average symmetric part is zero. The skew parts cancel since the four directions sum to zero. The average is zero for the inverse rotations as well.

Give total weight $`3/5`$ to the first family and $`2/5`$ to the second. A bit change now has signed correlation $`-1/5`$ and mean relative rotation $`-I_3/5`$. With equal bits both correlations are one for every unit axis. Thus, for a cyclic word $`w`$ of period $`p`$, the common lag deficit on $`j`$ is

~~~math
D_j(w)=\frac{6}{5p}\#\{t\in\mathbb Z/p\mathbb Z:w_t\ne w_{t+j}\}.
~~~

This calculation also gives all mixed-axis bilinear correlations $`\mathbb E[\langle R(x_t)a,R(x_{t+j})b\rangle]`$ as the common scalar correlation times $`\langle a,b\rangle`$. A fixed normalized concatenation of any finite collection of unit-axis observations therefore has the same scalar Gram matrix.

## One ordered table

Each mask in the [launch data](hopf24-masks.json) describes one binary word, starting from its least significant bit and proceeding for its listed period. Take seven copies of each word, using each of the seven endpoint pairs. Multiply the endpoints by two so that the allowed payloads are integral with squared norm four. For each ordered endpoint transition the [exact replay](verify_joint_match.py) finds an original letter that realizes it. The identity supplies repeated bits. The 23 mask periods sum to 710.

Assign one distinct odd prime $`q_t`$ to every phase of every copy. With original gate $`g_t`$, place the row $`X\mapsto(q_{t+1}/q_t)g_tX`$, using cyclic index $`t+1`$. The intended row maps the full state $`q_tv_t`$ to $`q_{t+1}v_{t+1}`$. On a distinct tagged state, the numerator contains the launch prime, the row's successor prime, and the coordinates of $`2gv`$. The denominator prime of that row divides neither tag. It cannot divide all coordinates of $`2gv`$, whose squared norm is 16. The same argument excludes all addressed rows at the untagged constant state $`1`$, where the doubled output has squared norm four. Append the identity hold as the last row. Each cycle returns first at its listed period because its tags are distinct. The table has $`7\cdot710+1=4971`$ rows.

## Probabilities for the arithmetic target

Let $`T`$ be in the stated closed interval, put $`\Delta=T/41`$, and use lags $`1\le j\le23`$. With $`M=K(0)`$, solve the exact 23-column system

~~~math
Dz=b,\qquad b_j=\frac{M-K(j\Delta)}{\Delta}.
~~~

The replay inverts $`D`$ over the rationals and checks that the matrix times its inverse is the identity and encloses $`D^{-1}b`$. It uses the frozen local kernel formula, whose domain includes all the lags because $`23\Delta<1/20<\log 2`$. It combines the shared coefficients of the logarithmic and Euler constants before enclosing each row. Every $`z_k>1/200`$, and $`\sum_k (\Delta/M)z_k<3/4`$ on the entire interval. [Frozen local kernel identity](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L80)

Give word $`k`$ probability $`(\Delta/M)z_k`$, split it among the seven copies with the weights above, and start each copy at a uniform phase. Put the remaining probability on the constant orbit. Uniform phases give stationarity. The lag deficits are $`(\Delta/M)b_j=1-K(j\Delta)/M`$, and the common unit diagonal completes all the Gram matrices. The positive weights and residual mass at either endpoint leave an open neighborhood of that endpoint by continuity of the same inverse system. In the common-law problem the signed obstruction also applies. If $`T_*`$ is the infimum of common matching spans, the order-11 leakage bound and endpoint continuity give

~~~math
\tau_{24}+\frac{1}{10^7(4\cdot33^2)^{20}}<T_*<0.059999999.
~~~

The strict lower inequality uses the negative pairing with the order-11 separator at the stated lower endpoint and continuity there. The exact infimum and its attainment remain open. [Order-11 separation](primitive-band-leakage.md) · [Fourier first matching span](https://github.com/the-omega-institute/trureturing-experiments/blob/a5c194e4d7ece0efbfa56c20b76a0286957978c6/experiments/omega-native-cap41-fourier-boundary/fourier24.md)

Run `python3 -I -B verify_joint_match.py stationary-cap41-native.py` with the [pinned gate and interval kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py). The new common law has a written argument and an executed exact replay.
