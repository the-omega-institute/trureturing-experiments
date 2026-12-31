# Exact stationary station counts in two cap-41 windows

For the original signed quaternion model with tagged periods at most 41, write $`T=41\Delta`$ and use the frozen arithmetic Gram at spacing $`\Delta`$. The first station count excluding stationary matching is exactly 23 for $`T\in[9.9\cdot10^{-9},0.00026608]`$, and exactly 24 for $`T\in[0.000675,0.006]`$. A single ordered table with 1,760 rows supplies all the matching laws in these two windows. The next-station exclusions apply to the full native stationary closure.

## One table for the matching laws

Take the 70 launch cycles of the earlier replay and the 28 launches in [the bridge data](bridge-data.json). Group their chronological words up to cyclic rotation, with one row block per representative. This produces 80 blocks and 1,759 addressed rows. Give every phase a private odd prime and put the unit-scale identity last. A launch for a rotated word starts at the corresponding address in its representative block. Its phase-zero integer payload is twice the original primitive direction, so starting there preserves the corresponding signed normalized cycle.

For a block with consecutive private primes $`q_t,q_{t+1}`$, the row uses the scale $`q_{t+1}/q_t`$ and the native letter of that phase. The verifier checks the full four-coordinate guard against all rows for every tagged state of the supplied launches. Each addressed state's passing rows are its prescribed row and the final hold. Its first passing row sends it to its prescribed successor. Distinct phase addresses give the first tagged return. The hold is the only passing row on the constant launch. Thus the inherited arithmetic certificates for the original 70 normalized cycles apply to the combined table. [Native compilation and phase semantics](attainment.md#native-model-and-universal-table)

## The 22-station matching window

The earlier 70-word replay matches the first 21 lag deficits on the interval from $`9.9\cdot10^{-9}`$ through $`0.00026595`$. The last basis of that certificate has 21 launch columns. On the additional closed interval $`[0.00026595,0.00026608]`$, its exact inverse sends the scaled target $`b(T)`$ to weights all greater than $`1/40`$. Rescaling by $`T/(41K(0))`$ gives total nonconstant probability less than $`3/500`$. The remaining mass is put on the constant orbit. Conditional uniform phases on each selected cycle give a stationary joint law. These matching laws, together with the full-class 23-station exclusion through $`0.00026608`$, establish the first count. [Inherited 70-word certificate](README.md) · [Full-class lower endpoint](onset.md#all-period-dual-certificate)

## The 23-station matching window

On $`[0.000675,0.00084665]`$, use the two 22-column bases specified by the bridge data. Let $`D_c`$ be the rational lag-deficit matrix at corner $`c`$. The corner consists of one endpoint for the logarithmic term and one endpoint for the linear term of the arithmetic enclosure. The two corners at the same logarithmic endpoint use the same basis. Each inverse is checked exactly.

For fixed $`T`$, write $`b(T)=L(T)+e(T)`$, where $`L`$ is affine in the two rectangle parameters and $`e(T)`$ is the analytic remainder. The bounds at each corner enclose every component of $`D_c^{-1}(L_c+e(T))`$ for all spans in the interval. Each scaled weight is greater than $`1/250`$, and their rescaled sum is less than $`1/50`$. If $`\theta_c`$ are the bilinear rectangle weights of $`T`$, then $`\sum_c\theta_c=1`$ and $`\sum_c\theta_c(L_c+e(T))=b(T)`$. Mixing those corner laws gives an exact match on the same table, including the endpoints. The earlier 70-word certificate extends that match from $`0.00084665`$ through $`0.006`$.

The existing 23-lag functional is strictly positive on every cap-41 nonzero Fourier deficit column and vanishes at zero. Its arithmetic pairing stays negative on the additional interval $`[0.00026608,0.00084665]`$, as verified at the four corners with the signed remainder included. Above $`0.00084665`$, the earlier replay proves the negative sign through $`0.006`$. Thus the complete 23-station matching window has first excluded count 24. [Inherited 23-lag functional and upper window](README.md#exact-replay)

Run the verifier with the [pinned arithmetic kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py) beside the other cap-41 files.

```sh
python3 -I -B verify_station_windows.py stationary-cap41-native.py
```
