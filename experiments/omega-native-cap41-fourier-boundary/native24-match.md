# A 24-station match in the original period-41 model

One ordered table of 529 rows matches the frozen arithmetic Gram matrix on 24 consecutive stations at every span in $`[0.0103999,0.0104001]`$. The row order, labels and integer initial states are fixed across the interval. Only the probabilities of the initial states depend on the span. Pairing this construction with the [24-station Fourier crossing](fourier24.md) gives a two-sided bound for the first native 24-station matching span across all legal tables.

## Ordered guard and first tagged returns

The [launch data](native24-launches.json) give a chronological word in the original 65-letter alphabet and a primitive integer vector for each of 23 cycles. For a word of length $`p`$, use the payloads $`v_0=2x`$, $`v_{t+1}=g_t v_t`$. The replay checks integral payloads, the same nonzero squared norm throughout each word, and $`v_p=v_0`$ with $`2\le p\le41`$. Each phase of every word has its own odd prime tag $`q_t`$. The row sends $`q_t v_t`$ to $`q_{t+1}v_{t+1}`$ using the same orthogonal letter on that payload and rational scale $`q_{t+1}/q_t`$, with the next label taken cyclically.

The compiler chooses the first original letter producing each prescribed next payload, so a repeated transition may use an equivalent letter on its specified vector. This choice is deterministic and does not change any observed payload. The verifier checks every full state against every ordered row. The designated phase row gives the next full state, and the trailing unit-scale identity is the only other passing row. The separate untagged launch passes the identity alone. Distinct full states in each cycle certify the first tagged return. The table has 528 addressed rows and one identity row. [Frozen guard and cyclic compiler](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c298bb2df6f48e01685e8b4cbe3e3cdd543df1/experiments/omega-native-stationary-cap41/stationary-cap41-native.py)

## Exact weights on the closed interval

For each periodic launch, the uniform phase has lag-$`j`$ deficit $`D_{j,k}`$ equal to the sum of the squared differences between the original and lagged payloads, divided by twice the tagged period and the common squared norm. Let $`D`$ collect these columns for $`1\le j\le23`$. The exact replay checks its inverse. With $`\Delta=T/41`$ and $`M=K(0)`$, the scaled arithmetic target is $`b_j=(M-K(j\Delta))/\Delta`$. The bounded support is part of the hypothesis, and the target always uses this same spacing even for launch periods shorter than 41.

On the entire interval, outward rational bounds on the frozen closed form give each entry of $`D^{-1}b`$ greater than $`1/100`$. The verifier combines the coefficients of the common constants $`\log(2\pi)`$ and $`\gamma_{\mathrm E}`$ before taking the interval enclosure. Multiplying by $`\Delta/M`$ gives the probabilities of the nonconstant orbits, whose sum is below $`7/50`$. The remaining probability goes to the constant orbit. Thus each lag deficit is exactly $`1-K(j\Delta)/M`$, and stationarity and unit norm give the full 24-station Gram matrix. The strict mass and entry bounds at the left endpoint extend the match to a neighborhood there by continuity and invertibility of the unchanged basis.

Writing $`\tau_{24}`$ for the Fourier first-match span and $`\eta=(4\cdot41^2)^{-80}`$, the full native matching infimum therefore lies in $`(\tau_{24}+\eta/10^7,0.0103999)`$. Strictness on the lower side comes from the previous separator's strict negative value there and continuity. The 529 rows give the upper bound. The 1,929-row exclusion through $`0.0071`$ tested a specific different ordered table. The exact infimum and its attainment remain open.

## Replay

Save the pinned kernel beside the data and run

~~~sh
python3 -I -B verify_24_station_match.py stationary-cap41-native.py
~~~

The calculation uses the Python standard library. It checks the kernel SHA-256, ordered full-integer guards, the rational inverse and the uniform bounds on every probability. The closed-form arithmetic identity is a frozen input. [Frozen local kernel identity](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L80)
