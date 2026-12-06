# Can repeated preparations reveal the hidden depth without a ray label?

Use the [twelve-ray reflection-memory experiment](reflected-sign-memory.md). Pick one of the twelve rays uniformly and never tell the observer its name. Prepare two fresh signals on that same ray. The hidden depth is one or two on both signals. Each signal uses fresh gate randomness, with sign correlation $c$ inside a two-step gate history. The observer receives just two same-ray return bits. Sharing the preparation is an experimentally distinct instruction from sharing a zero record or gate word.

## A test that works at every sign correlation

Write $p_q$ and $p_q+d_q(c)$ for the one- and two-step conditional return rates on ray $q$. The finite table gives $d_q(c)=x_q-cy_q$. Compute $p_q=(1+v_q^\top S v_q)/4$ from the nine-dimensional real symmetric block after sign averaging and the preparation coordinates of the preceding experiment. For each depth with conditional rate $r_q$, the chance of agreement of the two bits equals the mean of $r_q^2+(1-r_q)^2$ over the twelve rays. The exact two-minus-one agreement difference is consequently
$$
G(c)=\frac{-492295796373+363792263614c+6503951c^2}{60000000000000000}.
$$
The derivative is positive throughout $[-1,1]$ and $G(1)=-5354042867/2500000000000000$. Guess depth one when the two reports agree and depth two when they differ. With equal depth priors this yields success $1/2-G(c)/2$. Its worst-case advantage over guessing is $5354042867/5000000000000000$, attained at $c=1$.

This is the exact minimax value for the two unlabelled returns, including randomized decision rules. At $c=1$, let $m$ be the two-minus-one change in mean return rate, equal to $-114/300000000$. The differences for outcomes 11 and 00 are $G(1)/2+m$ and $G(1)/2-m$, both negative. For 01 and 10 they are $-G(1)/2>0$ each. The agreement rule therefore already maximizes success at the least favorable parameter. One unlabelled return has zero worst-case advantage because its two laws coincide at $c_*=1705/1819$.

## What exactly is repeated?

At $c_*$ one return has probability $1/4$ at either depth. If a new hidden ray is independently selected for every trial, every sequence of reports consists of independent Bernoulli trials of rate $1/4$ under both hypotheses. If one hidden ray is reused, the change in the probability of two returns is instead
$$
\mathbb{E}_q[(p_q+d_q(c_*))^2-p_q^2]
=-\frac{41717226411968879}{33087610000000000000000}.
$$
Since the mean rates agree, this is also the covariance change. If the experimenter reuses the ray with a specified probability $u$ and redraws it independently otherwise, the change is multiplied by $u$.

For an arbitrary number $n$ of freshly prepared signals on the **same** hidden ray at $c_*$, the two sets of conditional rates are disjoint. Their smallest cross-depth separation is $\delta=1584953/11368750000$. Classify the empirical return fraction by the nearest of the two rate sets, breaking ties arbitrarily. If the empirical fraction is within $\delta/2$ of its true conditional mean, this rule is correct. The binomial variance bound and Chebyshev's inequality give error at most $1/(n\delta^2)$ for every hidden ray. Thus the achievable success tends to one even though the label stays hidden for the entire experiment. This conclusion applies to independent preparations and gate histories conditional on that ray.

Run `python3 shared_preparation.py zeros1` in this directory with python-flint and the Odlyzko table specified in the earlier replay.
