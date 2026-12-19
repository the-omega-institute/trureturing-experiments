# Finite native Bell witnesses near full retention

In the fixed Pell laboratory, each of the five words below has a positive
signed Bell score strictly above the empty word's score of $14/5$. The retention
$c=1-\eta$ is constant within each word.

| $\eta$ | $k$ | $m$ | Beats | Outward enclosure of the signed score |
| --- | ---: | ---: | ---: | --- |
| $1/10$ | 2 | 13 | 82 | $[2.820801624897,2.820801624898]$ |
| $1/32$ | 8 | 62 | 388 | $[2.827783946603,2.827783946604]$ |
| $1/128$ | 36 | 155 | 1002 | $[2.828388774479,2.828388774480]$ |
| $1/512$ | 147 | 80 | 774 | $[2.828424755439,2.828424755440]$ |
| $1/1024$ | 294 | 759 | 5142 | $[2.828426533556,2.828426533557]$ |

The word is $A^k(CCA)^m$, with chronological native pairs $A=(0,10)$ and
$C=(11,16)$. Counts stop one pair before the first $A$ boundary with $v\ge u$,
then at the first $CCA$ boundary with $v\ge u$. Here $u,v$ are the two
coordinates of the upper block defined below. For each listed $\eta$, the replay
certifies $k\le\lceil 1/(3\eta)\rceil-1$, $m\le\lceil 5/(2\eta)\rceil$,
$0\le v/u-1\le 2\eta^2$, and the finite loss inequalities

$$
\frac{L\eta^2}{2(1+3(1-\eta)^2)}
\le L-s
\le L(4\eta^2+\eta^4/2),
\qquad L=2\sqrt 2,
$$

where $s$ is that word's signed score. The five rows concern these specific
words at the listed retentions.

## Replay

Run from this directory with Python 3.12 or newer.

~~~sh
python3 -I -B replay.py
~~~

Python's standard library is sufficient. The script checks the gate identities,
makes 120 exact comparisons with the original $4\times4$ matrix recurrence,
certifies the crossings and scores with outward-rounded intervals, and compares
the computed JSON byte for byte with [the original witness](replay.json). It
writes the matching JSON to stdout. The witness SHA-256 is
`dc970fb40267f8b26b1a242878e7536b4c9d77b0bf565d6c0c3bc92dcb5e3b9f`.
The archived field named `normalized_leading_loss` preserves the exact scalar
$2((1-z^2)/4)^2+(1+z^2)/8=7/32$ for $z^2=1/2$.

With a local trureturing checkout that already holds the pinned objects,
verify the ten Lean source hashes and rederive the Bell matrix from the nine
matrix square before replaying.

~~~sh
python3 -I -B replay.py --trureturing /path/to/trureturing
~~~

## Exact laboratory recurrence

Use the basis $(1,i,j,k)$ and seed $ww^{\mathsf T}/10$ with
$w=(2,1,1,-2)^{\mathsf T}$. For address $g$, use the bilateral quaternion map
$q\mapsto a q\bar b$ with the native half-unit rotors at indices
$\lfloor g/8\rfloor$ and $g\bmod 8$. Compose it with the throat
$q\mapsto \bar q\,i$ to obtain the real beat matrix $G_g$. Every beat sends
$Z$ to $M^2/\operatorname{tr}(M^2)$, where
$Y=G_g ZG_g^{\mathsf T}$ and $M=cY+(1-c)\operatorname{diag}(Y)$. The score
is $\operatorname{tr}(ZB)$ for the fixed reader
$B=E_{02}+E_{21}+E_{20}-E_{12}$ of the nine-matrix square.
[Beat and conjugation](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/LabelledQubit/LaboratoryFrame.lean#L28-L34) ·
[Laboratory fold and reader](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/SheetBeat/PellLaboratoryTransport.lean#L302-L362) ·
[Fixed seed and score](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/SheetBeat/PellLaboratoryBellGap.lean#L208-L249)

In the basis $(e_0-e_3,e_1+e_2,e_0+e_3,e_1-e_2)/\sqrt 2$, write the two
blocks as $\frac12\left(\begin{smallmatrix}p+v&u\\u&p-v\end{smallmatrix}\right)$
and $\frac12\operatorname{diag}(q+t,q-t)$, with $p+q=1$.
The initial tuple $(p,q,u,v,t)$ is $(1,0,4/5,3/5,0)$. Both pairs have
ordered product $I$. In coordinates transported by the prefix product, $A$
applies two axis pinches. The pair $C$ applies a pinch in the block
$X$ basis followed by an axis pinch.

The pulled-back diagonal is linear. The script checks it on the five
coordinate vectors at each pair and cycle prefix. Its axis map sends
$(p,q,u,v,t)$ to $((p+q)/2,(p+q)/2,0,(v+t)/2,(v+t)/2)$.
Its block $X$ map sends the tuple to $(p,q,u,0,0)$. After mixing the
appropriate diagonal with the inlet at weights $\eta$ and $c$, let
$(p',q',u',v',t')$ be the mixed tuple. Put
$P=p'^2+u'^2+v'^2$, $Q=q'^2+t'^2$ and $N=P+Q$. Squaring the explicit
blocks and dividing by their total trace gives
$(P,Q,2p'u',2p'v',2q't')/N$. The terminal frame is the identity and the
score is $2(u+v)$.

The numerical replay encloses this block recurrence on a dyadic grid with
4096 bits for the first four rows and 16384 bits for the last row. It floors
lower endpoints, ceils upper endpoints, and requires disjoint bounds to
certify $v<u$ or a lower bound on $v-u$ to certify $v\ge u$. The decimal
endpoints are rounded outward again.
