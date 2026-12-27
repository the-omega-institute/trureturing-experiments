# Readings of the prime addresses, shared gates and one fixed coordinate

Four separate statements of sections 38.18.3 and 38.18.4 rest on finite calculations: the error rates for two devices that sometimes share a gate, the choice of one prime for each of the 64 addresses, the register bits that are missing after one Hopf reading, and the best scale for reading a height in one fixed coordinate. The program `addresses-and-fixed-readings.py` does these calculations exactly or with interval arithmetic.

An address is a divisor $N$ of $30030=2\cdot3\cdot5\cdot7\cdot11\cdot13$. The primes $2,3,5$ carry the signs $\alpha$ and $7,11,13$ the signs $\beta$ of the gate $q\mapsto u_\alpha q\bar u_\beta$, $u_s=(1+s_1i+s_2j+s_3k)/2$. A sign is $+1$ if the prime divides $N$.

## 1. Two devices that sometimes use the same gate

The straight route prepares the attitudes $(I,I)$ in the two devices, the bent route $(I,K)$, where $K$ is the half turn about the third axis. In each trial both devices use one common random gate with probability $\frac1{10}$, otherwise two independent ones. A gate turns an attitude $X$ into $LXR^{-1}$ with $L$ and $R$ among the eight rotations by $\pm120^\circ$.

For independent gates both routes give the same law, since one gate gives the same law from $I$ and from $K$. For a common gate the two outputs are equal on the straight route, and $X^{-1}Y=RKR^{-1}\ne I$ on the bent route. Let $C$ be the set of pairs of different attitudes that a common gate can produce on the bent route. For 100 independent trials and equal prior probabilities the least mean error is $\frac12\sum\min(P,Q)$ over the count vectors, where $P,Q$ are the multinomial laws. Exact integers give

- $0.067734\ldots$ if a record only says whether the attitudes are equal,
- $0.034818\ldots$ if it says whether they are equal, in $C$, or neither.

## 2. Different primes for the 64 addresses modulo 71

For distinct primes the von Mangoldt weight does not vanish, while it does for an address with more than one prime factor. So let each address $N$ be replaced by its own prime $\ell_N\equiv N\pmod{71}$. The 64 addresses lie in 42 residue classes with at most three in one class. A class with $m$ addresses needs its $m$ smallest primes. The largest of all these primes is $1583$. It is needed only in the class of $21$, which contains the addresses $21$ and $3003$ and whose first two primes are $163$ and $1583$. So $1583$ is the least possible bound.

The program also confirms the characters used in the section: with $\beta=(x,y,z)$ one has $\chi_{71}(N)=-xyz$, $\chi_{191}(N)=xy$, $\chi_{479}(N)=-z$, and the $j$ component of $u_\beta i\bar u_\beta$ is $(xy+z)/2$.

## 3. One Hopf reading and two register bits

Let $q=2+i$ and read $x i\bar x$ for $x=u_\alpha q\bar u_\beta$. Up to the factor 5 this is $3w+4\,n\times w$ with $n=Ai$ and $w=AB^{-1}i$, where $A,B$ are the rotations of $u_\alpha,u_\beta$. All 64 addresses give only 16 different readings, each for exactly four addresses, so at least two more binary answers are necessary. The program tests all pairs of the six divisibility questions. Exactly the pairs $(2,7),(7,11),(7,13),(11,13)$ separate all 64 addresses together with the reading. The four addresses with the reading of $30$ are $30,455,715,2310$.

## 4. Ten heights in one fixed coordinate

Consider the zeros of the zeta function on the critical line with ordinates $\gamma\in[31,62]$. These are $\gamma_5,\dots,\gamma_{14}$. Exactly 24 pairs differ by at least $\frac{48}5$. For a preparation of scale $\lambda=2s$ let
$$W(h)=(W_k,W_j)=\frac{(h^2-s^2,\ 2sh)}{h^2+s^2}.$$
The task is to choose $s$ and one fixed coordinate such that the least difference over the 24 pairs is as large as possible.

**The coordinate $W_j$.** Since $W_j=\operatorname{sech}\log(h/s)$ and $|\operatorname{sech}x\tanh x|\le\frac12$, the pair $(\gamma_8,\gamma_{11})$ differs by at most $\frac12\log(\gamma_{11}/\gamma_8)<0.101$.

**The coordinate $W_k$.** For $x<y$ the difference is $2s^2(y^2-x^2)/((x^2+s^2)(y^2+s^2))$. For $(\gamma_{10},\gamma_{14})$ and $(\gamma_8,\gamma_{11})$ these functions of $s$ cross at $\lambda=2s=103.302038387910\ldots$ with the value $0.199161841928199\ldots$ Interval bisection shows that for no other scale the smaller of the two exceeds this value by more than $10^{-13}$, and at the crossing all other pairs differ more. For $s\le1$ or $s\ge1000$ the first pair differs by less than $0.07$.

**Any axis.** For a unit vector $e$ and two difference vectors $c,d$ one has $\min(|e\cdot c|,|e\cdot d|)\le\max_\pm\|mc\pm(1-m)d\|$ for every $0\le m\le1$. The program applies this to the same two pairs with a suitable constant $m$ on each small interval of $s$. The result is that no axis and no scale give more than $0.199161842087979+10^{-12}$. The axis orthogonal to $c-d$ reaches $0.199161842087979$ up to $10^{-12}$ for $s^2$ near $2668$, checked against all 24 pairs. So a tilted axis is better than $W_k$, by about $1.6\cdot10^{-10}$.

First posted as discussion comments on the book repository.
