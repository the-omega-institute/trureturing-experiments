# Two independent compatible tables agree with probability at least 2/17

This note supports the paragraph of Appendix J.2 ("One table for three mirrors") that gives the minimum $2/17$, the diagonal weights $20/68,4/68,9/68$ and the fourteen equality pairs. Program: [independent-table-collision.py](independent-table-collision.py).

## Definitions

Labels are the elements of $V=\mathbb F_2^3$. A *compatible table* is a real symmetric positive semidefinite matrix $A$ on $V$ of trace one such that $A_{xy}$ depends only on the unordered triple $\lbrace x,y,x+y\rbrace$. In particular $A_{0x}=A_{xx}$. Two registers are prepared independently in the tables $A$ and $B$, and both labels are measured. They agree with probability $q(A,B)=\sum_xA_{xx}B_{xx}$. Write $d_x=A_{xx}$ and $p_x=B_{xx}$. A *plane* is a two-dimensional subspace $H$ of $V$. There are seven. Put $I=H\setminus\lbrace0\rbrace$ and $O=V\setminus H$. The *plane state* $P_H$ has the entry $1/4$ on $H\times H$ and $0$ elsewhere.

## Theorem

*The minimum of $q$ over all pairs of compatible tables is $2/17$. For every plane $H$ there is exactly one compatible table $A_H$ with $q(A_H,P_H)=2/17$. It has rank 5 and the diagonal $20/68$ at $0$, $4/68$ on $I$ and $9/68$ on $O$. The pairs that attain the minimum are the fourteen pairs $(A_H,P_H)$ and $(P_H,A_H)$.*

### Step 1: the mass of a plane

For every compatible $A$ and every plane $H$ we show $\sum_{x\in H}d_x\ge8/17$, so the average $g=\frac14\sum_{x\in H}d_x$ is at least $2/17$.

Let $v$ be the vector with entries $3$ at $0$, $1$ on $I$ and $-2$ on $O$. Then

$$
v^{\mathsf T}Av+\sum_{\lbrace i,j\rbrace\subset I}(e_i-e_j)^{\mathsf T}A(e_i-e_j)=9\sum_{x\in H}d_x-8\sum_{x\in O}d_x .
$$

To see this, write $S_{II}$ and $S_{OO}$ for the sums of $A_{xy}$ over unordered pairs of distinct labels in $I$ and in $O$. For $o,o'\in O$ with $o+o'=i\in I$ we have $A_{oo'}=A_{io}=A_{io'}$, so the sum of $A_{io}$ over $I\times O$ is $2S_{OO}$. With $A_{0x}=d_x$ the first term is $9d_0+(1+6)\sum_Id+2S_{II}+(4-12)\sum_Od-4\cdot2S_{OO}+8S_{OO}$. The second term is $2\sum_Id-2S_{II}$. The sum is as claimed. The left side is nonnegative and the trace is one. So $9\cdot4g\ge8(1-4g)$, which gives $g\ge2/17$.

### Step 2: equality in Step 1

Suppose $g=2/17$. Every term on the left vanishes. Since $A$ is positive semidefinite, $A(e_i-e_j)=0$ for $i,j\in I$ and $Av=0$. The first condition says that the three columns of $I$ agree. So all entries on $I\times I$ equal one number $b$, and each row $o\in O$ has one value on $I$. Because $A_{oi}=A_{o+i,i}$ and the translations by $I$ are transitive on $O$, this value $c$ is the same for all rows of $O$. By compatibility $c$ is also the entry at every pair of distinct labels of $O$. The rows of $Av=0$ at $I$, $O$ and $0$ read

$$
3b+3b-8c=0,\qquad 3d_o+3c-2(d_o+3c)=0,\qquad 3d_0+3b-2\sum_{o\in O}d_o=0 .
$$

Hence $b=4c/3$, $d_o=3c$ and $d_0=8c-b=5b$. The trace is $5b+3b+12c=17b=1$. So $b=4/68$, $c=3/68$, $d_o=9/68$ and $d_0=20/68$. This determines $A$. The program confirms that the resulting matrix $A_H$ is compatible and positive semidefinite of rank 5. Its agreement with $P_H$ has probability $(20+3\cdot4)/(4\cdot68)=2/17$.

### Step 3: tables with the right sign pattern

For any $d$ and $p$ with sum one and $g$ as above,

$$
q(A,B)-g=\sum_{i\in I}(g-d_i)(p_0-p_i)+\sum_{j\in O}(d_j-g)p_j .
$$

This follows by expansion from $\sum_Id_i=4g-d_0$ and $\sum_Op_j=1-p_0-\sum_Ip_i$. The minor of $B$ on $\lbrace0,i\rbrace$ is $p_0p_i-p_i^2\ge0$, so $p_0\ge p_i$. If $d_i\le g$ on $I$ and $d_j\ge g$ on $O$, then $q\ge g\ge2/17$.

If $q=2/17$ in this case, then $g=2/17$ and $A=A_H$ by Step 2. For $A_H$ the identity becomes

$$
q(A_H,B)-\tfrac2{17}=\tfrac1{68}\Bigl(4\sum_{i\in I}(p_0-p_i)+\sum_{j\in O}p_j\Bigr).
$$

If this vanishes, then $p_j=0$ on $O$ and $p_0=p_i=1/4$ on $I$. So $B$ vanishes outside $H\times H$, and its entries $B_{0i}=p_i$ equal $1/4$. In a Gram representation $B_{xy}=\langle w_x,w_y\rangle$ we get $|w_i-w_0|^2=0$. All $w_x$ with $x\in H$ agree and $B=P_H$.

### Step 4: the remaining pairs

For each input choose a plane of least mass. If the sign pattern of Step 3 holds for one of the inputs and its chosen plane, Step 3 applies, after exchange of the inputs if necessary. Otherwise each input has a nonzero label at which the pattern fails. This marks the pair by one of $(7\cdot7)^2=2401$ quadruples (plane, label; plane, label). Simultaneous linear maps of $V$ and exchange of the inputs preserve $q$. They divide the quadruples into 17 classes, with sizes $21,28,42^2,84^3,168^8,336^2$.

For each class there is a published [rational certificate with a verifier](https://github.com/the-omega-institute/trureturing-experiments/tree/22d7126ffe82fe1395adf401e7a93d12f2176fd4/experiments/octarcon-compatible-state-collision) that proves a lower bound for $q$ above $2/17$. The verifier was run again for this note. It covers all 2401 quadruples, and its weakest bound is $52955119/450000000$. So these pairs neither beat nor attain $2/17$. Its README explains how a certificate proves a bound. $\square$

The fourteen pairs are different, because the seven plane states are different and have rank 1 while the $A_H$ have rank 5.

## What the program checks

The program checks for each of the seven planes the identity of Step 1, the uniqueness in Step 2 by exact linear algebra, the rank of $A_H$ and the two identities of Step 3. It also recounts the 17 classes. It does not contain the certificates of Step 4.

First posted as a discussion comment on the book repository.
