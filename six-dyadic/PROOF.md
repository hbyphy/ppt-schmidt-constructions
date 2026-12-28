# A six-level PPT state with denominator 131072

All ranks of kets are matrix ranks over the complex numbers. Write
$P_X=|\operatorname{vec}X\rangle\langle\operatorname{vec}X|$ with row-major
vectorization, and $\Gamma$ for partial transpose on the second factor.
Use zero-based indices.

**Claim.** The supplied integer matrix $W$ divided by $2^{17}$ is a
state. Its ranks before and after partial transpose are $(14,36)$.
Its corresponding Schmidt numbers are exactly $(4,2)$.

## 1. Matrix

In coordinates $y=(t,u,f,g,v,a,i,b,c,d,e,j,l,r)^T$ define
$Fy=\operatorname{vec} X(y)$ by
\[
 X(y)=\begin{pmatrix}
 t&u+a/5&f&g&a&b\\
 u&v&g-a/5&i&b&c\\
 f&g-a/5&a&b&c&d\\
 g&i&b&c&d&e\\
 a&b&c&d&j&l\\
 b&c&d&e&l&r
 \end{pmatrix}.
\]
Here $i$ is a coordinate. We use $\mathrm i$ for the imaginary unit.
Put
\[
 V=\operatorname{diag}(49152,2480,500,20,16000,25,80,5,4,20,200,
                 5000,2480,49152)+5(E_{ae}+E_{ea}),\qquad W=FVF^* .
\]
The only coupled two-by-two block has determinant $4975>0$ and all
diagonals are positive. Reading one entry for each coordinate gives
a left inverse of $F$. Thus $W$ is positive of rank 14. Multiplication
gives integer entries and trace $131072$. The file numerator.csv is
$W$. The file pt.csv is $G=W^\Gamma$, with $G_{ij,kl}=W_{il,kj}$.

## 2. Strict PPT and the upper bound on the transpose

Write $C_{ii}=G_{ii}$ and $C_{ij}=-|G_{ij}|$ for $i\ne j$, now
using single indices from 0 to 35. In row-major order use
\[
 d=\operatorname{vec}\begin{pmatrix}
 1&1&10&8&5&29\\1&2&26&15&30&23\\10&26&73&56&173&23\\
 8&15&56&197&25&18\\5&30&173&25&2&1\\29&23&23&18&1&1
 \end{pmatrix}.
\]
The 36 checks are the integer multiplication
\[
 Cd=\operatorname{vec}\begin{pmatrix}
 3547&440&3&17&5&5\\490&12203&52&40&8&11\\135&1&10&2&2&5\\
 40&11&2&3&1&30\\10&3&2&1&3253&1211\\20&3&5&30&1211&3319
 \end{pmatrix}>0.
\]
The matrix $S=\operatorname{diag}(d)G\operatorname{diag}(d)$
has strict diagonal dominance with positive diagonal. For every
nonzero $S_{ij}$ above the diagonal subtract the projector on
$e_i+\operatorname{sgn}(S_{ij})e_j$ with weight $|S_{ij}|$. The
remainder is diagonal and strictly positive. Undoing the diagonal
scaling preserves the support on at most two product positions in each
term. Thus $G$ is positive definite and has Schmidt number at most
two. If it were separable then $W$ would be separable as well.

## 3. Why Schmidt rank three cannot suffice

For a block matrix
$\left(\begin{smallmatrix}T&Z^T\\Z&H\end{smallmatrix}\right)$
with $H=H^T$, if its bottom block row spans all rows, we have
$[T\ Z^T]=L[Z\ H]$. Then $T=LHL^T$ is symmetric. This argument uses
ordinary transpose over the complex numbers.

Apply this observation to $X$ split after the first two rows and
columns. If $\operatorname{rank}X\le3$ and $a\ne0$, the last four
rows have rank at most two, because $T_{01}-T_{10}=a/5$. Their first
four columns are
\[
 \begin{pmatrix}A&B\\ B&C_0\end{pmatrix},\qquad
 A=\begin{pmatrix} f&g-a/5\\g&i\end{pmatrix},\qquad
 [B\ C_0]=\begin{pmatrix}a&b&c&d\\b&c&d&e\end{pmatrix}.
\]
Both $B$ and $C_0$ are symmetric. The same observation and
$A_{01}-A_{10}=-a/5$ force the two-row band to have rank at most
one. Thus $(ae-bd)+(bd-c^2)=0$. In particular for every $y$,
including $a=0$,
\[
 \operatorname{rank}X(y)\le3
 \quad\Longrightarrow\quad
 q(y)=|c|^2-\operatorname{Re}(a\bar e)\ge0 .
\]
In any positive pure decomposition of $W$, all columns are orthogonal
to its kernel. They therefore have the form $Fy_s$. Applying a left
inverse to the covariance gives $\sum_s y_sy_s^*=V$. Consequently
$\sum_s q(y_s)=4-5=-1$, impossible if all ranks are at most three.
This proves the lower bound against arbitrary complex ensembles.
Together with section 2 it also gives $\operatorname{SN}(G)=2$.

## 4. Matching upper bound by 32 columns

A column $y$ of weight $w$ contributes $wyy^*$ to $V$. Coordinates
not specified are zero. Take all eighth roots of unity $\zeta$ and
both signs $s=\pm1$. For each of these sixteen columns take weight
$1/4$ and set
\[
 a=1,\quad c=\zeta,\quad e=\tfrac54(1+s\mathrm i),\quad
 f=\zeta^{-1},\quad t=\zeta^{-2},\quad j=\zeta^2,\quad r=e^2/\zeta .
\]
Delete row and column 1. On indices $0,2,4$ and $3,5$, the remainder
splits into $(\zeta^{-1},1,\zeta)^T(\zeta^{-1},1,\zeta)$ and
$(c,e)^T(c,e)/c$. Restoring a row and a column increases rank by at
most two. The sum over phases kills all cross terms except $a,e$
and $f,r$. Averaging the signs kills the latter since the mean of
$e^2$ vanishes. The $a,e$ entry is 5. The variances used at
$t,f,a,c,j$ are each 4, and at $e,r$ they are $25/2,625/16$.

For each fourth root $\omega$ take weight $5/4$ and
\[
 b=1,\qquad d=\omega,\qquad g=\omega^{-1},\qquad l=\omega^2 .
\]
In parity order only the two off-diagonal blocks remain, and the last
row of each is $\omega$ times its middle row. The sum consumes
variance 5 at each listed coordinate, with no cross terms. This
exhausts $b,c$. The remaining twelve positive diagonal weights are
assigned to their individual coordinate columns. In coordinate order
with exhausted entries omitted their ranks are
$1,2,2,4,1,4,2,4,2,1,2,1$.
Every column thus has rank at most four. This proves equality. The
verifier also checks the 1152 order-five minors in
$\mathbb Q[\zeta_8]$ and all covariance entries.

## 5. An optional global rational witness

We give a separate proof on the full Hilbert space. It also makes
strict block positivity quantitative. The large coefficient in this
witness is chosen for a simple proof and gives a conservative bound.

Let $F^+=(F^*F)^{-1}F^*$, $P=FF^+$, and let $Q$ represent $q$, so
$Q_{cc}=1$ and $Q_{ae}=Q_{ea}=-1/2$ with all other entries zero.
Define
\[
 \mathcal W=(F^+)^*QF^+ + 2^{-18}I + 2^{300}(I-P).
\]

**Approximate completion lemma.** Suppose
$X_0=\left(\begin{smallmatrix}T&Z^T\\Z&H\end{smallmatrix}\right)$
has operator norm at most one, $H=H^T$, and $T$ is two by two.
Write $\epsilon=\sigma_{k+1}(X_0)$, $s=\sigma_k([Z\ H])$ and
$\alpha=|T_{01}-T_{10}|$, with decreasing singular values indexed
from 1 and $1\le k\le\dim H$. Then
$\alpha s^2\le18\epsilon$.

For $s\le2\epsilon$ use $\alpha\le2$ and $s\le1$. Otherwise, truncate
the singular value decomposition of $X_0$ at rank $k$. The error is
$\epsilon$ and the truncated matrix has norm at most one. Its bottom
rows still have rank $k$, with $k$th singular value greater than
$s/2$. Multiplying the top rows by the pseudoinverse of the bottom
rows gives a matrix $L$ of norm at most $2/s$ that expresses the top
rows as combinations of the bottom rows. For the original matrix,
both $T-LZ$ and $Z^T-LH$ then have norm at most
$\epsilon(1+2/s)$. By transposing the second difference, we get
$\|T-LHL^T\|\le\epsilon(1+2/s)^2$. Compare the two off-diagonal
entries to conclude the lemma.

For a unit vector $u$ of Schmidt rank at most three, set $y=F^+u$,
$\delta=\|(I-P)u\|$. The matrix $X(y)$ has Frobenius norm at most
one and $\sigma_4(X(y))\le\delta$. Write $s_3$ for the third singular
value of its bottom four rows and $s_2$ for the second singular value
of $[B\ C_0]$. Apply the lemma twice, first with $k=3$, then with
$k=2$ on the inner four-square submatrix. Its third singular value
is at most $s_3$. We obtain
\[
 |a|s_3^2\le90\delta,\qquad |a|s_2^2\le90s_3,\qquad
 |a|^3s_2^4\le 90^3\delta .
\]
If $h=-q(y)>0$, then $h\le|a|$ since $|e|\le1$. Also
$h\le |ae|-|c|^2\le |ae-c^2|\le2s_2$, since the last polynomial
is the sum of two minors, each bounded by the product of the first
two singular values of the band. Hence $h^7\le16\cdot90^3\delta$.
If $\delta\le2^{-150}$ this gives $h<2^{-18}$. For larger $\delta$
the penalty $2^{300}\delta^2$ exceeds one. This proves strict
3-block positivity. Yet
\[
 \operatorname{Tr}(\mathcal W W)=-1+2^{-18}2^{17}=-1/2,\qquad
 \operatorname{Tr}(\mathcal W W/2^{17})=-2^{-18}.
\]
The first summand of $\mathcal W$ has one negative eigenvalue by
congruence on the range. The two additions are positive semidefinite,
and the negative expectation forces exactly one negative eigenvalue
to remain. Since decomposable witnesses are nonnegative on PPT
states, this witness is indecomposable.

This preprint uses the two-row idea of
[Singh, Section IV](https://arxiv.org/pdf/2612.20617#page=3).
The original rank-fourteen and the minimum-rank versions use
different matrices. No priority claim is made.
