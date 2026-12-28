# A six-by-six PPT state with Schmidt numbers (4, 2)

Mathematical draft, 28 December 2026. Please check independently.
All statements refer to complex decompositions, even though the state
itself is rational and real. Partial transpose is denoted by $\Gamma$.

**Theorem.** The matrix in [numerator.csv](numerator.csv), divided by
$270002754956502214$, is a state $\rho$ on $\mathbb C^6\otimes
\mathbb C^6$ with
$$
 \rho\ \succeq0,\qquad \rho^\Gamma\ \succ0,\qquad
 (\operatorname{rank}\rho,\operatorname{rank}\rho^\Gamma)=(14,36),
 \qquad (\operatorname{SN}\rho,\operatorname{SN}\rho^\Gamma)=(4,2).
$$
In particular $M_{\rm PPT}(6,6)\ge4$. This does not determine the
maximum. The two Schmidt numbers are invariant under nonzero positive
rescaling throughout this proof.

## 1. Definition without a large table

Write $P_M=|\operatorname{vec}M\rangle\langle\operatorname{vec}M|$
with row-major vectorization. Let $S(a,b,c)$ be the symmetric
two-by-two matrix with rows $(a,b),(b,c)$, let $J=E_{01}-E_{10}$,
and put $\delta=1/1000$. In 14 scalar coordinates
$v=(y_0,\ldots,y_4,f,g,i,j,l,m,n,p,u)$ set
$$
 \begin{aligned}
 z&=y_1+3y_3,& B&=S(y_0,y_1,y_2),& C&=S(y_2,y_3,y_4),\\
 A&=S(f,g,i)+\delta zJ,&D&=S(j,l,m),& T&=S(n,p,u)+\delta zJ,\\
 X(v)&=\begin{pmatrix}
     T&A^{\mathsf T}&B\\ A&B&C\\ B&C&D
     \end{pmatrix}. &&
 \end{aligned}
$$
Use the linear map $Fv=\operatorname{vec}X(v)$ and the diagonal matrix
$$
 V=\operatorname{diag}(10/9,1,1,9,730/9)
       \oplus 10^3 K\oplus10^5K\oplus10^{10}K,
 \qquad K=\operatorname{diag}(2,1,2).
$$
The integer numerator is $W=4500000\,R$, where $R=FVF^*$. Its 262
nonzero entries are specified by these formulas. All coordinates are
recoverable from the entries of $X$, so $F$ has rank 14. Thus $R$
is positive of rank 14.

## 2. The two nested rank implications

A pure vector in a positive decomposition of $R$ must belong to its
range. In fact it is orthogonal to every vector in the kernel of $R$
by nonnegativity of the individual summands. Consequently if
$R=\sum_\nu P_{X(v_\nu)}$, the full column rank of $F$ implies
$\sum_\nu v_\nu v_\nu^*=V$. This holds by applying any left inverse
to the column factors on both sides of the equality. All weights are
absorbed into the unnormalized complex columns.

**Lemma.** If $\operatorname{rank}X(v)\le3$, either $z=0$ or the
two-by-four matrix $[B\ C]$ has rank at most one.

*Proof.* Write $Z=\binom AB$ and
$H=\left(\begin{smallmatrix}B&C\\C&D\end{smallmatrix}\right)$.
The bottom four rows are $[Z\ H]$. If they have rank three, they span
the row space of $X$, so there is a two-by-four matrix $L$ with
$$
 [T\ Z^{\mathsf T}]=L[Z\ H].
$$
Since $H=H^{\mathsf T}$, this gives $T=LHL^{\mathsf T}$.
In particular $T$ is symmetric, hence $z=0$.

Otherwise the bottom four rows have rank at most two. Their first
four columns are $\left(\begin{smallmatrix}A&B\\B&C\end{smallmatrix}\right)$.
If $[B\ C]$ has rank two, $[A\ B]=L'[B\ C]$ for a two-by-two $L'$,
so $A=L'C(L')^{\mathsf T}$ is symmetric and again $z=0$. This
exhausts the cases. No inverse of a possibly singular block is used.
$\square$

## 3. A three-moment obstruction over the complex numbers

Let $G=y_0+6y_2+9y_4$. If $[B\ C]$ has rank at most one, then
$$
 y_0 y_2=y_1^2,\qquad y_1y_3=y_2^2,\qquad y_2y_4=y_3^2.
$$
The sum with coefficients $1,6,9$ gives $z^2=y_2G$. In both cases
of the lemma,
$$
                     |z|^2\le |y_2|\,|G|.
$$
Thus a decomposition into matrices of rank at most three would give,
by Cauchy–Schwarz,
$$
 \left(\sum_\nu |z_\nu|^2\right)^2
 \le \left(\sum_\nu |y_{2,\nu}|^2\right)
           \left(\sum_\nu |G_\nu|^2\right).
$$
The three sums are fixed by $V$ and equal to
$82$, $1$ and $10/9+36+81(730/9)=59464/9$, respectively. This is
impossible since
$$
                 82^2-59464/9=1052/9>0 .
$$
This proves the lower bound four. Equivalently, the Hermitian form
$|G|^2/162+(81/2)|y_2|^2-|z|^2$ is nonnegative in the two cases
of the lemma, with expectation $-1043/1458$ on the unnormalized
covariance. The verifier computes the three sums directly from the
integer numerator. It does not use a proposed decomposition in this
step. The numerical gaps are unnormalized and do not measure noise
tolerance.

## 4. A matching ensemble of length 23

Use the following weighted vectors $v$ for $V$, with unspecified
entries zero. The projector on $X(v)$ receives the same weight for
$R$. Each weight is strictly positive.

1. For each $\omega\in\{1,-1,\mathrm i,-\mathrm i\}$ and
   $\sigma\in\{1,-1\}$ put $\alpha=3\omega$ and take weight $1/8$,
   with $y_1=1,\ y_3=\alpha,\ g=1/\alpha+\sigma\delta(1+3\alpha)$
   and $l=\alpha^2$. Ordering even indices before odd indices splits
   $X$ into two off-diagonal blocks
   $$
   \begin{pmatrix}
   \pm\delta z&g\mp\delta z&1\\
   g\pm\delta z&1&\alpha\\
   1&\alpha&\alpha^2
   \end{pmatrix}.
   $$
   In each, one entry $g\pm\delta z$ equals $1/\alpha$. Its
   determinant is zero, so its rank is at most two.
2. For each such $\omega$ use weight $1/4$ with
   $y_2=1,\ m=\omega,\ u=\bar\omega$. The two parity blocks are
   now diagonal with respect to the parity splitting. The even block
   interchanges two coordinates and kills the third. The odd block has
   a scalar $1$ and a rank-one block with diagonals $\bar\omega,\omega$
   and off-diagonals $1$.
3. Subtract the preceding twelve weighted outer products from $V$.
   The fourth-root averages and the sign sum kill all off-diagonal
   entries. The weights at $y_1,y_2,y_3$ are exhausted, those at
   $g,l,m,u$ decrease by $1/9+82\delta^2,81,1,1$ respectively.
   The eleven remaining diagonal weights give the corresponding
   coordinate vectors. Their matrices have rank at most four by
   inspection.

The full equality, including all imaginary parts, is checked by
[verify.py](verify.py). In particular the Schmidt number of $R$ is
exactly four, independent of any conjecture about PPT upper bounds.

## 5. Exact check of PPT and the transposed Schmidt number

For $W^\Gamma$, the 36 leading minors are strictly positive. They can
be reconstructed by multiplying the successive positive pivots in
[factors.json](factors.json), each first scaled by $4500000$.
The verifier independently constructs $W^\Gamma$ by transposing the
second factor in the CSV, computes the integer minors by fraction-free
elimination, then checks each against these products. Partial
transposes on either side agree here because $W$ is real symmetric.

The following second certificate proves the stronger property
$\operatorname{SN}(W^\Gamma)\le2$. In
[pt-ensemble.json](pt-ensemble.json) each term consists of a positive
rational weight $w_s$ and a rational length-36 vector $v_s$. Upon
reshaping, each vector has matrix rank at most two, verified by exact
elimination. Form the residual
$$
        L=W^\Gamma-\sum_{s=1}^{642}w_s v_s v_s^{\mathsf T}.
$$
The file also supplies 36 positive integers $d_i$. In every row
$$
            L_{ii}d_i>\sum_{j\ne i}|L_{ij}|d_j .
$$
To see why this suffices, put $D=\operatorname{diag}(d_i)$ and
$A=DLD$. For every $i<j$ with $A_{ij}\ne0$ subtract the positive
rank-one term
$|A_{ij}|(e_i+\operatorname{sgn}(A_{ij})e_j)
(e_i+\operatorname{sgn}(A_{ij})e_j)^{\mathsf T}$.
The remainder is strictly positive diagonal. Undoing $D$ preserves
the two-coordinate support of each column, hence the matrix rank
is at most two in the original product basis. This also proves
positive definiteness of $W^\Gamma$ independently of the minors.
It cannot be separable, since partial transposition preserves
separability and $\operatorname{SN}(W)=4$. This proves the claimed pair.

The search for these last terms used floating-point optimization.
The proof uses only the frozen rational data and strict finite checks.
Neither the computer search nor any conjecture is used to exclude
complex decompositions of Schmidt rank three.

## 6. Comparison

* [Singh, §§III–IV, Eqs. (8)–(25)](https://arxiv.org/pdf/2612.20617#page=3)
  supplies the Hankel seed, weights on $y$, choice of $z$ and the
  inner symmetric-block argument. Here the outer layer uses the
  **lower-right** symmetric completion of four rows. The inner rank
  test uses their **first** four columns. The simple three-moment
  calculation above replaces the original polynomial witness in
  the independent verification.
* [Krebs and Gachechiladze](https://arxiv.org/pdf/2509.07086#page=3)
  give examples with Schmidt numbers four and five on seven and nine
  levels, respectively.
* [Johnston and Lovitz, Corollary 2](https://arxiv.org/pdf/2609.11849#page=2)
  give $d-\lfloor\sqrt{2d-1}\rfloor$. It is 3 at $d=6$, 5 at $d=8$,
  6 at $d=10$ and 8 at $d=12$. Thus six, rather than eight, gives
  the improvement over that formula. The result here is a lower bound
  on the six-level maximum. Priority is not asserted.
