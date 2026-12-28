# A minimum-rank six-level PPT state with Schmidt numbers $(4,2)$

Research preprint for independent review, 28 December 2026.

**Claim.** There is a rational bipartite state $\rho$ on
$\mathbb C^6\otimes\mathbb C^6$ with
$$
     (\operatorname{rank}\rho,\operatorname{rank}\rho^\Gamma)=(11,36),
 \qquad
     (\operatorname{SN}(\rho),\operatorname{SN}(\rho^\Gamma))=(4,2).
$$
Here $\Gamma$ is partial transpose on Bob and decompositions may use
arbitrary **complex** vectors. The original rank is minimal among all
states on this space with positive definite partial transpose. It is
not claimed minimal without the condition on the transpose.
In particular $M_{\rm PPT}(6,6)\ge4$.

## 1. The matrix

In row-major order set $P_X=|\operatorname{vec}X\rangle
\langle\operatorname{vec}X|$. Use the eleven coordinates
$y=(t,u,f,g,a,b,c,d,e,l,r)^{\mathsf T}$. Put $N=8$ and
$$
 X(y)=\begin{pmatrix}
  t&u+a/N&f&g&a&b\\
  u&f/N&g-a/N&a/N&b&c\\
  f&g-a/N&a&b&c&d\\
  g&a/N&b&c&d&e\\
  a&b&c&d&e/N&l\\
  b&c&d&e&l&r
 \end{pmatrix},\qquad Fy=\operatorname{vec}X(y).
$$
Define $p=(18,12,8,4,2,0,0,1,4,7,18)$ and the covariance
$$
 V=\operatorname{diag}(N^{2p_j})+\tfrac98(E_{ae}+E_{ea}).
$$
The indices $a,e$ refer to the indicated coordinates, with positions
4 and 8 in zero-based counting. The only nontrivial two-by-two block
is positive definite. Let
$$
        R=FVF^*,\quad W=512 R,\quad
        \rho=W/332306998951064671799396109042095616 .
$$
The integer in the denominator equals $\operatorname{tr}W$. The entries
$t,u,f,g,a,b,c,d,e,l,r$ can all be read off directly from $X$.
Thus $R$ is positive of rank eleven. The integer numerator in this
folder is primitive and has 228 nonzero entries.

## 2. A universal complex obstruction to rank three

Write $X=\left(\begin{smallmatrix}T&Z^{\mathsf T}\\Z&H\end{smallmatrix}\right)$
in block sizes two and four. The block $H$ is symmetric. Suppose
$\operatorname{rank} X\le3$ and $a\ne0$. If the last four rows have rank
three, then $[T\ Z^{\mathsf T}]=L[Z\ H]$ and
$T=LHL^{\mathsf T}$ is symmetric. This contradicts
$T_{01}-T_{10}=a/N$. Thus the last four rows have rank at most two.

Restrict those four rows to the first four columns. This gives
$$
 \begin{pmatrix} A&B\\ B&C\end{pmatrix},\qquad
 A=\begin{pmatrix}f&g-a/N\\g&a/N\end{pmatrix},\quad
 [B\ C]=\begin{pmatrix}a&b&c&d\\b&c&d&e\end{pmatrix}
$$
with $B,C$ symmetric. If $[B\ C]$ has rank two, the same argument
forces $A$ symmetric. Hence the band has rank at most one. Adding two
of its minors gives $(ae-bd)+(bd-c^2)=0$. Consequently every matrix of
rank at most three in this support satisfies
$$
             q(y)=|c|^2-\operatorname{Re}(a\bar e)\ge0 .
$$
This is automatic for $a=0$ and follows from $ae=c^2$ otherwise.

Every pure column in a positive decomposition of $R$ lies in its
range, by applying the decomposition to each vector in its kernel.
Applying a left inverse of $F$ to the decomposition gives
$\sum_j y_j y_j^*=V$, with probabilities absorbed into the columns.
But $\sum_j q(y_j)=1-9/8=-1/8$. This contradiction proves the lower
bound four. No finite sampling is involved.

## 3. Strict PPT and exact Schmidt number two after transposition

Take $w_{ij}=8^{-H_{ij}}$ where
$$
 H=\begin{pmatrix}
 18&12&8&4&2&0\\
 12&7&4&1&0&0\\
 8&4&2&0&0&1\\
 4&1&0&0&1&4\\
 2&0&0&1&3&7\\
 0&0&1&4&7&18
 \end{pmatrix}.
$$
Let $S=\operatorname{diag}(w)R^\Gamma\operatorname{diag}(w)$.
By substitution, the minimum diagonal entry is $1$ and the largest
absolute off-diagonal row sum is $8709/16384<2/3$. The check
takes just 36 rows. Equivalently, let $x_{ij}$ denote the row of $F$
representing the entry $X_{ij}$. The row sum at $(i,j)$ is
$$
   w_{ij}\sum_{(k,l)\ne(i,j)}w_{kl}|x_{il} V x_{kj}^*|.
$$
The log contains all row sums as integers with a common denominator.

For each nonzero entry $b=S_{ij}$ above the diagonal in vector
indices, subtract the projector of $e_i+\operatorname{sgn}(b)e_j$
with weight $|b|$. Strict diagonal dominance leaves a strictly
positive diagonal matrix. Scaling back preserves the support of each
column on at most two basis positions. Each such column reshapes to
a matrix of rank at most two. This proves $R^\Gamma\succ0$ and
$\operatorname{SN}(R^\Gamma)\le2$. Separability of the transpose would
imply separability of the original state. Hence the transposed
Schmidt number is exactly two.

Minimality of eleven follows from the Segre dimension bound. A state
of rank at most ten has a projective kernel of dimension at least 25
in $\mathbb P^{35}$. This meets the product variety of dimension 10.
A kernel product gives a product with zero quadratic value on the
partial transpose after conjugating its Bob factor, excluding positive
definiteness.

## 4. A matching 39-term decomposition

A column with weight $w$ contributes $wyy^*$ to $V$ and $wP_{X(y)}$
to $R$. Unspecified coordinates vanish. Use $A=64$, $\lambda=17/24$.
The following is an explicit algebraic ensemble. All cancellations in
its covariance are rational.

**First 24 terms.** Choose a pair $(j,h)$ from
$$
       (1,16),\quad(4,-81),\quad(16,69),\quad(64,-4)
$$
with probability $|h|/170$. Conditional on it, take
$\chi=\operatorname{sgn}(h),\mathrm i,-\mathrm i$ with probabilities
$1/2,1/4,1/4$. Put
$$
 a=A,\qquad e=\lambda j\chi/A,\qquad
 c^2=ae/N,\qquad f=A^2/c,\quad t=A^3/c^2,\quad r=e^2/c .
$$
Give the two square roots equal probabilities. After deleting row and
column 1, the remaining matrix splits by parity into blocks on
$\{0,2,4\}$ and $\{3,5\}$. The first is
$(f,a,c)^{\mathsf T}(f,a,c)/a$ and the second is
$(c,e)^{\mathsf T}(c,e)/c$. Each has rank one. Restoring one row
and one column adds at most two to the rank.

The sign of $c$ kills even-odd cross terms between $(t,a,e)$ and
$(f,c,r)$. For each $j$, $\mathbb E(\chi^2\mid j)=0$.
For the four pairs above,
$$
   \sum h/j=0,\quad \sum h=0,\quad \sum hj=540,\quad
   \sum hj^2=0,\quad \sum |h|j=1700 .
$$
These identities kill $t\bar a,f\bar c,c\bar r$. The conditional
second phase moment kills $t\bar e,f\bar r$. The required cross
moment is $\mathbb E(a\bar e)=\lambda\,540/340=9/8$.
The variances exhausted at $a,c$ are $A^2,85/96$, respectively.

**Next eight terms.** For each fourth root of unity $\omega$ use
the two entries of this table, with the weight shown per column.

| Weight | Nonzero assignments |
|---|---|
| $1/4$ | $b=1,\ d=8\omega,\ g=1/d,\ l=d^2$ |
| $11/384$ | $c=1,\ f=8\bar\omega,\ r=\omega$ |

In the first row, parity splits the matrix into two off-diagonal
blocks in which the last row is $d$ times the middle row.
In the second row the even and odd blocks each have rank two.
The phase average kills all cross terms. These terms finish the
variances at $b,c,d$.

**Last seven terms.** The strictly positive remaining diagonal
entries at $t,u,f,g,e,l,r$ are in [residual.tsv](residual.tsv).
Use those weights on the coordinate vectors. Their ranks in that
order are $1,2,3,4,3,2,1$. This proves equality at Schmidt number four.

## 5. Verification and scope

The standard-library verifier checks all order-five minors of the
displayed columns, both signs of the square roots via a two-dimensional
algebra, and the full covariance. The separate SymPy script starts from
the CSV files. It uses exact Schur elimination on both physical matrices,
solves for a different positive scaling, tests the support equations on
the column space and reconstructs the ensemble in the physical space.

The inner completion is based on the idea in
[Singh, Eqs. (8)–(25)](https://arxiv.org/pdf/2612.20617#page=3).
The coupled outer completion, weights and ensemble here differ.
[Johnston and Lovitz, Corollary 2](https://arxiv.org/pdf/2609.11849#page=2)
give the lower bound three at dimension six. Their discussion on page
three also explains the minimum rank for a positive definite transpose.
[Krebs and Gachechiladze](https://arxiv.org/pdf/2509.07086#page=3)
give a seven-level example at Schmidt number four. These comparisons
do not establish priority. They also do not decide the maximum at six.
