# Shortest Schmidt-bounded ensembles, including under changes of rank

Write $N=mn$, view kets as complex $m$ by $n$ matrices, and let
$\ell_k(R)$ be the least number of nonzero kets of matrix rank at most
$k$ in a sum of projectors equal to $R$. We absorb the weights into
the kets. Take the value $+\infty$ if no such decomposition exists.
Always $\ell_k(R)\ge\operatorname{rank}R$.

**Result.** The three [six-level examples](../README.md), the
[trace-101 state](../four-six/TRACE101.md) and both of the corrected
[four by six examples](../four-six/PROOF.md) satisfy
$\ell_k(R)=\operatorname{rank} R$ for $k=\operatorname{SN}(R)$.
For the last two examples we prove this for each side of the partial
transpose. All the columns can have Schmidt rank exactly $k$, and the
examples with real factors admit real columns. The property persists
for all sufficiently close **complex** positive semidefinite operators,
including operators of larger rank. Here and below a statement on both
sides applies to nearby **PPT** operators. The old sparse ensembles,
while simpler, need not have optimal length.

The general problem belongs to the study of lengths of decompositions.
For the separable case, see Chen and Đoković, [Length filtration of
the separable states, Sections III–V](https://arxiv.org/pdf/1602.05278#page=8).
Here the aim is a pointwise, locally stable equality to operator rank,
allowing entangled columns.

## 1. The right action and a neighborhood lemma

Put $c=(m-k)(n-k)$. At a matrix $y$ of rank exactly $k$, write
$N_y$ for the quotient of the ambient ket space by the tangent space
to the rank-$k$ stratum. It has complex dimension $c$. A choice of
a nonsingular $k$ by $k$ submatrix gives $c$ complex local equations
by bordering it by one row and one column. Indeed they are the
entries of the Schur complement times the pivot determinant. Their
joint differential induces an isomorphism on $N_y$.

Suppose $Y=[y_1,\ldots,y_s]$ has independent columns of rank exactly $k$.
Consider the following real-linear map from skew-Hermitian matrices,
with each complex output considered over the reals,
$$
  \mathfrak u(s)\longrightarrow\bigoplus_i N_{y_i},
  \qquad H\longmapsto ([YH]_i\bmod T_{y_i})_i .                 \tag{1}
$$
Here $[\,]_i$ denotes a column. Call this ensemble regular if (1) is
onto.

**Lemma.** If the ensemble is regular then every positive semidefinite
$R'$ sufficiently close to $YY^*$ admits a decomposition of length
$\operatorname{rank}R'$ with all columns of Schmidt rank $k$.
If $\operatorname{SN}(YY^*)=k$, then $\operatorname{SN}(R')=k$ as
well. For real $Y$ the same holds with real ensembles on real inputs.

**Proof.** For a factor $B$ close to $Y$, use the equations of the
chosen charts on $B\exp H$. Their derivative in $H$ at $(Y,0)$ is
onto. The implicit function theorem supplies a rotation keeping each
column in its rank-$k$ chart. In the real case surjectivity restricts
to the fixed spaces by averaging over conjugation.

For an integer $s\le t\le N$, write $L=t-s+1$. Replace $y_1$ by
$L$ copies of $y_1/\sqrt L$, leaving all other columns intact.
The new factor $Y_t$ has the same Gram operator $YY^*$, and the copy
normal quotients are identical. Split the first $L$ coordinate
directions orthogonally into the normalized constant direction and
its real orthogonal complement, then complexify. The old $\mathfrak u(s)$
acts on the constant direction and the remaining $s-1$ columns. It
produces all collective normal components and all the other outputs.
For each real unit difference direction $d$, the factor kills $d$.
Thus a skew-Hermitian rotation mixing $d$ with the other $s-1$
columns produces any complex linear combination of $y_2,\ldots,y_s$
in that difference component and zero elsewhere. The reverse term
vanishes. These kets span the first normal quotient after projection
by (1), since $y_1$ itself is tangent. This proves surjectivity for
$Y_t$, even though it is a deficient factor for $t>s$.

Suppose a sequence of exceptions converges to $YY^*$. Eventually
its ranks are at least $s$. Pass to a fixed rank $t$ and factor the
sequence with $t$ columns. These factors are bounded in Frobenius
norm, so a subsequence converges. Any two such factors of $YY^*$
differ by a right unitary, by the singular value decomposition,
also at a deficient factor. A fixed rotation makes the limit $Y_t$.
The preceding implicit function argument now contradicts failure
of the length bound. For the lower bound on Schmidt number, the
normalized convex hull of projectors of ranks at most $k-1$ is
compact. Its complement is relatively open. This proves the lemma.

**Threshold.** Regularity requires $s\ge 2c+1$ because the $s$
diagonal phases are in the kernel of (1). The corresponding
real dimension count uses $s(s-1)/2\ge sc$. Moreover, if $s<2c+1$,
the rank-$s$ operators of length $s$ have empty interior on that
rank stratum. Indeed the largest possible real dimension of the
unnormalized ensembles, modulo phases, is $2s(N-c)-s$, while the
rank stratum has dimension $2Ns-s^2$. The images are semialgebraic,
and strata with lower column ranks cannot increase dimension.
For real ensembles the analogous count compares $s(N-c)$ with
$sN-s(s-1)/2$. These counts alone give no sufficiency statement.
The five-level example meets the threshold exactly, $s=9$, $c=4$.

## 2. Equations used in the certificates

Let $A$ be an injective $N$ by $s$ column matrix and $V$ positive
definite real symmetric. To split $AVA^*$, solve for a square matrix
$Z$ of order $s$. Use the column kets of $AZ^{\mathsf T}$ and require
the bordered minors for each ket to vanish along with $Z^*Z=V$.
The covariance uses $Z^{\mathsf T}\overline Z=\bar V=V$.
Use only the real diagonal and the real and imaginary parts of the
strict upper triangle of the Gram residual. Let $\Phi$ denote the
whole system. Its norms use Euclidean coordinates, without doubling
off-diagonal entries.

At a real solution with real $A$, the real and imaginary derivative
blocks have the same minor gradients. Their Gram blocks are the
upper triangle of $Z^{\mathsf T}H+H^{\mathsf T}Z$ and the strict upper
triangle of $Z^{\mathsf T}H-H^{\mathsf T}Z$, respectively. If both
blocks are onto then the minor derivative is onto on the kernel of
the Gram derivative. At an invertible $Z$ that kernel consists of
$HZ$ with $H$ skew-Hermitian. Transposing gives the right action
of (1). For the complex case we use the entire real derivative
without splitting. Invertible local filters take the smooth rank-$k$
stratum to itself and preserve regularity. Conjugation preserves it too.

## 3. The three six-level states

For a package label read the exact integer data in its frm file.
With $F,T$ as given, $FTF^{\mathsf T}=c_0 W$ where $W$ is the original
CSV numerator. The multipliers $c_0$ for six-rank14, six-rank11,
six-dyadic are $2,1,25$. The package proofs give $\operatorname{rank} W=s$
and positivity, so $F$ has full column rank and $T$ is positive
definite. For conditioning we use the exact scalings
$$
 D=\operatorname{diag}(2^{p_i}),\quad L=\operatorname{diag}(2^{-g_i}),
 \qquad A=2^{-a}(L\otimes L)FD,\qquad V=D^{-1}TD^{-1}.
$$
Here $p,g,a$ are cols, local, exponent. Each pivot lists four
row and four column indices starting at zero. For the original
numerator one undoes the filter on each ket and rescales by
$2^a/\sqrt{c_0}$. To obtain the trace-one state one also divides
each ket by $\sqrt{\operatorname{Tr}W}$. No floating-point matrix is
used in these equalities.

The supplied center $Z_0$ is the integer array center divided by
$2^{\text{bits}}$. The following inequalities are verified by
[verify.py](verify.py) in integer arithmetic.
$$
 \|A\|_F<2,\quad \|Z_0\|_F<6,\quad \min|\det(\text{pivot})|>2^{-26},
 \quad \|\Phi(Z_0)\|<2^{-235}.
$$
Each real and imaginary derivative block $J$ satisfies
$JJ^{\mathsf T}\succ 2^{-202}I$. For $s=14$ their sizes are
$161$ by $196$ and $147$ by $196$. For $s=11$ they are $110$ by
$121$ and $99$ by $121$.

Take $r=2^{-130}$. On that ball each ket has norm below 14.
Hadamard's inequality for two differentiated columns of a five-row
determinant gives a common derivative Lipschitz bound for the
minor and Gram equations of
$$
 L_0=8\cdot 20\cdot 2^2\cdot14^3+2 < 2^{24}.
$$
There are at most 56 minors, whose square-root count is below 8.
Both blocks retain surjectivity since $L_0r<2^{-101}$. On the real
variables use the real part $\Phi_R$ of these equations, dropping
identically zero components. For $J_R=D\Phi_R(Z_0)$ let $K$ be its
minimum-norm right inverse. The fixed-point map
$$
 h\longmapsto -K\big(\Phi_R(Z_0+h)-J_Rh\big)
$$
takes the closed radius-$r$ ball to itself and is a contraction,
by $2^{101}(2^{-235}+2^{24}r^2)<r$ and $2^{101+24}r<1$.
The change of each pivot determinant is bounded by
$4\cdot2\cdot14^3 r<2^{-27}$. Hence there is an exact real solution
of rank precisely four in every column, regular over the complex
field. The general lemma applies. The centers specify the solutions
via the iteration and are not asserted to be solutions themselves.

All three examples have positive definite partial transpose, which
persists in a neighborhood. Their partial transposes also retain
Schmidt number two there. In the individual proofs, a positive
diagonal congruence gives strict diagonal dominance for the
transpose or for its residual after fixed Schmidt-two terms have
been removed. The original rank-fourteen case uses 642 such terms.
This inequality remains strict under small complex perturbations
with those terms unchanged.
Undoing that diagonal scaling after a decomposition into positive
two-coordinate matrices leaves at most two coordinates per ket,
even if the scaling was not local. Nonseparability follows from
the original side since separability is preserved by partial transpose.

## 4. Trace 101

Use the nine real generators in [trace101.json](../four-six/trace101.json)
for $A$, the identity for $V$, and frame divided by $2^{90}$ as
$Z_0$. Use the specified three-row and three-column pivots. The
same tests give $\|A\|_F=\sqrt{101}<11$, $\|Z_0\|_F<4$, pivot
moduli above $1/4$ and residual below $2^{-60}$. The real and
imaginary derivative sizes are $81$ by $81$ and $72$ by $81$.
Each admits a right inverse of norm below $2^8$. On the radius
$r=2^{-42}$ ball the derivative Lipschitz constant is below
$6\cdot12\cdot11^2\cdot55^2+2<2^{25}$, and the pivot changes by
at most $3\cdot11\cdot55^2r<1/8$. The contraction inequalities
now read $256(2^{-60}+2^{25}r^2)<r$ and $256\cdot2^{25}r<1$.
Thus the regularity conclusion holds. This state is initially
invariant under partial transpose. For nearby PPT states we can
apply the lemma on both sides. Its partial transpose at the
center has rank nine, so positivity of that transpose is not
being inferred for general perturbations.

## 5. Both ranges of the rank-eight examples

Use the factors of [the corrected PPT construction](../four-six/PROOF.md).
For either data file and for either of its two factors let $S_0$
be the center, $S$ its correction, $\|S-S_0\|_F\le\epsilon=2^{-35}$.
The exact operator before normalization on that side is $S^*S$.
Act by a unitary on the rows of $S$, then conjugate the rows to
obtain the kets. For a variable square matrix $U$ of size eight
use the three bordered four-row minors of each row of $US$ viewed
as a four by six array, along with $U^*U-I$. Call this
$\Psi(U,S)$, with the same Euclidean packing. Here conjugation
of the full row does not affect its rank.

The file [paired.json](paired.json) contains the row rotations $U_0$
at denominator $2^{52}$ and the pivot indices. The checker
[paired.py](paired.py) proves for all four choices
$$
 \|S_0 S_0^*-I\|_F<1/8,\quad
 \|\Psi(U_0,S_0)\|<2^{-40},\quad
 \min|\det(\text{pivot})|>1/32 .
$$
In the residual estimate the full Frobenius norm is used for the
Gram error, an upper bound for the packed one. The full real
derivative in $U$ is $112$ by $128$ and has a right inverse of norm
below $512$. For real centers the rotations are also real.

Put $r=2^{-19}$. On $\|U-U_0\|_F\le r$ and
$\|S-S_0\|_F\le\epsilon$ we have
$\|U\|_{\rm op}<17/16$ and $\|S\|_{\rm op}<9/8$. Each row ket
has norm below $5/4$. The first and second derivatives of
$(U,S)\mapsto US$ have norm at most 2. As a function of the
row kets the simultaneous minor map has derivative bounds
$\sqrt3\cdot4(5/4)^3<14$ and $\sqrt3\cdot12(5/4)^2<33$.
These are uniform for the entire list because the rows are
disjoint and the squared norms add. For the bilinear second
derivative use $\sum_i a_i^2b_i^2\le\sum_i a_i^2\sum_i b_i^2$.
Consequently $D\Psi$ is Lipschitz with constant at most
$33\cdot4+14\cdot2+2<256$, and $\|D_S\Psi\|<16$.

Freeze an arbitrary admissible $S$. Use a right inverse of the
derivative in $U$ at $(U_0,S_0)$ in the same iteration as above.
The Lipschitz factor is at most $512\cdot256(r+\epsilon)<1/2$.
The displacement of zero is bounded by
$512(2^{-40}+16\epsilon)<r/2$. Each pivot determinant changes
by at most $3(5/4)^2\cdot2(r+\epsilon)<1/64$.
The resulting solution is unitary and regular, by the derivative
bound. For real $S$ the minimum-norm inverse respects conjugation,
so the iteration stays real. The proof is uniform on the **entire**
allowed error ball for each factor, and applies to both factors
of the very same corrected PPT operator. It makes no assumption
that the rounded center is PPT. The lower bounds and exposed-ray
property are proved separately in the four-by-six construction.

## 6. Verifying the derivative inequalities

Given a real matrix $J$ of $p$ rows, prove
$JJ^{\mathsf T}\succ 2^{-2b}I$. Multiply the difference by $2^{352}$,
round each entry down to an integer symmetrically, and subtract
$pI$. This yields a lower bound in Loewner order because the
rounding error has norm at most $p$. At each stage check the
first pivot $h>0$. For the remaining column $v$ form the new
lower matrix by subtracting the entrywise floors of $vv^{\mathsf
T}/h$ from the trailing block, then subtracting its size times
the identity. This again bounds the actual Schur complement from
below. Induction from the final pivot proves strict positivity.
The checker only stores the lower triangle.

A separate implementation with ball arithmetic in
[crosscheck.py](crosscheck.py) and [paired_alt.py](paired_alt.py)
bounds $\operatorname{Tr}((JJ^{\mathsf T})^{-1})<2^{2b}$.
It differentiates determinants by a different procedure from
each integer checker. These are redundant verifications. The
standard-library integer checks and the arguments above suffice.
The finite tests do not by themselves prove an implicit function
theorem, a Schmidt number lower bound or the PPT construction.
