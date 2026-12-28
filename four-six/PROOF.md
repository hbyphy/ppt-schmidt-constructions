# A PPT state on four by six with two ranges of minimum Schmidt rank three

Research proof, 28 December 2026. The answer to the rank-eight
existence question in [Singh and Arvind, Section IV](https://arxiv.org/pdf/2611.30097#page=5)
is affirmative, subject to the reproducible finite checks below.
All ranks of vectors are over the complex field.

## Statement

There exists a state on $\mathbb C^4\otimes\mathbb C^6$ of ranks
$(8,8)$ under partial transpose such that **both** ranges contain
only vectors of Schmidt rank at least three, apart from zero. Both
Schmidt numbers are exactly three. Each range has the largest possible
dimension for this property, by intersection with the projective
rank-at-most-two variety of codimension $(4-2)(6-2)=8$.
The state is specified by a convergent iteration starting from
dyadic data, not by treating a rounded singular matrix as positive.

We use Bob transpose $\Gamma$, row-major index $6i+j$, and
$M^\dagger$ for the complex adjoint. Norms on matrices in the
variables are Frobenius norms. Bounds on linear maps are Euclidean
operator norms. The matrix of a ket is its array of coefficients.
For a product $u\otimes v$ its partial conjugate is $u\otimes\bar v$
with this choice of factors. The rank-one projector is unnormalized.

## 1. Certificate specification

[example.json](example.json) gives dyadic complex arrays $X_0,Y_0$
of size $8\times24$ and 56 pairs $a_i,b_i$ of dimensions 4 and 6.
Read every integer pair $[p,q]$ as $(p+iq)/2^{52}$. Let
$$
 p_i=a_i\otimes\bar b_i,\quad P_i=p_i p_i^\dagger,\quad
 G_{ij}=\operatorname{Tr}(P_iP_j).
$$
Keep the $P_i$ fixed. The real coordinates of a Hermitian matrix are
its diagonal, real strict upper triangle and imaginary strict upper
triangle, in that order. Packing these coordinates never increases
the norm. Define
$$
 F(X,Y,t)=\operatorname{pack}\left(
 (X^\dagger X)^\Gamma-Y^\dagger Y-\sum_{i=1}^{56}t_iP_i
 \right),\qquad t\in\mathbb R^{56}.
$$
The center is $w_0=(X_0,Y_0,0)$ and $J=DF(w_0)$.

Here is the entire finite input to the existence proof. It is checked
by [verify.py](verify.py). All inequalities are strict.

1. For $Z_0=X_0,Y_0$ we have $7<\|Z_0\|_F^2<9$ and
   $\|Z_0 Z_0^\dagger-I\|_F<1/8$. The Frobenius norm of the Gram
   mismatch at the center is below $2^{-45}$.
2. $\tfrac12<\|a_i\|,\|b_i\|<9/8$. The product residuals
   $\|X_0(a_i\otimes b_i)\|,\|Y_0p_i\|$ are below $2^{-39}$.
3. Each of $X_0^\dagger,Y_0^\dagger,G,J^{\mathsf T}$ has a left
   inverse of norm below 256. Here $J$ is $576\times824$ and real.
4. For each of the 112 triples $(Z_0,a,b)=(X_0,a_i,b_i)$ or
   $(Y_0,a_i,\bar b_i)$, hold a largest component of each factor
   fixed, breaking ties by first index. On the remaining $3+5$
   complex coordinates the map
   $D(u,v)=Z_0(u\otimes b+a\otimes v)$ has inverse norm below 256.
5. The two $2880\times792$ coefficient matrices $A(X_0),A(Y_0)$
   defined in Section 4 have left inverses of norm below 256.
6. For the uniqueness assertion only, the two matrices of size
   $193\times64$ in Section 7 have left inverses of norm below 256.

To see what is certified, for each tall matrix $A$ in this list the
program rounds its components to denominator $2^{26}$, giving $T$.
The error is below $2^{-14}$ since
$\sqrt{2\cdot2880\cdot792}<2^{12}$. It proposes a multiplier $B$
of denominator $2^{18}$ and verifies
$$
 \|T\|_F<512,\qquad \|B\|_F<128,\qquad \|BT-I\|_F<1/16
$$
by integer arithmetic. Thus $\|BA-I\|<1/16+128\cdot2^{-14}<1/2$
and $(BA)^{-1}B$ is the required left inverse. The floating-point
proposal need not be trusted. Products prior to rounding use Python
integers. For each real dot product of the integer numerators the
sum of absolute terms is below $512\cdot128\cdot2^{44}=2^{60}$ by
Cauchy-Schwarz. Two such sums and $2^{44}$ fit in signed 64 bits.
Sums of squares are computed with unbounded integers.

## 2. An exact nearby solution of the augmented equations

Put $r=2^{-35}$, and take a right inverse $K$ of $J$ with
$\|K\|<256$, for instance the least-norm inverse. Write
$F(w_0+h)=F(w_0)+Jh+Q(h)$. The quadratic remainder satisfies
$\|Q(h)\|\le\|h\|^2$ and is $2r$-Lipschitz on the closed radius-$r$
ball, by the Frobenius product bound and the partial transpose
isometry. The iteration
$$
 h_0=0,\qquad h_{j+1}=-K(F(w_0)+Q(h_j))
$$
maps the ball into itself since $256(2^{-45}+r^2)<r$, and
$512r<1$. Its limit gives $F(X,Y,t)=0$ at distance at most $r$
from the center. Both factors have full row rank by item 3.
A right inverse on the **augmented** system alone would be
insufficient. We now show that the artificial coefficients vanish.

## 3. Removal of all auxiliary coefficients

Set $\delta=2^{-23}$. In each chart of item 4 the corrected factor
$Z=X$ or $Y$ has a product zero at $(a+u,b+v)$ with
$\|(u,v)\|\le\delta$. Indeed the constant term has norm at most
$2^{-39}+2r$, the derivative differs from $D$ by at most $3r$,
and the remaining term $Z(u\otimes v)$ has norm at most $4\delta^2$
and Lipschitz constant at most $8\delta$. Moving everything except
$D(u,v)$ to the right and multiplying by $D^{-1}$ gives a contraction
because
$$
 256(2^{-39}+2r+3r\delta+4\delta^2)<\delta,\qquad
 256(3r+8\delta)<1.
$$
The latter also proves invertibility of the derivative at the new root.
The fixed coordinates remain nonzero, so these are transverse
projective product zeros.

Write $q_i^X$ for the partial conjugate of the corrected $X$ zero,
and $q_i^Y$ for the corrected $Y$ zero itself. Both are within
$3\delta$ of $p_i$ by the product rule. Their norms and $\|p_i\|$
are below 2, so their projectors differ from $P_i$ by at most
$12\delta$ in Frobenius norm. In fact $\|P_i\|_F\le(9/8)^4<2$.
Define $T=\sum_jt_jP_j$. Testing the exact equality from Section 2
on the two products gives opposite signs,
$$
 (q_i^X)^\dagger T q_i^X=-\|Y q_i^X\|^2\le0,\qquad
 (q_i^Y)^\dagger T q_i^Y=\|X (q_i^Y)^{\rm pc}\|^2\ge0.
$$
Here pc is partial conjugation. It follows that
$|(Gt)_i|\le12\delta\|T\|_F\le24\delta\sqrt{56}\|t\|$.
Since $256\cdot24\cdot56\delta<1$, item 3 gives $t=0$ exactly.

For either corrected list the cross matrix with entries
$\operatorname{Tr}(q_iq_i^\dagger P_j)$ differs from $G$ by
at most $24\cdot56\delta$ in operator norm. Hence it is invertible.
In particular all 56 product lines in each list are distinct.
We have obtained $R=X^\dagger X$, $R^\Gamma=Y^\dagger Y$ of ranks
eight. The desired state is $R/\operatorname{Tr}R$.

## 4. No rank-two vector in either range

Form the $4\times6$ matrix
$$
 U_Z(s)_{ij}=\sum_{\nu=1}^8 s_\nu Z_{\nu,6i+j}.
$$
Let $v_d(s)$ contain each ordinary degree-$d$ monomial once. The
matrix $A(Z)$ has rows the coefficients of the 80 three-row,
three-column minors of $U_Z(s)$ multiplied by each of 36 quadratic
monomials, in the basis $v_5$ of length 792. Thus
$$
 A(Z)v_5(s)=v_2(s)\otimes\operatorname{minors}_3(U_Z(s))
$$
in the corresponding order. Each entry is a sum of at most 36
signed triple products. From $Z_0$ to $Z$ each factor changes
by at most $r$ and has modulus at most four. Hence
$$
 \|A(Z)-A(Z_0)\|_F
 \le \sqrt{2880\cdot792}\,36\cdot3\cdot16\,r < 2^{22}r.
$$
As $256\cdot2^{22}r<1$, the matrix remains injective. A common
zero of the minors must have all degree-five monomials zero,
forcing $s=0$. The conjugate of the row span is the range of
$Z^\dagger Z$. Conjugation preserves complex rank, proving the
support claim for both states. Every ket in every positive
decomposition lies in the range, so both Schmidt numbers are at least
three.

## 5. Exterior powers give the matching upper bound

More generally, let $M:A\otimes B\to E$ be onto, with dimensions
$m,n,e=m+n-2$, and let $M^\dagger M$ be PPT. Suppose the kernel
contains $\binom{e}{m-1}$ distinct transverse product lines $a_i\otimes b_i$.
Transversality means the differential on the two projective factors
is invertible. Then the Schmidt number is at most $\min(m-1,n-1)$.

Indeed set $L_i=M(A\otimes b_i)$ and $H_i=M(a_i\otimes B)$.
They have dimensions $m-1,n-1$ by transversality. They are orthogonal
since $a_i\otimes\bar b_i$ is killed by the positive partial transpose.
Taking its matrix elements gives
$\langle M(c\otimes b_i),M(a_i\otimes d)\rangle=0$ for every $c,d$.
Thus $H_i=L_i^\perp$. Distinct product lines have distinct first
factors and distinct second factors projectively, again by the
injectivity on tangent directions. For $i\ne j$ the nonzero vector
$M(a_j\otimes b_i)$ belongs to $L_i\cap L_j^\perp$. The determinant
of the overlap of orthonormal bases for $L_i,L_j$ vanishes. Their
unit volume vectors therefore form an orthonormal basis of
$\bigwedge^{m-1}E$ by counting.

If $z$ is a unit vector in $E$, the squared norm of contraction of
each volume vector by $z$ equals $\|\Pi_{L_i}z\|^2$. Summing in
the exterior basis, or counting standard wedges containing $z$, gives
$$
 \sum_i\Pi_{L_i}=\binom{e-1}{m-2}I_E.
$$
Expanding each projector in any orthonormal basis of $L_i$ and
applying $M^\dagger$ gives kets orthogonal to $a_i\otimes B$,
all of rank at most $m-1$. The same argument with the factors
interchanged gives the other bound. Here $e=8$ and the prefactor
is 21. For each of $X,Y$ this yields a 168-term ensemble of
Schmidt rank three. In particular the least rank in each range
is exactly three.

## 6. An explicit rational witness without computing the limit

Use either center factor and put
$$
 \Pi_0=Z_0^\dagger(Z_0 Z_0^\dagger)^{-1}Z_0,\qquad
 W=(1-2^{-25})I-\Pi_0 .
$$
All entries are Gaussian rational. If $\|s\|=1$, then
$\|v_5(s)\|\ge1/\sqrt{120}$ by the multinomial theorem and
$\|v_2(s)\|\le1$. Item 5 implies
$\|\bigwedge^3 U_{Z_0}(s)\|_F\ge1/(256\sqrt{120})$.
Since $\|Z_0\|_{\rm op}<9/8$ by item 1, on normalizing this ket
the bound is at least $1/((9/8)^3\cdot256\sqrt{120})>2^{-12}$.
For a normalized coefficient
matrix with decreasing singular values $\sigma_j$, the square of
the exterior norm is the sum of the triple products of $\sigma_j^2$,
bounded above by $\sum_{j\ge3}\sigma_j^2$ since each triple has a
largest index at least three and the preceding pair sum is at most one.
The best squared overlap with a unit rank-at-most-two vector is thus
at most $1-2^{-24}$. Exchanging the two suprema, $\|\Pi_0 v\|^2$
obeys the same bound for each such unit $v$.
Hence $W$ is strictly 2-block positive. The eight negative eigenvalues
reach the maximum possible number by projective intersection.

On the other hand
$\operatorname{Tr}((I-\Pi_0)Z^\dagger Z)\le r^2$ and
$\|Z\|_F\ge1/256-r>1/512$. Thus the normalized expectation of $W$
on the corresponding exact PPT state is at most
$2^{18}r^2-2^{-25}<0$. This gives two indecomposable witnesses.

There is an explicit full-rank rational companion with the same two
Schmidt numbers. Put $\tau=2^{-27}$ and
$R_{\rm rat}=X_0^\dagger X_0+\tau I$, before normalization.
The partial transpose differs from $Y_0^\dagger Y_0+\tau I$ by
Frobenius norm below $2^{-45}$, hence is positive definite.
On either side the corresponding witness expectation before
normalization is at most
$16\tau+\sqrt{24}\,2^{-45}-7\cdot 2^{-25}<0$.
Also $\|X_0^\dagger X_0-X^\dagger X\|_F\le(6+r)r<2^{-32}$,
so $R_{\rm rat}-R$ is separable. To see this, expand the difference
from $\tau I$ in tensor products of Frobenius-orthonormal Hermitian
bases. Each local basis element has operator norm at most one.
The coefficients have absolute sum below $24\cdot 2^{-32}<\tau$.
Each $I\pm A\otimes B$ for such a basis pair is diagonal and
nonnegative in a product eigenbasis. This proves separability and
both upper bounds by addition. The rank-eight assertion does not
use this perturbation.

## 7. Both supports are unique among PPT states

For $Z=X,Y$ use the first eight corrected roots $(u_i,v_i)$ and put
$B_i=Z(I_4\otimes v_i)$ and $C_i=Z(u_i\otimes I_6)$.
Consider the complex-linear map on eight-square matrices
$$
 H\mapsto\left(\operatorname{Tr}H,\ (B_i^\dagger H C_i)_{i=1}^8\right).
$$
Item 6 applies to this map at the centers $Z_0,a_i,b_i$ or
$Z_0,a_i,\bar b_i$. Each of $B_i,C_i$ has norm below 8 and
changes in operator norm by less than $5\delta$. Hence the map
changes by at most $\sqrt8\cdot80\delta$ in operator norm with
Frobenius inputs and outputs. This is below $1/256$.
Consequently the corrected map is injective.

Any PPT operator supported in $\operatorname{ran}Z^\dagger$ can
be written $Z^\dagger H Z$. Its kernel contains all the chosen
product zeros. The PPT orthogonality rule in Section 5 implies
$B_i^\dagger H C_i=0$, and the same holds for $I$. Subtracting
$(\operatorname{Tr}H)I/8$ from $H$ gives zero by injectivity.
Thus each of the two states is the unique normalized PPT operator
supported in its range. The corresponding PPT ray is exposed by
the projection onto its kernel.

## 8. Local dimension

The derivative of the augmented system remains onto at the
constructed zero since it changes by at most $2r$. Its zero set
therefore forms a smooth real manifold of dimension $824-576=248$
in a neighborhood. The strict chart and cross-matrix estimates
continue to hold on an open neighborhood, and force $t=0$ at
every zero there. The Gram factorization has exactly the two
unitary gauges of dimension $2\cdot 8^2$ because both factors have
full row rank. It has smooth local sections on a fixed rank stratum,
obtained from an invertible principal block by Cholesky
factorization. Normalizing removes one more real dimension.
The result is a local family of dimension 119 with all the strict
properties above. This statement concerns the rank-$(8,8)$ locus,
not an open set of all states.

## 9. An independent real input

The alternative [real.json](real.json) passes exactly the same
finite tests with both checkers using the option --real. Additionally,
the Gram centers are real, and simultaneous conjugation permutes the
product pairs with eight fixed indices and 24 two-cycles. Act on
$(X,Y,t)$ by conjugating the first two entries and permuting the
auxiliary coefficients by this involution. The packed target acts
by negating imaginary coordinates. These actions are orthogonal,
and the augmented map intertwines them. So does its derivative at
the invariant center. Its minimum-norm right inverse intertwines the
actions by uniqueness. The correction starting at zero remains fixed,
and the limiting factors are real. The exclusions concern complex
Schmidt rank, including for this second state.

At the real corrected solution the derivative remains surjective
between fixed spaces, by averaging any preimage with its transform.
The restricted domain has dimension $2\cdot8\cdot24+8+24=416$, with
target dimension $24\cdot25/2=300$. The two-sign and local section
arguments persist. Factoring out two orthogonal groups and normalizing
leaves $416-300-2\cdot28-1=59$ dimensions among real states.
This real construction does not impose partial-transpose invariance.

## Scope

The separate [symmetric-relation obstruction](FLAT.md) explains why
one common ansatz cannot work. The conclusion concerns a stronger
requirement than the Schmidt number alone. It gives no upper bound
on the Schmidt number of arbitrary four-by-six PPT states. These
proofs were developed with AI assistance and require independent review.
