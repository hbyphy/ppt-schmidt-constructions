# Exactly what survives a one-sided local deletion

This note uses [the quartic notation](PROOF.md) for O (original), D
(dyadic), M (minimum under strict partial transpose). It concerns the
five coordinates $b_*=(a,b,c,d,e)$, called the band. They need not
be individually recoverable from a projected ket. We even allow a test
access to these coordinates on a lift.

For a matrix $L$ of rank five from $\mathbb C^6$ to $\mathbb C^5$
let
$$
 \mathcal B_L=\{ b_*\in\mathbb C^5:
    \text{there is a completion in the indicated range with }
    \operatorname{rank} LX\le3\}.
$$
Use ordinary complex topology for closure. We also allow a column
deletion $XL^{\mathsf T}$, by transposing all matrices. The scalar $x$
changes sign under transposition and the rest of the structure is unchanged.

## Theorem

* For O and D, $\overline{\mathcal B_L}=\mathbb C^5$ for every $L$.
* For M, write the kernel line as $\mathbb Cw$ with $w=(p,s,t)$ in
  three groups of two. Set
  $$
  P=e(ac-b^2)-8(c^3-2bcd+ad^2),\qquad
  Q=a(ce-d^2)-8(b^2e-2bcd+c^3).
  $$
  If $s=0,\ t\in\mathbb C^\times e_1$ the closure is $\{aP=0\}$.
  If $t=0,\ s\in\mathbb C^\times e_0$ the closure is $\{aQ=0\}$.
  Here $e_0,e_1$ are the coordinate vectors of $\mathbb C^2$.
  In every other case it is $\mathbb C^5$.
* **For all three examples and all deletions**, the actual five-coordinate
  covariance is an interior point of
  $\operatorname{cone}\{b_*b_*^*: b_*\in\mathcal B_L\}$ in the real space
  of Hermitian five-square matrices. In particular no Hermitian quadratic
  test depending only on this band, nonnegative on all permitted
  rank-three lifts, can have negative expectation on the given covariance.
  Further local compression preserves this obstruction.
* **For any PPT operator supported on one of the three ranges**, its
  band covariance is in the closure of the indicated cone. The quadratic
  obstruction holds even if all its covariance entries are changed
  subject only to that support and PPT.

This does not decide the Schmidt number of an individual cropped state.
The other entries of its covariance can constrain which completions occur
jointly. The assertion is an obstruction to proofs using only the band.

## 1. The two rank-fourteen supports

Work on the dense open set where $B,C$ are invertible and $x\ne0$.
Choose a nonzero $(q,r)$ with
$Bq+Cr=0$ and $q^{\mathsf T}s+r^{\mathsf T}t=0$. The first equation
leaves two dimensions and the second costs at most one. Both $q,r$ are
nonzero. Put
$$
 D=CB^{-1}C+\nu\nu^{\mathsf T},\qquad
 \nu\ne0,\quad \nu^{\mathsf T} r=0.
$$
The symmetric four-square block $H$ with blocks $B,C,C,D$ has rank
three and kernel $\mathbb C(q,r)$ by a Schur complement. Choose
$A$ with prescribed skew and $A^{\mathsf T}q=-Br$. This is possible
because the map from symmetric two-square matrices $S$ to $Sq$ is onto.
Then $Z=(A;B)$ and $(s,t)$ have all columns in the range of $H$. Here
a semicolon inside matrix notation denotes vertical stacking.
Write $Z=HJ$. Take a nonzero $u$ spanning
$p-J^{\mathsf T}(s,t)$ if this vector is nonzero, otherwise arbitrary.
Choose $v$ with $u_0v_1-u_1v_0=x$ and set
$T=J^{\mathsf T}HJ+uv^{\mathsf T}$. Indeed,
$$
 X=\begin{pmatrix}I&J^{\mathsf T}\\0&I\end{pmatrix}
   \begin{pmatrix}uv^{\mathsf T}&0\\0&H\end{pmatrix}
   \begin{pmatrix}I&0\\J&I\end{pmatrix}
$$
has rank four and contains $w$ in its column space. Thus $LX$ has
rank three. This proves density. All orthogonality in the construction
uses the bilinear transpose over the complex numbers.

## 2. Necessary equations at the two exceptional types for M

Assume $a\ne0$. Then $x\ne0$ and $\operatorname{rank}X\le4$. The
bottom four rows have rank strictly below $\operatorname{rank}X$.
Otherwise they span the top two, which would force $T$ symmetric,
as in the nested rank proof. Hence the bottom rows have rank at most
three. If the full rank is four then $w$ lies in the column space.
When the bottom rows have rank three, their column space therefore
contains $(s,t)$.

In either exceptional type deleting the indicated nonzero bottom
coordinate leaves three rows of rank at most two, even if the bottom
rank was already at most two. In the first case the principal submatrix
on $2,3,4$ has determinant $P/8$. In the second case the submatrix on
rows $3,4,5$ and columns $1,2,3$ has determinant $Q/8$. This proves
the two necessary equations, including their factor $a$ when $x=0$.

## 3. Schur construction for M when $(s,t)\ne0$

Suppose $a\ne0$ and $B,C$ are invertible. Write
$$
 R=B^{-1}C,\quad U=BC^{-1}B,\quad
 j_0=e/8-(CB^{-1}C)_{00}=\frac P{8\det B},\qquad
 h=a/8-U_{11}=\frac Q{8\det C}.
$$
Eliminate the middle block $B$. The residual matrix and residual
kernel-line vector are
$$
 \begin{pmatrix}T-A^{\mathsf T}B^{-1}A & B-A^{\mathsf T} R\\
      B-R^{\mathsf T} A & D-CB^{-1}C\end{pmatrix},
 \qquad (p-A^{\mathsf T}B^{-1}s,\ \beta),\quad
 \beta=t-R^{\mathsf T}s .
$$
Define $\gamma=R^{-\mathsf T}\beta=BC^{-1}t-s$. Use
$$
 A=U-\gamma k^{\mathsf T},\qquad
 D=CB^{-1}C+\zeta\beta\beta^{\mathsf T}
$$
with $k=(k_0,k_1)$ and $\zeta\ne0$. The required three entries obey
$$
 \zeta\beta_0^2=j_0,\qquad \gamma_1 k_1=-h,\qquad
 \gamma_1 k_0=\gamma_0 k_1-y .
$$
Then $B-A^{\mathsf T}R=k\beta^{\mathsf T}$. Define
$$
 u=p-A^{\mathsf T}B^{-1}s-k/\zeta,\qquad
 T=A^{\mathsf T}B^{-1}A+kk^{\mathsf T}/\zeta+uv^{\mathsf T}.
$$
If $\beta\ne0$ and $u_1\ne0$, solve first for $v_1$ using
$T_{11}=A_{00}/8$ and then for $v_0$ using $T_{01}-T_{10}=x$.
The residual is the sum of
$\zeta(k/\zeta,\beta)(k/\zeta,\beta)^{\mathsf T}$ and a top
rank-one term $uv^{\mathsf T}$. Its two column factors are independent,
as are its two row factors since $x\ne0$. The residual vector is the
sum of the two column factors with the first taken as $(k/\zeta,\beta)$.
Consequently $\operatorname{rank}X=4$ and $w$ lies in its range.

We check the required generic nonvanishings. Both $P$ and $Q$ are
irreducible and nonproportional. For $P$ use linearity in $e$ with
coprime coefficients, since $ac-b^2$ is irreducible and does not
divide $c^3-2bcd+ad^2$. Reversing the band gives $Q$. The reduced
numerators before any cancellation are
$$
 (\det B)\beta_0=(ac-b^2)t_0-(c^2-bd)s_0-(ad-bc)s_1,
$$
$$
 (\det C)\gamma_1=(be-cd)t_0+(c^2-bd)t_1-(ce-d^2)s_1 .
$$

* Outside the two exceptional types neither quadratic is identically
  zero. Solve the three scalar equations by division. The expression
  $u_1=p_1-(A^{\mathsf T}B^{-1}s)_1-k_1\beta_0^2/j_0$ cannot vanish
  identically. Indeed its last term has a pole at the irreducible
  divisor $P=0$, whereas the other terms are regular at its generic
  point. All numerator factors there are nonzero by irreducibility,
  degree and $P\nmid Q$.
* In the first exceptional type $\beta_0=0$. On $P=0$ we have
  $j_0=0$ and $\gamma_1,h\ne0$ generically. Solve for $k$ and choose
  the free nonzero $\zeta$ to make $u_1\ne0$.
* In the second type $\gamma_1=0$. On $Q=0$ we have $h=0$. Use
  $k_1=y/\gamma_0$, any $k_0$ and $\zeta=j_0/\beta_0^2$. Generically
  $u_1\ne0$ there. Indeed at the band $(8,0,1,0,1)$ both $Q$ and
  $j_0$ vanish, $B,C$ are invertible, and $\gamma_0,k_1,\beta_0$
  are nonzero. Evaluating $j_0u_1$ after cancellation gives
  $-k_1\beta_0^2\ne0$ at this point. Hence $u_1$ cannot vanish
  identically on $Q=0$.

These generic conditions give dense subsets of each indicated complex
irreducible variety. No claim of bounded choices of the free entries is
needed for closure in band coordinates.

## 4. Top-only deletions and the hyperplane $a=0$

For $s=t=0$, $p\ne0$ and generic band, freely choose a nonzero
$\beta$ and use $\gamma=R^{-\mathsf T}\beta$ so that
$\beta_0\gamma_1\ne0$. In Section 3 the residual vector is now $(p,0)$.
Use $u=p$ in the final rank-one term. This works whenever $p_1\ne0$.

For $p_1=0$ we require the rank-one top term to have lower-right
entry zero. The same condition will allow the top term to vanish
completely on $a=0$. Use a scalar $z$ and set
$$
 A=U+\binom zh ((z+y)/h,\ 1),\quad
 \beta=R^{\mathsf T}(z/h,\ 1)^{\mathsf T},\quad
 k=-(z+y,h)^{\mathsf T},\quad
 \zeta=j_0/\beta_0^2 .
$$
Here $\binom zh$ denotes the column with entries $z,h$. This gives
$B-A^{\mathsf T}R=k\beta^{\mathsf T}$. The condition is
$$
 \alpha(z)= A_{00}/8-(A^{\mathsf T}B^{-1}A)_{11}
                          -h^2\beta_0^2/j_0=0 .
$$
This is a polynomial of degree at most two in $z$. Generically it is
nonconstant and its roots avoid $\beta_0=0$. For the unrestricted band,
at $(1,0,1,0,1)$ one has $\alpha=(49-8z)/448$ and
$\beta_0=-8z/7$. For the hyperplane $a=0$, at $(0,1,1,0,2)$
one has $\alpha=7(4z^2-48z-51)/240$ and $\beta_0=(2z+3)/3$.
These checks show that the nonconstant and root-avoidance conditions
are nonempty open conditions in each case. Take a complex root.
For $p_1=0$ and $a\ne0$ take the top term $x e_0 e_1^{\mathsf T}$.
For $a=0$ set the entire top term to zero, obtaining rank three
before any deletion. This proves the stated closures.

## 5. A three-by-three explanation, independent of the covariance

The two exceptional cubic equations are determinants of actual
three-by-three submatrices. In the first case use the submatrix on
rows and columns $2,3,4$. In the second case use rows $3,4,5$ and
columns $1,2,3$. Both are linear functions of the band alone and
contain all five coordinates. Thus each such mapping, denoted $J$,
is injective. Under transposition use the transposed choices.

If $V$ is the band covariance of any PPT state on this support,
$JVJ^*$ is PPT by local compression. The three-by-three theorem of
[Yang, Leung and Tang, p. 9](https://arxiv.org/pdf/1603.03534#page=9)
gives a decomposition into matrices of rank at most two. Each lies in
the image of $J$ by positivity. Apply a left inverse to obtain a
decomposition of $V$ into bands on the indicated cubic. Each lies
in the closure proved above. This proves the general claim even if the
three-by-three submatrix uses a row altered by the deletion, since
we take this submatrix of the original PPT state. In the dense cases
the conclusion follows immediately for every positive covariance.

## 6. Interior of the band covariance cone

The O and D claims follow from density and positive definiteness of
the band covariances. For M divide out the common factor 512. Use band
vectors
$$
      (64,\ 0,\ c,\ 0,\ \sigma/8),\qquad c^2=\sigma,\quad \sigma=\pm1,
$$
with probabilities $73/128,55/128$ for $\sigma=1,-1$ and equal
probability on the two square roots. They lie on both $P=0$ and $Q=0$.
Their $a,c$ variances are $4096,1$ and the $a,e$ cross moment is
$9/8$. Complete the covariance with the individual $b,d,e$ axes at
positive weights $1,64,8^8-1/64$. These too are in both closures.

Suppose a Hermitian quadratic form is nonnegative on the allowed bands
and has zero pairing with this covariance. It vanishes at every atom
above by continuity. On the hyperplane $a=0$ it is positive semidefinite.
Its $b,d,e$ diagonal entries vanish. Its $a$ diagonal is nonnegative
since the $a$ axis belongs to both cubic hypersurfaces. Average the
two $c$ signs at fixed $\sigma$ and add the two resulting equations for
the two signs of $\sigma$. This forces all three remaining diagonal
entries at $a,c,e$ to vanish. The entire restriction at $a=0$ now
vanishes by positivity. Only cross terms with $a$ remain. The $a,b$
plane lies on both cubics. The family $b=d=0,\ c^2=ae/8$ also lies on
both. Varying the phases of $b$ and of $e$ and both signs of $c$
annihilates respectively the $a,b$, $a,e$ and $a,c$ cross terms.
Finally take $a=c=1,b=0$ and arbitrary $d$, with
$e=8+8d^2$ for $P$ or $e=8+d^2$ for $Q$. This kills the $a,d$ term.

Thus the only dual element vanishing on the covariance is zero. The
strict dual characterization of the interior of the closed cone applies.
A convex set and its closure have the same relative interior in finite
dimensions. The full-dimensional interior therefore belongs to the actual
cone. This completes the proof.

## 7. Independent obstruction to projecting a particular quartic

Here is another way of testing the loss. On each of O, D and M the
quartic $xy(ae-c^2)$ cannot be a constant-coefficient linear combination
of the fourth minors after any one local deletion. This is immediate
from the closures above, since it does not vanish on any of the indicated
band sets. For the two exceptional sets one can take $(8,0,1,0,1)$.

A separate coefficient check uses the ambient family of symmetric
six-square matrices with only the entry $(0,1)$ incremented by $x$.
On it, and on each of the three supports, the span of the 225 fourth
minors has complex dimension exactly 170. The rational elimination
in [crosscheck.py](crosscheck.py) verifies these ranks, so restriction
is injective on that span. Let $F$ be the signed combination in the first
row of [the table](PROOF.md) on the ambient family. By Cauchy–Binet
a projected formula would give the same identity on this ambient family.
Invariance under adding $tww^{\mathsf T}$ would then be necessary.
The derivative map of $F$ from symmetric directions into cubics has
rank 15 by coefficient comparison. Its kernel is exactly the two
symmetric corner blocks on indices $0,1$ and $4,5$. Hence $w$ would
have to lie wholly in the first or the last block. In the first case
adding $wv^{\mathsf T}$ with $v$ in the first block changes $x$
freely while leaving all other relevant variables fixed, impossible
since $F$ is $x$ times a nonzero cubic independent of the first block.

For $w=(0,0,w')$ in the last block set the middle block equal to $I_2$
and the top block to $uv^{\mathsf T}$ with $x=u_0v_1-u_1v_0\ne0$.
Let the top-to-last block be $u(w')^{\mathsf T}$ with its transpose in
the opposite corner and the remaining blocks zero. The projection kills
the last block of rows, whose columns all lie on $\mathbb Cw'$ there.
The projected rank is three. Yet expansion gives
$F=-x(u_0w'_1+u_1w'_0)$, which can be made nonzero.
Transposition gives the column case since $F$ is skew under transposition.
