# PPT states with a prescribed minimum Schmidt rank of the entire range

Research preprint, 28 December 2026. All spaces are complex.

## The characterization

Let $2\le k\le\min(m,n)$ and set $L=m+n-1$, $r=k-1$, $a=m-r$,
$b=n-r$. For an integer $s$ the following are equivalent.

1. Some PPT state of rank $s$ with **positive definite partial
   transpose** has no nonzero vector of Schmidt rank below $k$ in
   its range.
2. The two dimension inequalities hold,
   $$
                     L\le s\le ab .
   $$
3. The same as (1) is achievable by a rational real density matrix
   with **exact** Schmidt numbers $(k,2)$ for the state and its
   transpose. The minimum Schmidt rank in its range is exactly $k$.

The lower rank cutoff in (2) uses the hypothesis on the partial
transpose. This is not a classification of all PPT states of Schmidt
number $k$. In particular, the six-by-six rank-eleven state in our
other note has Schmidt number four although its range contains
product vectors. That state would violate (2) if the two different
notions of Schmidt rank were conflated.

**Necessity.** A product in the kernel would, by conjugating the
second factor, give a zero on the partial transpose. The product
variety has projective dimension $m+n-2$. Projective intersection
therefore gives $s\ge L$. Matrices of rank at most $r$ have codimension
$ab$ by specifying the column space of an exact-rank matrix and the
map into it. Avoidance of this determinantal variety gives $s\le ab$.
See [Cubitt, Montanaro and Winter](https://arxiv.org/abs/0706.0705)
for the latter bound and optimal subspaces without the PPT constraint.

**Quick proof that (2) implies (1).** For a complex random variable
$z$ with uniform independent phase and
$\log|z|\sim\mathcal N(0,\log 2)$, the rank-one coefficient matrix
$(z^{i+j})_{ij}$ gives a separable average $\sigma$. Its range is
the entire Hankel space of dimension $L$. Its partial transpose is
positive definite because the monomials $z^i\bar z^j$ are independent.
Add $s-L$ positive columns to make its rank $s$. The subspaces of
dimension $s$ missing the projective rank-$r$ variety are Zariski
open and dense if $s\le ab$, by the incidence dimension count.
Move the range by an arbitrarily small unitary transformation of the
**joint** Hilbert space. Strict transpose positivity persists by
continuity. This proves (1). The elementary rotation already accounts
for the change from a strict to a weak inequality in the dimension
bound of [Johnston and Lovitz](https://arxiv.org/pdf/2609.11849#page=2).
It does not by itself control either of the two upper bounds in (3).

We next prove (3) constructively. The coefficients and strict
inequalities can be verified with integers alone.

## A polynomial multiplication lemma

There exist $a$ real integer polynomials $P_i(z)$ of degree less
than $m$ and $b$ real integer polynomials $Q_j(z)$ of degree less
than $n$ such that their $ab$ products span all polynomials of degree
less than $L$ over $\mathbb C$.

To see this, arrange their coefficients as the columns of $P,Q$.
A nonzero functional annihilating all products is represented by a
nonzero $m$ by $n$ Hankel matrix $H=(h_{i+j})$ with $P^{\mathsf T}HQ=0$.
We may assume $m\ge n$, hence $a\ge b$. The hypotheses imply $b\ge2$
since $ab\ge L$ while $k\ge2$.

For $t<n$ the projective family of rank-$t$ Hankel matrices has
dimension at most $2t-1$. Indeed at any such point the rank-at-most-$t$
tangent equations impose $x^{\mathsf T}\dot H y=0$ for all vectors
in the left and right kernels. These follow by differentiating the
minors in a chart with an invertible $t$ by $t$ submatrix. As a system
on the Hankel coordinates the rank of these linear conditions is the
dimension of the space of products of polynomials in two spaces
of dimensions $m-t,n-t$. This dimension is at least $m+n-2t-1$.
Choose echelon bases of increasing degrees, multiply the first
polynomial of the first list by the entire second list, and then
each remaining polynomial of the first list by the last of the
second list. The leading degrees strictly increase. The tangent
dimension bound now gives the asserted projective estimate. At
$t=n$ simply use the dimension $L-1$.

For fixed $H$ of rank $t$, stratify by $u=\operatorname{rank}(HQ)$.
The codimension in the affine space of pairs $(P,Q)$ is
$$
              (t-u)(b-u)+a u .
$$
Indeed $HQ$ is arbitrary in $t$ by $b$ coordinates after choosing
bases, and each of $a$ columns of $P$ must annihilate its image.
Restrict to full column rank $P,Q$, which is open and dense.
If $t<n$ this codimension is at least $2t$:

* For $u\le b-2$ this follows from $a\ge2$.
* For $u=b-1$ one needs $(a-2)(b-1)\ge t-b+1$. Here
  $t-b+1\le r$ and $(a-1)(b-1)\ge2r$ by the assumed dimension
  inequality. Also $a\ge3$.
* For $u=b$ use $t-b\le r-1$ and
  $(a-2)b=(a-1)(b-1)+a-b-1\ge2r-1$.

If $t=n$ we have $u=b$ and the codimension is $ab\ge L$.
Thus every incidence stratum has smaller dimension than the parameter
space. Some maximal minor of the product coefficient matrix is a
nonzero polynomial in the coefficients of $P,Q$. It is of degree at
most $L$ in each variable. A finite grid $\{0,\ldots,L\}$ in every
variable suffices by interpolation. Choose integer coefficients with
a nonzero minor and a prime $\pi>\max(m,n)$ not dividing it.

## A curve of rank at most $k$

Use $x,y$ to encode the matrix entries as coefficients of
$x^i y^j$. The variable $z$ parametrizes a curve of such matrices.
Write
$$
 A_0=\sum_{i=0}^{m-1}x^iz^i,\quad B_0=\sum_{j=0}^{n-1}y^jz^j,
 \quad U=\sum_{i=0}^{a-1} x^iP_i(z),\quad
 V=\sum_{j=0}^{b-1} y^jQ_j(z).
$$
For a large positive integer $h$ divisible by $\pi$ take
$$
 \begin{aligned}
 D(z)&=(hA_0+x^r U)(hB_0+V)
       +\sum_{j=1}^r(-1)^j\binom rj x^{r-j}U\, y^j V\\
     &=h^2 A_0B_0+h(A_0V+x^r UB_0)+(x-y)^r UV
       =\sum_{\ell=0}^{L-1}z^\ell D_\ell .
 \end{aligned}
$$
The first line shows that the coefficient matrix $D(z)$ has rank
at most $k$ for every complex $z$. All $x,y,z$ degrees are within
the indicated matrix and column sizes. Modulo $\pi$ the $L$ matrices
$D_\ell$ are independent, by the product spanning condition and
injectivity of multiplication by $(x-y)^r$. Extend them to $s$
independent matrices modulo $\pi$ using additional matrices of the
form $(x-y)^r x^i y^j$ with $i<a,j<b$, also of rank $k$. Denote
these additional columns $D_L,\ldots,D_{s-1}$. For instance, select
$L$ independent product rows and take coordinate vectors from their
complement, as in the code.

## Why reduction modulo a prime certifies all complex vectors

Over the algebraic closure of the residue field, every nonzero matrix
in this span is a multiple of $(x-y)^r$. The lowest nonzero homogeneous
part in total degree has at least $r+1$ terms. Indeed after putting
$y=1$ it has a zero of multiplicity at least $r$ at $x=1$. With at
most $r$ nonzero monomials the first successive derivatives give an
invertible falling-factorial Vandermonde matrix on their distinct
exponents, all strictly smaller than $\pi$. This would force every
coefficient to vanish. The corresponding first nonzero anti-diagonal
therefore gives a triangular minor of order at least $k$.

Thus the homogeneous $k$ by $k$ minors of $\sum_j w_jD_j$ have no
common nonzero solution over the algebraic closure of the residue
field. By the homogeneous Nullstellensatz their ideal contains every
monomial of sufficiently high degree. Explicitly each coordinate has
a power in the ideal, and every sufficiently large monomial is
divisible by one of these powers. Multiplication of the minors by all
monomials of the complementary degree has a coefficient matrix of
full row rank modulo $\pi$. A nonzero maximal minor remains nonzero
in characteristic zero. Hence there is no common nonzero solution
over **the complex numbers**. This proof requires no calculation of
the generally large auxiliary degree.

## The positive operator

Let $c=\lfloor(L-1)/2\rfloor$ and let $P_M=|\operatorname{vec} M\rangle
\langle\operatorname{vec}M|$ for row-major vectorization. Set
$$
 R_h=\sum_{\ell<L}4^{(\ell-c)^2}P_{D_\ell}
             +\sum_{\ell=L}^{s-1}P_{D_\ell}.
$$
For the first sum use $z$ of uniform phase and independent
$\log |z|\sim\mathcal N(-2c\log 2,\log 2)$. Then
$\mathbb E |z|^{2\ell}=4^{(\ell-c)^2-c^2}$. Thus this sum is
$4^{c^2}\mathbb E P_{D(z)}$. It lies in the Schmidt-number-$k$
cone by closedness, since each integrand does. Closedness follows
by taking the cone over the compact convex hull of the normalized
pure states of Schmidt rank at most $k$. The other terms also have
rank at most $k$. The support test proves exact Schmidt number $k$
and rank $s$.

As $h$ tends to infinity, $h^{-4}R_h$ tends to the weighted
Hankel matrix ensemble with columns $(\mathbf 1_{i+j=\ell})_{ij}$
and weights $4^{(\ell-c)^2}$. On its partial transpose scale both
sides by the diagonal $w_{ij}=2^{-(i+j-c)^2}$. All diagonal entries
become one. Off-diagonal entries may occur only between
$(i,j)$ and $(i+t,j+t)$, where they equal $4^{-t^2}$. This follows
by inserting $i+(j+t)=(i+t)+j$ into the covariance. The absolute
off-diagonal row sum is bounded by
$2\sum_{t\ge1}4^{-t^2}\le2/3<1$. Hence the scaled transpose of
$R_h$ is strictly diagonally dominant for all sufficiently large
multiples of $\pi$. The test is rational, giving a terminating search.

Strict diagonal dominance here implies positive definiteness and a
decomposition into projectors on at most two coordinate positions.
For each off-diagonal entry remove the matching two-position rank-one
matrix with both diagonal entries equal to its absolute value. A
positive diagonal remains. Undoing the scaling preserves the coordinate
supports. Therefore $\operatorname{SN}(R_h^\Gamma)\le2$. It cannot
be separable because $R_h$ is entangled. Dividing by the trace
proves (3) and the characterization.

## Consequences and boundaries

* In square dimension $d$ take $k=d-\lfloor\sqrt{2d-2}\rfloor$,
  whenever $k\ge2$. The resulting lower bound on the maximum improves
  the formula in [Johnston and Lovitz, Corollary 2](https://arxiv.org/pdf/2609.11849#page=2)
  by one whenever $2d-1$ is a perfect square. The first such dimensions
  are $5,13,25,41$. The value three at five is already known from other
  work. At thirteen the new state has rank $25$ and pair $(9,2)$.
* The rectangular specialization for Schmidt number $n-1$ has
  $m\ge3n-5$ for $n\ge3$. The corresponding threshold in
  [Johnston and Lovitz, Corollary 3](https://arxiv.org/pdf/2609.11849#page=2)
  is $3n-4$. These are sufficient conditions for a high Schmidt
  **number**. Only the stronger support property with definite
  transpose is classified here.
* The maximal difference between the Schmidt numbers of a square PPT
  state and its transpose, divided by $d$, tends to one. The lower
  bound is $k-2$ and the upper bound is $d-2$. Both operators can be
  made positive definite by adding a small rational multiple of the
  identity. The exact pair persists by convexity and closedness,
  although the minimum rank in the support becomes one.
* At $4$ by $6$, $k=3$, one has $L=9>8=ab$. The rank-eight
  question of [Singh and Arvind, §IV](https://arxiv.org/pdf/2611.30097#page=5)
  thus concerns singular partial transpose. This theorem does not
  answer it.
* For the dual picture take the orthogonal support projector $\Pi$.
  The form $I-\Pi-\epsilon I$ is strictly $(k-1)$-block-positive
  for sufficiently small $\epsilon>0$ by compactness and has negative
  expectation on this PPT state. It is indecomposable and has exactly
  $s$ negative eigenvalues. Setting $s=ab$ attains the largest
  possible negative index of a $(k-1)$-block-positive form.

The argument for (1) uses the positive-definite-transpose seed of the
Johnston–Lovitz method, moving its whole range. The construction for
(3) also uses the anti-diagonal minimum-rank method of Cubitt,
Montanaro and Winter. The rank-preserving polynomial deformation and
the simultaneous exact pair are the proposed refinements. Publication
priority has not been established.
