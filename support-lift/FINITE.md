# One step beyond avoidance of an entire determinantal variety

The rank of the density operator must not be confused with the minimum
rank in its support. Here we can **force** low-rank directions in the
range, yet rule out a low-rank positive decomposition. This gives an
additional improvement over [the support theorem](PROOF.md).

**Theorem.** Let $r=k-1\ge1$, $L=m+n-1$ and let
$2\le k\le\min(m,n)$. Suppose
$$
              (m-r)(n-r)=L-1 .
$$
Then there is a real rational rank-$L$ state $\rho$ on
$\mathbb C^m\otimes\mathbb C^n$ with $\rho^\Gamma\succ0$,
$(\operatorname{SN}(\rho),\operatorname{SN}(\rho^\Gamma))=(k,2)$,
and only finitely many projective vectors of rank below $k$ in
its range. This finite set is nonempty.

**Proof.** Identify the complex space $H$ of $m$ by $n$ Hankel
matrices with $\mathbb C^L$. Write $D(z)=(z^{i+j})_{ij}$. For
a list of matrix pairs $(A_\alpha,B_\alpha)$ of sizes $m,m$ and
$n,n$ take
$$
                 T(Y)=\sum_{\alpha=1}^k A_\alpha Y B_\alpha^{\mathsf T}.
$$
The important property is that $T(D(z))$ has rank at most $k$.
We first show that for general choices of all parameters the set
of $[Y]\in\mathbb P(H)$ with $\operatorname{rank} T(Y)\le r$
is finite and $T$ is injective on $H$.

Assume $m\ge n$ and set $a=m-r$, $b=n-r$, so $a\ge b\ge2$.
The last inequality follows from $ab=L-1$ and $r\ge1$.
For $Y$ of rank $t$, the matrix $T(Y)$ is the product of arbitrary
matrices of sizes $m$ by $kt$ and $kt$ by $n$ in independent
parameters. This follows by a rank factorization of $Y$ and
concatenating the factors after multiplication by the $A_\alpha$
and $B_\alpha$. The linear map in the parameters onto these two
factor matrices is surjective.

If the second factor has rank $v\le r$, the cost in codimension is
$(kt-v)(n-v)\ge(kt-r)b$. For $v=r+j\ge r$, set $u=kt-r$.
The exact codimension of the rank condition for fixed $v$ is
$$
              (u-j)(b-j)+aj .
$$
The first term fixes the rank of the second factor and the second
restricts the first factor on its image. If $j=b$ the value is
$ab=L-1$. If $j=0$ it is $ub\ge2t$ because $u=k(t-1)+1\ge t$.
For $1\le j\le b-1$ the value is at least
$u+(a-1)j\ge2t$. The projective dimension of the rank-$t$ Hankel
stratum is at most $\min(2t-1,L-1)$ by the tangent proof in the
polynomial multiplication lemma of [PROOF.md](PROOF.md) (using
the ambient bound when $t=n$). Thus the total incidence has
dimension at most that of the parameter space. The projective fiber
is zero-dimensional or empty for general parameters. Injectivity
is open and holds at the identity on $H$. Projective intersection
guarantees that the fiber is actually nonempty.

Take a real integer parameter point in this nonempty Zariski open
set. Interpolate linearly in the matrix factors from a list giving
the identity map at $\epsilon=0$ to this point at $\epsilon=1$.
Let $T_\epsilon$ be the resulting operator. The good properties hold
away from finitely many exceptional parameters. In
$\mathbb P(H)\times\mathbb A^1$ close the bad-direction incidence
over the good parameters. Every irreducible component of this closure
is a curve dominating the parameter line. Its fiber at zero is
therefore finite. Denote their union in $\mathbb P(H)$ by $F$.
Taking the closure from the good parameters is important. The entire
rank-deficient fiber of the original equations at zero is much larger.

Choose a rational $z_0$ with $[D(z_0)]\notin F$. Let $\sigma$ be
a rational separable Hankel seed of rank $L$ with strictly diagonally
dominant partial transpose after scaling, as in [PROOF.md](PROOF.md).
For $\delta>0$ rational take
$$
        R_{\delta,\epsilon}=
        T_\epsilon\big(P_{D(z_0)}+\delta\sigma\big)T_\epsilon^* .
$$
Here $T_\epsilon$ acts on vectorized matrices. At $\epsilon=0$
the transposed operator is positive definite and in the interior
of the Schmidt-number-two cone, since the transpose of the seed
has strictly positive scaled diagonal dominance and the other
summand is a product projector. The scaled dominance test extends
to complex Hermitian off-diagonals by choosing phases. This property
of the cone persists for small $\epsilon$ at fixed $\delta$.
The original operator always has Schmidt number at most $k$ by
the curve decomposition of the seed.

The normalized projector on $D(z_0)$ is outside the convex hull of
the normalized projectors from $F$. In fact a rank-one positive
matrix cannot be a positive mixture on other lines. Choose a
sufficiently small positive rational $\delta$ so that the normalized
$P_{D(z_0)}+\delta\sigma$ still lies outside this compact hull.
If there were rank-at-most-$r$ decompositions for a sequence of good
$\epsilon\to0$, apply the inverse on $T_\epsilon H$ and normalize
the resulting columns on $H$. Carathéodory gives a uniform finite
bound on their number. A subsequential limit would express the fixed
normalized seed mixture as a combination of normalized projectors on
$F$, by compactness. This is impossible. Thus at sufficiently small
rational good $\epsilon$ the original Schmidt number is at least $k$.
The transposed Schmidt number is then exactly two. Divide by the
trace. $\square$

**Consequence.** Together the two theorems give
$$
                  M_{\rm PPT}(d,d)\ge d-\lfloor\sqrt{2d-3}\rfloor
                  \qquad(d\ge3).
$$
The new equality case applies for $d=9,19,33,\ldots$, when $2d-2$
is a square. It gives Schmidt number six on nine levels. More
generally $M_{\rm PPT}(n,3n-6)\ge n-1$ for $n\ge3$.
At $n=3$ this is the familiar two-qutrit case. The argument is
existential at the finite-intersection threshold. The modular
certificates in this directory apply to the stronger avoidance
regime of [PROOF.md](PROOF.md), not to this extra case.

**Boundary.** When the projective intersection is positive-dimensional
its limiting set might contain the whole product curve. The step of
selecting $z_0$ then needs a different proof. It is not valid to
assume the limiting set is finite there.
