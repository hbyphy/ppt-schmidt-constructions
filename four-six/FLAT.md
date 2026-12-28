# A rank-two obstruction on four by six from a symmetric relation

Research proof, 28 December 2026. All ranks of kets are **complex**.
This is a support statement in the sense of
[Singh and Arvind, Sections IV and VI](https://arxiv.org/pdf/2611.30097#page=5).
It does not determine the Schmidt number of an operator from the
least rank of a vector in its range.

## Statement

Let $A,B,E$ have dimensions $4,6,8$ over $\mathbb C$.
Write $M_i:B\to E$ for four matrices, $M_a=\sum a_i M_i$.
The space of coefficient matrices
$$
 \mathcal S=\big\{(w^{\mathsf T}M_i)_{i=1}^4:w\in E\big\}
$$
is assumed eight-dimensional. Suppose

* $M_a$ has column rank six away from at most finitely many points
  $[a]\in\mathbb P(A)$,
* there is a nondegenerate complex symmetric bilinear form $G$ on $E$
  satisfying $M_i^{\mathsf T}G M_j=M_j^{\mathsf T}G M_i$ for all $i,j$.

Then $\mathcal S$ contains a nonzero matrix of rank at most two.
In particular a real rank-eight PPT matrix invariant under partial
transpose cannot have a range avoiding Schmidt ranks one and two.
The same conclusion holds for any PPT operator of rank eight whose
range admits the nondegenerate symmetric relation, including after
invertible local changes of coordinates.

The symmetric relation is stronger than the bare positivity of a
partial transpose. The proof uses it only to obtain a parity rule.

## The finite exceptional set for PPT states

Take an arbitrary positive rank-eight operator $R=M^\dagger M$
with $M:A\otimes B\to E$ surjective, $M(a\otimes b)=M_a b$.
Then $\mathcal S$ is the conjugate of its range. Suppose it has
no nonzero matrix of rank at most two. For every two independent
$a,c$ the sum $M_a B+M_c B$ is $E$, since a nonzero covector
killing it would give a matrix with two independent left null vectors.
The Bob marginal is invertible. Otherwise the range lies in four
by at most five, where a subspace avoiding rank at most two has
dimension at most $(4-2)(5-2)=6$ by projective intersection.

For a PPT operator the zero rule is
$$
 M_a b=0\quad\Longrightarrow\quad M_a B\perp M_A b
           =\{M_c b:c\in A\}.
$$
It follows from the positive partial transpose on Bob applied to
$a\otimes\bar b$. If also $M_c b=0$ with $a,c$ independent,
then $M_A b\perp E$, impossible for a nonzero $b$.
To see that each exceptional $[a]$ is isolated, take a hypothetical
sequence of distinct exceptional points represented as
$a+\epsilon_j c_j$, where $c_j$ are unit vectors perpendicular to $a$
and $\epsilon_j>0$ tends to zero. Take unit vectors $b_j$ killed by
the corresponding matrices. Pass to limits $c,b$.
Then $M_a b=0$ and $M_{c_j} b_j\in M_a B$ for all $j$, whence
$M_c b\in M_a B$ and $M_c b\perp M_a B$. Thus $M_c b=0$,
the contradiction just obtained. Compactness gives finiteness.

For a real positive $R$ invariant under partial transpose choose $M$
real. Its block equalities are exactly the symmetric relation with
$G=I$. More generally a nondegenerate $G$ can be set to $I$ by an
invertible change in $E$ over $\mathbb C$. This change preserves
the matrix space and the rank-drop locus. The PPT argument above
precedes this change.

## Exterior algebra and the parity rule

Fix $G=I$ and a volume form on $A^*$. Give
$V=\bigwedge^2 A^*\otimes E$ the nondegenerate symmetric bilinear
form obtained from wedge product and the dot product in $E$.
It has dimension 48. Define
$$
 L=\operatorname{span}\{\alpha\wedge M(b):
       \alpha\in A^*,\ b\in B\},\qquad
 M(b)=\sum e^i\otimes M_i b.
$$
The symmetric relation makes $L$ totally isotropic, because
$M(b)\wedge M(c)$ contracted in $E$ vanishes for all $b,c$.
Choose any maximal isotropic extension $\widehat L$ of $L$,
of dimension 24. For every line $\ell=\mathbb C a$,
$$
       T_a=\bigwedge^2\ell^\perp\otimes E
$$
is maximal isotropic as well. Here $\ell^\perp\subset A^*$ denotes
the algebraic annihilator, not a Hermitian complement.
The parity of $\dim(\widehat L\cap T_a)$ is constant on the
connected projective space. For a direct proof, at a reference
point choose split bases $e_i,f_i$, paired by the form,
with $T=\langle e_1,\ldots,e_{24}\rangle$ and
$\widehat L=\langle e_1,\ldots,e_r,f_{r+1},\ldots,f_{24}\rangle$.
Such bases follow by pairing the two quotients by the common
intersection perfectly and completing a hyperbolic basis there.
Nearby maximal isotropic spaces are graphs of skew matrices over $T$.
Their intersections with $\widehat L$ have dimension the nullity
of the leading $r$-square skew block, of parity $r$.
This proves the claim locally and hence globally.

Choose a projective plane $P\subset\mathbb P(A)$ avoiding the finite
exceptional set. On $P$ let $\ell=\mathcal O(-1)$ and $Q=A/\ell$.
There is a rank-two bundle
$$
   0\longrightarrow N\longrightarrow E\otimes\mathcal O
       \xrightarrow{M_a^{\mathsf T}} B^*\otimes\mathcal O(1)
       \longrightarrow0 .
$$
Consider the square bundle map of rank six
$$
  W:N\otimes Q\longrightarrow B^*\otimes\mathcal O,\qquad
  w\otimes[u]\longmapsto M_u^{\mathsf T}w.
$$
It is well-defined by the definition of $N$. There is a canonical
identification
$$
 L^\perp\cap T_a = \ker W_a\otimes\det Q_a^* .
$$
Indeed orthogonality to every $\alpha\wedge M(b)$ says that
wedging with $M(b)$ and contracting the $E$ coordinates gives the
zero three-form for all $b$. In coordinates starting with $a$,
the coefficients containing the first covector say that each
$E$ coefficient belongs to $N_a$. The remaining coefficient is
precisely $W_a$, using $\bigwedge^2 Q^*=Q\otimes\det Q^*$.

If $\mathcal S$ avoids rank at most two, $\ker W_a$ has no nonzero
simple tensor, since that would give a covector killing both $M_a$
and $M_u$ for independent $a,u$. A product-free subspace of
$2\otimes3$ has dimension at most two. Thus
$\widehat L\cap T_a\subseteq L^\perp\cap T_a$ has dimension at
most two throughout $P$.

## The odd case

In odd parity $\widehat L\cap T_a$ has dimension exactly one
throughout $P$. Removing the determinant twist gives an actual
line subbundle $\lambda\subset N\otimes Q$ consisting of matrices
of rank two off the origin. Consequently
$$
               \lambda\otimes N^*\hookrightarrow Q
$$
is a bundle injection. Write $h=c_1(\mathcal O(1))$ and
$c_1(\lambda)=l h$ for an integer $l$. We have
$c(N)=1-6h+21h^2$ and $c(Q)=1+h+h^2$.
The quotient line has first class $(-5-2l)h$. The second Chern
class identity would require
$$
  1=21+6l+l^2+(6+2l)(-5-2l),
      \qquad 3l^2+16l+10=0 ,
$$
impossible since the discriminant 136 is not a square.

If $L$ were not maximal it could be extended to maximal isotropics
of both parities. To see this, complete $L$ to the span of the $e_i$
in a hyperbolic basis and exchange the last $e_i$ and $f_i$ outside
$L$. These two extensions meet in codimension one. Their intersections
with any fixed maximal isotropic have dimensions differing by one.
Indeed for the common 23-plane $J$, the image of
$T\cap J^\perp$ in $J^\perp/J$ is an isotropic line by dimension,
so it coincides with exactly one of the two extension lines.
The odd case would apply to one extension. We conclude that $L$
is already maximal and $L^\perp=L$.

## The even case

Now $\ker W_a$ has dimension zero or two. The determinant is a
section of
$$
  (\det(N\otimes Q))^* \simeq \mathcal O(16),
 \qquad c_1(N\otimes Q)=3(-6h)+2h=-16h .
$$
Whenever the kernel is two-dimensional on an entire smooth base,
the kernel bundle $J\subset N\otimes Q$ has no nonzero simple
tensor. This forces $c_1(Q)$ to be divisible by three there.
Here is an intrinsic proof. The pencil obtained by contraction by
$\xi\in N^*$ gives a map $J\to Q$ of rank two at every nonzero
$\xi$. Its wedge square gives a bundle map
$$
          \operatorname{Sym}^2 N^*\otimes\det J
                      \longrightarrow\bigwedge^2 Q .
$$
It is fiberwise invertible. Otherwise the image two-planes of the
pencil have a common nonzero vector $v$ in the three-space $Q$.
Writing the pencil as $C+zD$, the unique solution to
$(C+zD)u(z)=v$ is entire by local two-row inversion and tends to
zero at infinity since $D$ has full column rank. This contradicts
Liouville's theorem. Taking determinants gives
$2c_1(Q)=3(c_1(N^*)+c_1(J))$.

If the determinant vanished identically, restriction to a projective
line in $P$ would give $3\mid1$. Otherwise it defines a plane
curve of degree 16. On the normalization of each irreducible
component the rank is constantly four and the same argument
gives divisibility by three of the component degree. The degrees
counted with multiplicity add to 16, also impossible.

This proves the statement. The argument uses no genericity of
$M$ or of the determinant curve. It is an obstruction to an entire
range avoiding rank two, not to a particular Schmidt-number-three
decomposition.
