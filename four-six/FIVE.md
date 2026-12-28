# A real, partial-transpose-invariant five-by-five state

**Theorem.** There exists a real PPT state on
$\mathbb C^5\otimes\mathbb C^5$ of rank nine, invariant under
partial transpose, all of whose nonzero range vectors have complex
Schmidt rank at least three. Its Schmidt number is exactly three.
In particular both ranges achieve the maximum possible dimension
nine with this avoidance property.

This is a deformation argument with two small modular rank tests.
It does not require the analytic correction used on four by six.
It also gives an example on five by five in the symmetry class
excluded on four by six by [the parity obstruction](FLAT.md).

## 1. Equations

Take nine real $5\times5$ matrices $Z_i$, indexed from zero.
For the positive operator $R=\sum_i|\operatorname{vec}Z_i\rangle
\langle\operatorname{vec}Z_i|$ invariance under Bob transpose is
exactly the 100 equations
$$
            F(Z)=\sum_i\bigwedge^2 Z_i=0 .
$$
Here an entry of $\bigwedge^2 Z_i$ is a signed two-row, two-column
minor with the row pair and column pair in increasing order.
Start at $Z_i=z_i=a_i b_i^{\mathsf T}$ for generic real products
and write $D=DF(z)$. We will select a real tangent $H\in\ker D$ and
an exact real curve
$$
              Z_i(t)=z_i+tH_i+O(t^2),\qquad F(Z(t))=0.
$$
Throughout, the tests for low rank after complex linear combination
use ordinary bilinear coefficient matrices, with no conjugation
of their entries.

For an index set $S$ of size at most three, let $\pi_S$ be the
projection to the tensor product of the two quotients by the spans
of $a_i$ and $b_i$ for $i\in S$. Equivalently transform the specified
products to distinct first coordinate diagonal units and retain
the bottom right square block. Put
$W_S=\operatorname{span}_{\mathbb C}\{\pi_S z_i:i\notin S\}$.

## 2. Three elementary generic facts

* Any nonzero complex combination of the $z_i$ with rank at most two
  uses at most two products. Similarly a nonzero vector of coefficients
  on the remaining eight projected products after a singleton
  projection has image of rank at most one only when at most one
  coefficient is nonzero.
* For a singleton or pair $S$ the remaining $9-|S|$ projected
  products are linearly independent. For a triple they span the
  four-dimensional quotient.
* The products $z_i$ themselves are independent.

Here is the genericity argument for the first fact. For $d=5$ use
nine generic products and rank cutoff two. For $d=4$ use eight
generic products and cutoff one. For any fixed coefficient support
of size $h\le d$ independence of both lists of factors gives rank
$h$. For $h>d$, the first-factor matrix on those columns has
full row rank. For fixed nonzero coefficients on the support
the map from the second factors to the resulting $d\times d$ matrix
is surjective. Thus the low-rank condition has complex codimension
nine, while the coefficients up to scale have dimension $h-1\le8$.
The closure of the exceptional parameters is proper by the incidence
dimension bound. In the projected case first fix the removed product
and use surjectivity of the two quotient maps. The other facts follow
by specializing independent projected products to different coordinate
matrix units. These arguments concern finite intersections of nonempty
Zariski open conditions. They hold for generic real data since real
points are Zariski dense.

## 3. Two finite Jacobian tests and the tangent

We need two more generic facts.

1. After deleting all 25 variation coordinates of any one $Z_i$,
   the remaining derivative still has rank 100.
2. For a pair $S=\{i,j\}$ the following map is onto.
$$
 H\longmapsto\left(DH,\ \pi_S H_i,\ \pi_S H_j\right).
$$

By relabelling it suffices to exhibit one specialization for index
zero and pair $\{0,1\}$. The data and elimination in [five.py](five.py)
give ranks $100,118$ for integer matrices of sizes $100\times200$,
$118\times225$. The selected maximal minors have residues $14,66$
modulo 101. A second test modulo 1009 gives $224,77$ for its own
pivot selections. [five.log](five.log) lists the columns. The first
two products are coordinate units, so no quotient denominator is
needed there. Full rank is open in this quotient chart. Thus both
facts hold for generic data together with Section 2.

The first fact gives smoothness and allows the component $H_i$ of a
tangent to be arbitrary. For each singleton the variety of matrices
of rank at most one in dimension four has dimension seven. Since
$\dim W_{\{i\}}=8$ and $7+8<16$, a generic tangent satisfies
$$
  \pi_{\{i\}} H_i\notin
  \overline{W_{\{i\}}+\{V:\operatorname{rank}V\le1\}}^{\,\rm Zar}.
                                                        \tag{1}
$$
The second fact says that modulo $W_{\{i,j\}}$ the two projected
tangent matrices can be prescribed freely. In the nine-dimensional
quotient block this gives the basis condition
$$
 \{\pi_S H_i,\pi_S H_j\}\cup\{\pi_S z_k:k\notin S\}
                  \text{ is a basis for each pair } S.  \tag{2}
$$
Take one real tangent satisfying all these open conditions. The
real implicit function theorem gives the required curve, for instance
by correcting $z+tH$ in a fixed complement to $\ker D$.

## 4. Exclusion of every complex rank-two direction

Suppose along a sequence of positive $t$ tending to zero that
$\sum c_k Z_k(t)$ has rank at most two for some nonzero complex
coefficient vector. Permuting and rescaling after passing to a
subsequence, write $c_i=1$ and $c_j=u$ a second largest component
in modulus. Assume the coefficients converge.

If $|u|=O(t)$, eliminate the first coordinate unit corresponding to
$z_i$ by the Schur complement. After division by $t$ the remaining
block tends along a subsequence to
$\pi_{\{i\}}H_i+\sum_{k\ne i}\lim(c_k/t)\,\pi_{\{i\}} z_k$.
It has rank at most one, contrary to (1).

Otherwise pass to a subsequence with $t/|u|\to0$. In this case
$c_k=o(|u|)$ for $k\notin\{i,j\}$. If $u$ has a nonzero limit this
follows from the original combination at $t=0$ and the first generic
fact. If $u\to0$, eliminate $z_i$ as above and divide by $u$. The
cross term is $O(|u|^2)$ before division. The limiting projected
combination has rank at most one and its $j$ coefficient equals
one, so the projected version of the first fact proves the assertion.

Use coordinates for $S=\{i,j\}$. Write
$\epsilon=\max(t,\max_{k\notin S}|c_k|)=o(|u|)$. The matrix is a
perturbation of $\operatorname{diag}(1,u,0,0,0)$ by $O(\epsilon)$.
The leading two-square block is invertible with inverse norm
$O(1/|u|)$. The bottom Schur complement must vanish and its cross
term is $O(\epsilon^2/|u|)=o(\epsilon)$. Thus
$$
 t\pi_S H_i+tu\pi_S H_j+\sum_{k\notin S}c_k\pi_S z_k=o(\epsilon).
$$
The norm of the left side is at least a fixed positive multiple of
$\epsilon$ by (2). This is a contradiction. This step controls
directions converging to a singleton at an intermediate rate.

## 5. Exact Schmidt number

Every triple of products admits a rank-three combination with any
prescribed nonzero coefficients on that triple at $t=0$. The other
six projected products span the bottom two-square block. Fix four
giving a basis. After using the triple as an invertible three-square
pivot, the derivative of the bottom Schur complement in those four
coefficients is invertible. The implicit function theorem thus
continues each such combination to one of rank three at small $t$.

For every triple use all coefficient vectors on it with entries
in $\{1,-1,2,-2\}$. The sum of their projectors over all triples is
a positive multiple of $I_9$, by signs and permutations. Their
projectors span the real symmetric matrices. Sign averaging with
two marked indices gives all off-diagonal pairs, and varying one
amplitude gives each diagonal by a difference. Thus the identity
has a strictly positive representation on a spanning list. After
the finite list of continuations it still does, by correcting the
weights on a fixed basis continuously. Applying the column map of
$Z_i(t)$ proves $\operatorname{SN}(R(t))\le3$. The support argument
gives equality. Independence and rank nine persist by continuity.
Divide by the trace to finish the proof.

Together with the four-by-six example and
[Singh and Arvind, Proposition 2](https://arxiv.org/pdf/2611.30097#page=5)
this gives a full dimension classification for simultaneous
minimum rank at least three in both ranges. For $m\le n$ the allowed
pairs are $m=4,n\ge6$ and $m\ge5$. The constructions attain both
Schmidt numbers three. Local isometric embeddings preserve the
claims, using the conjugate Bob embedding on the transpose.

This argument is existential. In particular it does not assert that
the nine product rows in five.py themselves solve the problem. They
certify two open conditions needed at a generic starting point.
