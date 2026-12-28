# Signed fourth minors and rational Schmidt-number witnesses

Research note. This is a second lower-bound certificate for the
[original](../six-rank14/PROOF.md), [dyadic](../six-dyadic/PROOF.md) and
[rank-eleven](../six-rank11/PROOF.md) examples, with a bound on the effect
of white noise. [CROPS.md](CROPS.md) proves a limitation on transferring
the certificates to smaller systems. All pure vectors may be complex.

## Six identities

Put $B=S(a,b,c)$ and $C=S(c,d,e)$ with $S$ symmetric in the sense
$S(a,b,c)_{00}=a,\ S(a,b,c)_{01}=S(a,b,c)_{10}=b,\ S(a,b,c)_{11}=c$.
Use the linear family
$$
 X=\begin{pmatrix} T&A^\mathsf{T}&B\\A&B&C\\B&C&D\end{pmatrix},
\qquad
 T=\begin{pmatrix}t&u+x\\u&v\end{pmatrix},\qquad
 A=\begin{pmatrix}f&g-y\\g&i\end{pmatrix},\qquad D=S(j,l,r).
$$
For sorted zero-based row and column strings of length four let
$[I,J]=\det X_{I,J}-\det X_{J,I}$. The following table gives $xy$ times
the expression in the first column. The middle column of the table is
the full signed polynomial on the right.

| Polynomial | Expansion of its product with $xy$ | Sum of squared coefficients in the 225 minors |
|---|---|---|
| $ae-c^2$ | $-[0123,0235]-[0123,1234]+[0124,0135]-[0125,0134]$ | $8$ |
| $ac-b^2$ | $[0123,0125]-[0123,0134]$ | $4$ |
| $bd-c^2$ | $-[0123,0145]/2-[0123,1234]+[0124,0135]/2-[0125,0134]/2$ | $7/2$ |
| $ce-d^2$ | $[0123,0345]-[0123,1245]$ | $4$ |
| $be-cd$ | $-[0123,1235]+[0134,0135]$ | $4$ |
| $ad-bc$ | $-[0123,0234]+[0124,0125]$ | $4$ |

These follow by determinant expansion with sixteen independent indeterminates.
For an exact check, double each row, list the 24 permutations of each
determinant with their signs, multiply out the two entries with two terms
and collect commutative monomials. Only the indicated pair remains with
coefficients $2,-2$. [verify.py](verify.py) implements this proof over
the integers. In particular $xy\ne0$ and $\operatorname{rank}X\le3$
force all six two-row minors of $[B\ C]$ to vanish. For the missing one
use $ae-bd=(ae-c^2)-(bd-c^2)$.

With $z=b+3d$ and $G=a+6c+9e$, the linear combination
$$
 z^2-cG=-(ac-b^2)+6(bd-c^2)-9(ce-d^2)
$$
gives a signed fourth-minor formula of squared coefficient norm
$4+36(7/2)+81(4)=454$ after multiplying by $xy$. The following
choices specialize the family to the three physical ranges. In row O
the free entries $u,g$ absorb a shift from the original symmetric
coordinate convention.

| Key | $x$ | $y$ | Extra relations | $h$ |
|---|---|---|---|---|
| O | $z/500$ | $-z/500$ | None | $\lvert z\rvert^2-\lvert G\rvert^2/162-81\lvert c\rvert^2/2$ |
| D | $a/5$ | $a/5$ | None | $\operatorname{Re}(a\bar e)-\lvert c\rvert^2$ |
| M | $a/8$ | $a/8$ | $v=f/8,\ i=a/8,\ j=e/8$ | $\operatorname{Re}(a\bar e)-\lvert c\rvert^2$ |

## A quantitative bound on the whole Hilbert space

For any of the ranges let $P$ be its orthogonal projector in row-major
vectorization. Write $Y$ for the reshape of $P\xi$ and
$\delta=\|(I-P)\xi\|$. Interpret $a,\ldots,e$ on $Y$ throughout.
For a unit vector $\xi$ of Schmidt rank at most three,
$$
 \|\Lambda^4Y\|_{\mathrm F}^2\le\delta^2/27 .
$$

Indeed the three smallest squared singular values of $Y$ have sum
$s\le\delta^2$ by best rank-three approximation. The squared norm on the
left is the fourth elementary symmetric polynomial in all six squared
singular values. The first three sum to at most $1-s$. Equalizing any
pair in either group can only increase this polynomial by maximizing
their product at fixed sum. Thus, after multiplying by 27, the upper bound
is
$$
 s(1-s)^3+3s^2(1-s)^2+s^3(1-s)=s-2s^3+s^4\le s.
$$

Assume $h>0$. For O, the arithmetic-geometric mean gives both
$h\le |z|^2$ and $h\le |z^2-cG|$. Cauchy–Schwarz on the minor
coefficients gives
$$
 h^2\le 250000\sqrt{454/27}\,\delta <2^{20}\delta
$$
when $\delta>0$. For D and M with $N=5$ and $8$, respectively,
$h\le|ae|$ and $h\le|ae-c^2|$. Hence
$$
 h^3\le |e|^2 |a|^2 |ae-c^2|\le
                   N^2\sqrt{8/27}\,|e|^2\delta .
$$
In particular $h>0$ requires $\delta>0$ in all cases.

Define the Hermitian form on arbitrary $\xi$ by
$$
  \langle\xi,\mathcal W\xi\rangle
   = -h(P\xi)+\eta\|\xi\|^2+\mu |e(P\xi)|^2+\lambda\|(I-P)\xi\|^2.
$$
The convention $h(P\xi)$ means the quadratic form on the band of the
reshaped projection. All coefficients are rational since all three
ranges have real rational bases.

| State | $\eta$ | $\mu$ | $\lambda$ | $\operatorname{tr}(hW)$ | $\operatorname{tr}(\lvert e\rvert^2 W)$ when needed |
|---|---|---|---|---|---|
| [O](witness-six-rank14.csv) | $2^{-37}$ | 0 | $2^{148}$ | $4500000(1043/1458)$ | — |
| [D](witness-six-dyadic.csv) | $2^{-19}$ | $1/800$ | $2^{76}$ | $1$ | $200$ |
| [M](witness-six-rank11.csv) | $2^{-114}$ | $2^{-29}$ | $2^{402}$ | $64$ | $2^{33}$ |

Here $W$ denotes each integer state numerator. The last two entries are
traces of quadratic forms against that matrix, computed on its range.
In O the inequality $\lambda\eta^3>(27/256)2^{40}$ gives
$\eta+\lambda\delta^2>h$ by the weighted arithmetic-geometric mean
with weights $3/4,1/4$. In D and M the weights $1/2,1/3,1/6$ give
$$
 (\eta+\mu|e|^2+\lambda\delta^2)^6
       \ \ge\ 432\eta^3\mu^2\lambda |e|^4\delta^2,
 \qquad 432\eta^3\mu^2\lambda>8N^4/27 .
$$
This proves strict positivity on every nonzero ket of Schmidt rank at
most three, by homogeneity. The case $h\le0$ is immediate from $\eta>0$.

The normalized expectation
$u=\eta+(\mu\operatorname{tr}(|e|^2 W)-\operatorname{tr}(hW))/\operatorname{tr}W$
is strictly negative in all three cases, including $u=-2^{-18}$ for D.
This detects Schmidt number at least four. The independent upper
ensembles in the three original files show equality. The form $-h$ has
one negative direction, and adding a positive operator cannot increase
that count. Therefore each witness has precisely one negative eigenvalue.
A negative expectation on a PPT state rules out a representation as
a sum of a positive operator and a partial transpose of a positive operator.

## Noise and verification

For $\rho_t=(1-t)W/\operatorname{tr}W+tI/36$ the witness remains
negative exactly for
$$
 0\le t< -u/(\operatorname{tr}(\mathcal W)/36-u).
$$
In particular the pairs of Schmidt numbers remain $(4,2)$ through
$t=2^{-185},2^{-94},2^{-515}$ in O, D, M respectively. Convexity
gives both upper bounds and entanglement survives transposition.
Both operators are positive definite for $0<t$ in these intervals.
These very conservative numbers are lower bounds on robustness. The
witness threshold need not equal the physical transition threshold.

Run **verify.py** with assertions enabled for the integer polynomial
and rational matrix checks. The optional flag **--emit** regenerates the
three CSV files with fractions. **crosscheck.py** reconstructs each
projector by computing a basis of the given physical numerator in SymPy
and tests the witness and fourth minors independently. The files
[verification.log](verification.log) and [crosscheck.log](crosscheck.log)
record the results.
