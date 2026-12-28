# Why the five-by-six example has Schmidt number four

[Manuscript, §7](skew/output/pdf/schmidt-number-six.pdf#page=11) · [Proof source](skew/wronskian.tex) · [Rational checker](wronskian/verify.py) · [Certificate](wronskian/certificates/wronskian-5-6.json)

A bipartite ket on five by six levels can be written as a $5\times 6$ matrix. Its Schmidt rank is the matrix rank. A mixed state has Schmidt number at most three if it is a positive sum of projectors onto matrices of rank at most three.

**The key distinction.** The range of the example contains product vectors. Nevertheless, a decomposition using only ranks one, two and three is impossible. A quadratic form has nonnegative cost on every such vector in the range, yet the state's total cost is negative.

## 1. Two changed entries

Use zero-based indices and put $N=2^{20}$, $y\in\mathbb C^{10}$ and $t=(27y_0+4y_2)/N$. Start with the Hankel matrix $X_{ij}=y_{i+j}$, then change exactly two entries:

$$
X_{2,5}=y_7+2t,\qquad X_{3,4}=y_7+t.
$$

Write $Fy=\operatorname{vec}X(y)$ in row-major order. Every $y_j$ still occurs unchanged somewhere, so $F$ is injective. In particular, choosing only $y_9$ nonzero gives a product vector.

Take the positive definite rational covariance $V$ of §7.2, computed by `cov(10, 2**20)`. Set $R=FVF^*$ and normalize by its trace at the end. In any decomposition of $R$ into projectors, each ket lies in the range of $F$. Applying a left inverse gives

$$
R=\sum_a (Fy_a)(Fy_a)^* \quad\Longrightarrow\quad V=\sum_a y_a y_a^*.
$$

The sum of costs $y_a^* Qy_a$ is therefore fixed for any chosen Hermitian $Q$.

## 2. The rank test

Suppose $t\ne0$ and $\operatorname{rank}X\le3$. Then **the first two rows of $X$ are dependent**. Here is the short argument.

Reverse both row and column orders to get $Y$. Identify coefficient vectors with polynomials. Its bilinear pairing, with ordinary transpose, is

$$
B(f,g)=f^{\mathsf T}Yg=\ell(fg)+t[x^2]\bigl(xf'(x)g(x)\bigr),
\qquad \ell(x^j)=y_{9-j}.
$$

The left kernel has dimension at least two. If the original first two rows were independent, a kernel polynomial supported only in degrees three and four would vanish. Thus projection onto degrees zero through two is injective on the kernel. Elimination gives two kernel polynomials $f,g$ with lowest degrees $\alpha<\beta\le2$.

Set $u=2-\alpha-\beta$. Both $x^uf$ and $x^ug$ are polynomials of degree at most five, even if $u<0$. They are valid right arguments. The Hankel terms cancel and the other terms give

$$
0=B(f,x^ug)-B(g,x^uf)=t(\alpha-\beta)f_\alpha g_\beta\ne0.
$$

This contradiction proves the rank test.

## 3. A cost that every low-rank column must pay

On coordinates zero through four take the following matrix, extended by zeros:

$$
Q=\begin{pmatrix}
0&0&-72&0&27\\
0&144&0&-24&0\\
-72&0&-6&0&4\\
0&-24&0&8&0\\
27&0&4&0&0
\end{pmatrix}.
$$

For $t=0$, the even-coordinate part of $y^*Qy$ is $46|y_2|^2/3$ and the odd-coordinate block is positive definite. Otherwise the rank test forces the first five coordinates to be proportional to $(1,w,w^2,w^3,w^4)$ or supported on the last coordinate. In the latter case the cost is zero. On the power vector, writing $w=a+ib$, the cost divided by 16 is

$$
(s+6)b^4+(2s^2-21s+18)b^2+s^3,\qquad s=a^2.
$$

For $0\le s\le3/4$ all coefficients are nonnegative. Above that interval the discriminant in $b^2$ is $-27(s-2)^2(4s-3)\le0$. Thus every ket of rank at most three in this range has nonnegative cost. But the moment table in §7.2 gives

$$
\operatorname{Tr}(QV)=-128+144N^{-10}-6N^{-12}+8N^{-6}<0.
$$

This excludes all complex decompositions of Schmidt number at most three.

## 4. Matching upper bound and partial transpose

The covariance in §7.2 is a positive mixture of sequences whose Hankel matrices have rank at most two. The two changed entries add at most two to the rank. Hence the Schmidt number is exactly four.

The checker subtracts ten weighted rank-two projectors from the **unscaled** partial transpose and verifies strict diagonal dominance with positive diagonal after a positive diagonal scaling of the residual. The scaled residual splits into positive projectors supported on at most two coordinates, by allocating the absolute value of each off-diagonal entry to its two diagonal positions. Undoing the scaling preserves those supports. This gives a positive definite partial transpose of Schmidt number at most two. Separability would imply separability of the original state, so the transposed Schmidt number is exactly two.

Run the following in the repository root with standard Python and assertions enabled:

~~~sh
python3 wronskian/verify.py 5
~~~

Expected output:

~~~text
5 x 6  N=1048576  birank (10,30)  pair (4,2)  q16 < 0  PT scaled slack > 1/20  PASS
~~~

The checker verifies the finite arithmetic. The argument above explains why the obstruction applies to every decomposition. This construction gives a lower bound of four on the maximum in these dimensions.
