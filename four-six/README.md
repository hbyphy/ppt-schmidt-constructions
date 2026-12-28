# PPT states with no vectors of Schmidt rank below three in either range

[Manuscript](output/pdf/schmidt-number-four-six.pdf) · [TeX](main.tex)

The question in [Singh and Arvind, Section IV](https://arxiv.org/pdf/2611.30097#page=5)
asks about the range of a rank-eight PPT operator in dimension
four by six. We give an affirmative computer-assisted proof, even
for **both** ranges. In the presence of a positive definite partial
transpose, the required operator rank would be at least nine.

For $m\le n$ a PPT state with this range property exists precisely
for $m=4,\ n\ge6$ or $m\ge5$. The same dimensions work if one asks
for the property on both sides of partial transpose. Every example
used for sufficiency can have Schmidt number exactly three before
and after partial transpose. No universal upper bound of three on
the Schmidt number follows from this statement.

## Four by six

[PROOF.md](PROOF.md) gives the complete analytic argument and
[FLAT.md](FLAT.md) explains a limitation of imposing a symmetric
bilinear relation. The rank-eight operators are defined as limits
of proved contractions. A rounded matrix on its own is not a
certificate. There are two independent centers.

| Input | Meaning | Integer check | Independent interval check |
|---|---|---|---|
| [example.json](example.json) | Complex Gram factors | [log](verification.log) | [log](crosscheck.log) |
| [real.json](real.json) | Real factors and a conjugation involution | [log](real.log) | [log](real-arb.log) |

The integer checker uses NumPy to propose a small approximate
inverse. All acceptance decisions use exact arithmetic. The optional
second implementation uses python-flint and does not use NumPy.
Both work on the same inequalities and use the analytic proof to pass
to the exact states. The complex and real families respectively have
119 and 59 real parameters locally, after normalization. All exclusions
are over the complex numbers.

[full-rank.json](full-rank.json) is a different, strictly positive
Gaussian rational state, specified by an integer matrix and a trace.
The two strictly 2-block positive witnesses in the paper each have
eight negative eigenvalues. They certify Schmidt numbers at least
three on the two sides. A separable perturbation argument gives the
upper bounds. This full-rank state has product vectors in both ranges.

## Five by five

* [FIVE.md](FIVE.md) proves existence by a deformation and two small
  modular rank tests. The construction maintains transpose invariance.
* [TRACE101.md](TRACE101.md) specifies a separate small integer operator
  invariant under partial transpose. Its normalized version has rank
  nine and a minimum-length ensemble of nine real rank-three kets.
  [trace101.json](trace101.json) supplies its data and the center of
  an independently verified contraction. The first checker uses the
  standard library only. The second also compares the displayed
  table with the input. [Log](trace101.log) · [second log](trace101_alt.log).
* The projective support exclusion implies the lower bound against
  arbitrary **complex** ensembles in both examples.

## Reproduce

Use Python 3.10 or later with assertions enabled. Set PY to the
absolute interpreter path on your own machine. The first set of checks requires NumPy.

~~~sh
PY=python3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
shasum -a 256 -c SHA256SUMS
"$PY" verify.py
"$PY" verify.py --real
"$PY" rational.py
"$PY" five.py
"$PY" trace101.py
~~~

For the independent checks with python-flint, tested with 0.9.0, run

~~~sh
"$PY" crosscheck.py
"$PY" crosscheck.py --real
"$PY" trace101_alt.py
~~~

The scripts execute finite algebra and analytic inequalities. Read
the proofs for all quantifiers, the contractions, the two-sign
argument and the rank implications. These are research results
for mathematical review. No statement of priority is intended.
