# Can the ensemble be as short as the operator rank?

Yes for all the examples in the following table. The minimum is
taken over complex ensembles with each ket of Schmidt rank at most
$k$. We give a proof with every ket of rank exactly $k$.

| Data | System | $k$ | Length | Field of the constructed ensemble |
|---|---|---:|---:|---|
| [Original nested matrix](../six-rank14/) | $6\times6$ | 4 | 14 | real |
| [Minimum rank under strict transpose](../six-rank11/) | $6\times6$ | 4 | 11 | real |
| [Small integers](../six-dyadic/) | $6\times6$ | 4 | 14 | real |
| [Trace 101](../four-six/TRACE101.md) | $5\times5$ | 3 | 9 | real |
| [Real corrected pair](../four-six/real.json) | $4\times6$ | 3 | 8 on both sides | real |
| [Complex corrected pair](../four-six/example.json) | $4\times6$ | 3 | 8 on both sides | complex |

The [proof](PROOF.md) explains why the derivative is tested in
**both** real and imaginary directions and proves stability under
changes of rank. These assertions refine the cited certificates.
The original packages still give simpler independent proofs of the
Schmidt numbers.

Run the following in this folder, with PY set to the Python 3.10+
executable. The first two scripts require only the standard library.
The latter two are optional and use python-flint.

~~~sh
"$PY" verify.py
"$PY" paired.py
"$PY" crosscheck.py
"$PY" paired_alt.py
~~~

The input data for the three six-level checks consist of an integer
factorization, invertible dyadic conditioning, chart choices, and
a dyadic approximate solution. The determinant and Gram checks plus
the right-inverse bound certify convergence of a prescribed iteration.
For four by six the inequalities cover both corrected factors of
the exact same operator. Source matrices are loaded by relative
paths from the parent directory. The combined check.sh also runs
the underlying lower bounds and PPT certificates. These files are
drafts for independent mathematical review.
