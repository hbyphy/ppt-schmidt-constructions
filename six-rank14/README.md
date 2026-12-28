# Six levels, operator rank 14, Schmidt numbers (4, 2)

[An earlier public solution of PC-90188](https://github.com/OpenRSI-Foundation/physics-commons/issues/2359) uses the same two overlapping completions to prove a six-level lower bound of four. The files here give a separate choice of weights and exact checks for the stated Schmidt numbers.

Independent verification package. No internet connection, SDP solver,
special-purpose algebra library, account or external data is required.

Run from this directory with a recent Python 3 interpreter.

```sh
python3 verify.py
```

On another machine substitute the path to Python 3. The expected last
line is `PASS. PPT, birank (14,36), Schmidt numbers exactly (4,2).`

Read [PROOF.md](PROOF.md) for the analytic argument. The lower bound
is the implication for **all** rank-at-most-three matrices in §2,
followed by a three-moment Cauchy–Schwarz contradiction. None of the
23 or 642 supplied columns enter that proof. The numerical-scale warning
below matters when attempting an independent replication.

| File | Contents |
|---|---|
| numerator.csv | Exact primitive integer numerator $W$ in 36 rows and 36 columns |
| trace.txt | Normalizing divisor $270002754956502214$ |
| density-rational.csv | Entries of $W/\operatorname{tr}W$ as rational strings |
| partial-transpose-numerator.csv | Exact $W^\Gamma$ with the same divisor |
| factors.json | $F$, diagonal of $V$, original auxiliary quadratic form, 36 pivots for $(FVF^*)^\Gamma$ and 23 terms for $V$ |
| pt-ensemble.json | 642 rational terms for $W^\Gamma$ and a positive diagonal scaling for the exact residual |
| verify.py | Independent standard-library verification of all claims |
| verification.log | Output of the verification |
| SHA256SUMS | Integrity checks for the files |

The ordering of each matrix is $|00\rangle,|01\rangle,\ldots,|55\rangle$,
with index $6i+j$. There is no header. The relation is
$W=4500000\,FVF^*$. All JSON vector entries for the 23-term ensemble
are pairs of rational strings for real and imaginary parts.
The first five coordinates of $V$ match Singh's seed.
The auxiliary quadratic in the JSON comes from Singh's Eq. (15).
The independent proof uses three different linear observations in §3.

**Numerical-scale warning.** Use exact integers or fractions. Even the
integer numerator exceeds exact double-precision integer range.
Importing it as a spreadsheet number or treating a tiny negative
floating-point eigenvalue as a proof would be unreliable.

The lower bound $M_{\rm PPT}(6,6)\ge4$ improves on the particular
dimension-six bounds compared in [§6](PROOF.md). The maximum at six
and the four-by-five problem are not settled by this example.
This is a research draft for independent review.
