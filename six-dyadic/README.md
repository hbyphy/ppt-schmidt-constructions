# A small integer certificate for Schmidt number four

Read [PROOF.md](PROOF.md) first. This is a self-contained
six-by-six example with operator ranks (14,36) and Schmidt numbers
(4,2) under partial transpose. The original rank-fourteen example and
the minimal-rank-under-strict-PT example are separate. None is needed
for this proof.

* [numerator.csv](numerator.csv) is a symmetric 36-by-36 integer
  matrix in product order 6i+j, indexed from zero. Divide by 131072.
* [pt.csv](pt.csv) is its partial transpose on Bob, with the same
  denominator. A single positive scaling proves strict positivity
  and the Schmidt-number upper bound on that side.
* [verify.py](verify.py) checks the construction, scaling,
  negative support average and full 32-term upper ensemble. It uses
  the Python 3.10+ standard library only. [Log](verification.log).
* [crosscheck.py](crosscheck.py) uses SymPy on the two CSV files
  directly. It checks the ranks by exact elimination, finds a different
  positive scaling, rebuilds the full-space witness and verifies its
  expectation. [Log](crosscheck.log).
* The rank implications for all decompositions and the quantitative
  witness estimate are proved in writing. The programs alone do not
  constitute those arguments.

In this directory, using the workstation interpreter or its local
equivalent, with assertions enabled, run

~~~sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
python3 crosscheck.py
~~~

The universal consequence is a lower bound of four on the maximum.
The exact value four is for this individual state. The large penalty
in the optional witness is exact and poorly scaled for numerical use.
No numerical optimizer or access to outside data is required.
