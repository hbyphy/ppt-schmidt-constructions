# Minimum Schmidt rank in a PPT range

[PROOF.md](PROOF.md) gives a prescribed-rank construction with
positive definite partial transpose. [FINITE.md](FINITE.md) studies
the adjacent case of finitely many exceptional low-rank lines. The
[paper](../skew/output/pdf/schmidt-number-six.pdf) separates these
claims about the range from a bound on positive decompositions.

Run build.py --verify with Python 3.10 or later. It checks the
integer polynomial data in certificates/ and the strict inequalities
for the partial transpose. Run crosscheck.py for a second implementation
using SymPy. The modular computation produces a nonzero minor and a
complex-rank obstruction via the written lifting proof. A search through
points of a finite field alone could not prove this assertion over
the complex numbers.
