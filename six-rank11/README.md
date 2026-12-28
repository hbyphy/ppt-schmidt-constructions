# Six levels with the smallest rank compatible with a strictly positive transpose

Start with [PROOF.md](PROOF.md). The input is a real rational density
matrix on a **complex** bipartite space. The operator ranks are
$(11,36)$ and the Schmidt numbers are $(4,2)$. This is a different
matrix from the separately archived rank-fourteen example.

Use Python 3.10 or newer. The first verifier uses the standard library
alone. The second uses SymPy and no numerical solver. On another system
replace the interpreter path with the path to its Python executable.

~~~sh
python3 -I -S verify.py
python3 crosscheck.py
shasum -a 256 -c SHA256SUMS
~~~

The files numerator.csv and partial-transpose-numerator.csv use integer
entries in product basis order $6i+j$. Divide either array by the
integer in trace.txt. The dynamic range is large. Use exact integers and
fractions. The optional flag --write for verify.py recreates the two
arrays, trace.txt and residual.tsv.

The proof of the lower bound against all complex ensembles is in §2.
It does not use the 39 terms intended for the upper bound. The
partial transpose certificate is a single explicit diagonal scaling.
