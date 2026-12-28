# Explicit nine- and ten-level certificates

Read the [proof](../skew/ten.tex) in the [paper](../skew/output/pdf/schmidt-number-six.pdf).
All data use the computational basis in row-major order. For
$d=9,10$ the two Schmidt numbers are respectively $(6,2),(7,2)$.
The construction uses a very small rational parameter. Floating-point
eigenvalues do not resolve its relevant scales.

* verify.py checks rational linear elimination, the quadratic
  relations and the explicit separation margin. The files exterior-9.json
  and exterior-10.json specify exact data for these checks.
* crosscheck.py independently derives the equations by interpolation
  and checks the rational inverse bounds with SymPy. Different row
  elimination choices can give different norms, both within the
  advertised bounds.
* state.py imports the adjacent wronskian directory. The function
  build(d) returns $(V,R,\operatorname{tr}R)$ as exact rational data.
  Divide by the last number to normalize $R$. The two state JSON
  files use hexadecimal trace numerators and denominators to avoid
  decimal conversion limits. Running the script checks the transpose,
  the moment sign and the scale estimates in the proof.

The assertions apply to all complex ensembles via the analytic
Plücker obstruction. No search over possible complex ensembles is
part of the verification.
