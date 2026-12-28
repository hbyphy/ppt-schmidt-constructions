# Rectangles and the odd-level recurrence

The [Wronskian proof](../skew/wronskian.tex) constructs one family on
$m\times(2m-4)$ with exact Schmidt numbers $(m-1,2)$. The
[recurrence](../skew/odd.tex) gives a different family on odd
$d\ge7$ with $((d+3)/2,2)$. The seven-level example uses a
different perturbation of the same moment table.

* verify.py --verify recomputes the six rectangular instances
  with $m=4,5,6,7,8,10$ at $N=2^{20}$. The JSON files in certificates/
  specify the integer parameter, dimensions, trace, weighted
  rank-two completions and margins. The exact covariance is
  returned by cov(m+n-1,N). The sparse dictionary column(i,j,m,n,N)
  gives the linear coefficients of the entry at $i,j$ of every
  pure column. Stacking them in row-major order gives the map $F$.
  The state is $FVF^*$ divided by its trace.
* corner.py verifies the low moment table, polynomial inequality
  and parity-block minors by independent symbolic calculations.
* crop.py checks ordered local compressions. For a five-by-six
  parent, four, five and six retained Bob levels give Schmidt
  numbers two, three and four. This statement is specific to the
  indicated columns.
* seven.py checks the distinct seven-level state, and
  seven_identity.py verifies the polynomial identities for its
  change of basis over the complex numbers.

All scripts use exact arithmetic. The two symbolic checks require
SymPy. Use the parent [suite](../check.sh) to run them together.
