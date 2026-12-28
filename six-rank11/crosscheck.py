"""Second route: load the integer array. Require SymPy. No generator imports.

All arithmetic, including the complex columns, is algebraic. We infer the
support directly from the array. We use no SDP solver or approximate ranks.
"""
from pathlib import Path
import csv
import sympy as s
from functools import reduce
from math import gcd
if not __debug__: raise RuntimeError("Do not optimize out the checks")
here=Path(__file__).resolve().parent
def read(p):
    return s.Matrix([list(map(int,row)) for row in csv.reader((here/p).open())])
W=read('numerator.csv')
P=read('partial-transpose-numerator.csv')
assert W==W.T and P==P.T and W.shape==P.shape==(36,36)
assert W.trace()==P.trace()==int((here/'trace.txt').read_text())
assert reduce(gcd,W)==1 and (W/W.trace()).trace()==1
for i in range(6):
    for j in range(6):
        # swap entire 6-by-6 blocks to implement partial transpose on A
        assert P[i*6:i*6+6,j*6:j*6+6]==W[j*6:j*6+6,i*6:i*6+6]
def checkpsd(Y):
    piv=[]
    while Y.rows and not Y.is_zero_matrix:
        i=next(i for i in range(Y.rows) if Y[i,i])
        k=[i]+[j for j in range(Y.rows) if j!=i]
        Y=Y.extract(k,k)
        piv.append(Y[0,0])
        assert Y[0,0]>0
        Y=Y[1:,1:]-Y[1:,0]*Y[0,1:]/Y[0,0]
    return piv
assert len(checkpsd(W))==11 and len(checkpsd(P))==36
print("Input arrays and both exact positive pivot counts: PASS")
for col in W.columnspace():
    X=col.reshape(6,6)
    assert X[2:,2:].is_symmetric() and X[:2,2:]==X[2:,:2].T
    inner=X[2:,:4]
    assert inner[2:,2:].is_symmetric() and inner[:2,2:]==inner[2:,:2].T
    assert X[4,1:4]==X[5,:3]
    a=X[4,0]
    assert X[0,1]-X[1,0]==a/8 and X[2,1]-X[3,0]==-a/8
assert W[26,26]-W[24,33]==-64
print("Both symmetry patterns and negative expectation -64 on W: PASS")
# Upper bound for the transposed state, with a different arbitrary scaling.
# Solve Mx=1 with M the comparison matrix. A positive solution is sufficient.
cmp=2*s.diag(*P.diagonal())-P.applyfunc(abs)
v=cmp.inv()*s.ones(36,1)
assert min(v)>0 and cmp*v==s.ones(36,1)
print("Independent positive diagonal scaling on the transpose: PASS")

# Generate the 39 columns, directly in the physical 36-coordinate space.
# Build each matrix by weighted anti-diagonals, with just three corrections.
def form(**z):
    Z=s.Matrix(6,6,lambda i,j:z.get("tufgabcdelr"[i+j],0))
    for i,j in ((1,1),(1,3),(3,1),(4,4)):Z[i,j]/=8
    for i,j,sign in [(0,1,1),(1,2,-1),(2,1,-1)]:Z[i,j]+=sign*Z[4,0]/8
    return Z.applyfunc(s.expand)
M=W/512
ranks=[]
def use(w,**z):
    global M
    assert w>0
    Z=form(**z)
    rank=Z.rank()
    assert rank<=4
    ranks.append(rank)
    y=Z.reshape(36,1)
    M-=w*(y*y.H).applyfunc(s.expand)
for mag,h in zip([1,4,16,64],[16,-81,69,-4]):
    for ph,r,q in [(s.sign(h),1 if h>0 else s.I,2),
                   (s.I,(1+s.I)/s.sqrt(2),1),(-s.I,(1-s.I)/s.sqrt(2),1)]:
        e=s.Rational(17*mag,24*64)*ph
        for sign in [1,-1]:
            c=sign*r*s.sqrt(s.Rational(17*mag,24*8))
            assert s.expand(c*c-8*e)==0
            use(s.Rational(q*abs(h),1360),a=64,e=e,c=c,
                t=64**3/(8*e),f=s.expand(64**2*c/(8*e)),r=e*c/8)
for h in [1,-1,s.I,-s.I]:
    use(s.Rational(1,4),b=1,d=8*h,g=s.conjugate(h)/8,l=64*h**2)
    use(s.Rational(11,384),c=1,f=8*s.conjugate(h),r=h)
M=M.applyfunc(s.simplify)
# The remaining physical matrix splits into projectors on disjoint supports.
for e in M.columnspace():
    assert e.reshape(6,6).rank()<=4
    i=next(j for j,v in enumerate(e) if v)
    assert M[i,i]>0
    M-=M[:,i]*M[i,:]/M[i,i]
    ranks.append(e.reshape(6,6).rank())
assert M.is_zero_matrix and len(ranks)==39
print("Direct physical ensemble: ranks",ranks)
print("PASS. Birank (11,36) and Schmidt numbers (4,2).")
