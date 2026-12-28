"""Symbolic verification for the seven-level rank obstruction.
Check the full recurrence quotient, cross-block scaling and skew slack
as polynomial identities, with no divisions by a Hankel pivot.
"""
import sympy as S
if not __debug__:raise RuntimeError('Enable assertions')
a,b,z=S.symbols('a b z')
y=list(S.symbols("y0:13"))
X=S.Matrix(7,7,lambda i,j:y[i+j])
X[4,4]-=z; X[5,3]+=z; X[6,2]+=z; X[5,6]+=z
y[8]-=z
A=S.zeros(7,7)
A[2,6]=A[3,5]=A[5,6]=1
A[5,3]=A[6,2]=2
assert X==S.Matrix(7,7,lambda i,j:y[i+j])+z*A
L=[0,1,4]
J=[2,3,5,6]
assert (A-A.T).extract(J,J).det()==1
assert (A-A.T).extract(L,range(7))==S.zeros(3,7)
H=list(S.symbols('t0:4'))+[0]*7+list(S.symbols('t11:13'))
for j in range(7):H[j+4]=(a*H[j]+b*H[j+1]).expand()
Y=S.Matrix(7,7,lambda i,j:H[i+j])+z*A
assert Y.row(4)==(a*Y.row(0)+b*Y.row(1)).expand()
W=S.eye(7)
for i in range(3):
    W[4+i,i]=-a;W[4+i,1+i]=-b
D=(W*Y*W.T).expand()
assert not any(D.row(4)) and not any(D.col(4))
C=D.extract([0,1,2,3,5,6],[0,1,2,3,5,6])
assert C[:2,:4]==Y[:2,:4]
assert C[:4,:4]==C[:4,:4].T
assert C[:4,4:]==S.Matrix([[0,0],[0,0],[0,z],[z,0]])
assert C[4:,:4]==2*C[:4,4:].T
assert (C[4,5]-C[5,4]).expand()==z
print('Exact recurrence basis, rank-four skew block, two cross blocks and final nonzero skew: PASS')
