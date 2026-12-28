"""Independent SymPy check of the alternating equations and Pluecker test.

Derive triples by evaluation and interpolation at integer arguments.
No code is imported from either generator.
"""
from pathlib import Path
from itertools import combinations
import sympy as S
from json import loads
from functools import lru_cache
if not __debug__:raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent

@lru_cache(None)
def inds(n,k):return tuple(combinations(range(n),k))
def sign(I):
    return (-1)**sum(a>b for a,b in combinations(I,2))

def forms(p,supp):
    A=S.zeros(p,p)
    for i,j in supp:A[i,j]=1
    J=A-A.T
    points=list(range(p-1))
    # D(g,h)(x)= [g(x)h(u)-h(x)g(u)]/(x-u)
    # T(f,g,h)= A(f,D(g,h)) + cyclic.
    M=inds(p,3)
    V=S.Matrix([[pow(u,n) for n in points] for u in points])
    terms=S.zeros(p-1,len(M))
    for u in points:
        for a,trip in enumerate(M):
            for i,j,k in [trip,trip[1:]+trip[:1],trip[2:]+trip[:2]]:
                lo,hi=sorted((j,k))
                # Coefficients of (x^hi u^lo - u^hi x^lo)/(x-u)
                terms[u,a]+=(1 if j>k else -1)*sum(A[i,t]*u**(lo+hi-1-t) for t in range(lo,hi))
    coeff=V.inv()*terms
    R=[]
    for r in (2,3):
        for w in (range(1) if r==2 else points):
            for U in inds(p,4-r):
                row=[]
                for I in inds(p,4):
                    if not set(U)<=set(I):
                        row.append(0);continue
                    C=tuple(i for i in I if i not in U)
                    v=J[C[0],C[1]] if r==2 else coeff[w,M.index(C)]
                    row.append(sign(C+U)*v)
                R.append(row)
    return S.Matrix(R)

def rownorm(R):
    return max(sum(map(abs,R.row(i))) for i in range(R.rows))

def check(d):
    data=loads((base/f"exterior-{d}.json").read_text())
    p=d-2
    A=data['A']
    R=forms(p,A)
    large=forms(d,[(i+2,j+2) for i,j in A])
    assert rownorm(large)<=60
    sub=large[:,[i for i,x in enumerate(inds(d,4)) if x[0]>1]]
    restricted=set(map(tuple,sub.tolist()))
    assert all(tuple(row) in restricted for row in R.tolist())
    cols=R.rref()[1]; rows=R.T.rref()[1]
    H=R.extract(rows,cols).inv()
    assert rownorm(H)<=36
    F=[j for j in range(R.cols) if j not in cols]
    assert data['free_indices']==F
    print('d',d,'equation rank',len(rows),'independent inverse row sum',rownorm(H))
    if not F:return
    K=S.Matrix.hstack(*R.nullspace())
    assert rownorm(K)==8
    assert K[F,:]==S.eye(len(F))
    values=S.Matrix(S.symbols('w:'+str(len(F))))
    M=K*values
    U=inds(p,3);J=inds(p,5);B=inds(p,4)
    P=[]
    for s in data['quadratic_rows']:
        a,b=divmod(s,len(J))
        W=0
        for j,c in enumerate(J[b]):
            R1=U[a]+(c,); R2=J[b][:j]+J[b][j+1:]
            if len(set(R1))==4:
                z=tuple(sorted(R1))
                W+=sign(R1)*(-1)**j*M[B.index(z)]*M[B.index(R2)]
        G=S.hessian(W,list(values))
        P.append([G[i,i]/2 for i in range(len(values))]+[G[i,j] for i,j in inds(len(values),2)])
    T=S.Matrix(P)
    assert T.rows==T.cols==55
    r=rownorm(T.inv())
    assert r==S.Rational(data['quadratic_row_sum'])<2048
    print('d',d,'quadratic matrix',T.shape,'inverse row sum',r)
if __name__=='__main__':
    check(9);check(10)
    print('Interpolation, trailing projection, exact ranks and max-norm controls: PASS')
