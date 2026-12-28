"""Verify the stored solutions from their polynomial evaluations.
Independent SymPy route, with exact interpolation at integer points.
"""
import sys
import json
from math import comb
from pathlib import Path
import sympy as S
if not __debug__:raise ValueError("run without -O")
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
base=Path(__file__).resolve().parent
def verify(file):
    data=json.loads(file.read_text())
    m,n,k,s,p,h,P,Q=[data[i] for i in ("m","n","k","s","p","h","P","Q")]
    L=m+n-1
    r=k-1
    a,b=m-r,n-r
    assert min(m,n)>=k>=2 and L<=s<=a*b
    assert p>max(m,n) and S.isprime(p) and h>0 and h%p==0
    assert len(P)==a and len(Q)==b and all(type(z)==int for y in P+Q for z in y)
    P,Q=S.Matrix(P),S.Matrix(Q)
    V=S.Matrix(L,L,lambda i,j: int(i)**int(j))
    def at(t):
        f=S.Matrix([t**i for i in range(m)])
        g=S.Matrix([t**i for i in range(n)])
        u=P*f
        v=Q*g
        def shift(x,l):return S.zeros(l,1).col_join(x).col_join(S.zeros(r-l,1))
        A=(h*f+shift(u,r))*(h*g+shift(v,0)).T
        for j in range(1,k):
            A+=(-1)**j*comb(r,j)*shift(u,r-j)*shift(v,j).T
        return A.reshape(m*n,1).T
    M=V.inv()*S.Matrix.vstack(*[at(i) for i in range(L)])
    assert all(x.is_Integer for x in M)
    assert all((S.Matrix([[t**i for i in range(L)]])*M)==at(t) for t in [-1,L+1])
    x,y=S.symbols("x y")
    W=(x-y)**r
    # Recover coefficients in the binomial subspace by exact division.
    R=[]
    for i in range(L):
        pol=S.Poly(sum((int(v)%p)*x**(j//n)*y**(j%n) for j,v in enumerate(M[i,:])),x,y,modulus=p)
        u=pol.exquo(S.Poly(W,x,y,modulus=p))
        assert u.degree(x)<a and u.degree(y)<b
        R.append([int(u.nth(j//b,j%b))%p for j in range(a*b)])
    D=S.Matrix(R)
    field=S.GF(p)
    import sympy.polys.matrices as spm
    piv=spm.DomainMatrix.from_Matrix(D).convert_to(field).rref()[1]
    assert len(piv)==L
    for j in [j for j in range(a*b) if j not in piv][:s-L]:
        u=S.Poly(x**(j//b)*y**(j%b)*W,x,y)
        X=S.Matrix(m,n,lambda a,b:u.nth(a,b))
        assert X.rank()==k
        M=M.col_join(X.reshape(1,m*n))
    assert spm.DomainMatrix.from_Matrix(M).convert_to(field).rank()==s
    c=(L-1)//2
    R=M.T*S.diag(*[4**((i-c)**2) if i<L else 1 for i in range(s)])*M
    assert R.trace()==data['checks']['trace']
    # Transpose A, whereas the builder used B. They coincide for real R.
    diag=S.Matrix([2**(max(c,L-1-c)**2-(i+j-c)**2) for i in range(m) for j in range(n)])
    left=S.Matrix(m*n,m*n,lambda i,j:R[j//n*n+i%n,i//n*n+j%n])
    side=(2*S.diag(*left.diagonal())-left.applyfunc(abs))*diag
    margin=min(y*z for y,z in zip(side,diag))
    assert margin==data['checks']['min_margin']>0
    print(file.name,"exact interpolation, modular support and transpose check PASS",flush=True)

if __name__=="__main__":
    files=sorted((base/'certificates').glob("state-*.json"))
    assert files
    for file in files:verify(file)
