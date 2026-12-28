"""Exact checks of the seed and the even-scale construction in skew/.

Usage: python3 even.py [4 6 8 ...] [--write]
The dimension-independent proof is in skew/. No SDP solver, network or floats.
"""
from pathlib import Path
import json
import sys
import sympy as s
from exact6 import gamma,sylv

if not __debug__:
    raise RuntimeError("Run without -O")
Q=s.Rational

def e(i,j,n):
    v=s.zeros(n);v[i,j]=1
    return v
def vec(X):
    return X.reshape(X.rows*X.cols,1)
def pd(y):
    return y*y.H
def extend(y,d):
    a,b,c,g,h,u,v,w=y
    X=s.Matrix([[u,v+a/4,a,b],[v-a/4,w,b,c],[a,b,c,g],[b,c,g,h]])
    T=s.zeros(d-4)
    for i in range(0,d-4,2): T[i,i+1]=a/64
    return s.diag(X,T)
def covariance():
    V=s.diag(8,2,1,2,8,512,256,512)
    V[0,4]=V[4,0]=Q(3,2)
    return V
def low_rank():
    b=s.eye(8)
    yield Q(19,4),b[:,0]+b[:,4]
    yield Q(13,4),b[:,0]-b[:,4]
    for a in [-1,1,s.I,-s.I]:
        yield Q(1,2),b[:,1]+a*b[:,3]+s.conjugate(a)*b[:,6]
    for i,w in ((2,1),(5,512),(6,254),(7,512)):
        yield w,b[:,i]
def columns(d):
    for w,y in low_rank():
        yield w,extend(y,d)
    for j in range(4,d):
        for i in range(4):yield Q(1,4),e(i,j,d)+e(j,i,d)
        yield 10,e(j,j,d)
        for i in range(4,j):yield 5,e(i,j,d)+e(j,i,d)
def small():
    V=covariance()
    assert sum((w*pd(y) for w,y in low_rank()),s.zeros(8))==V
    F=s.Matrix.hstack(*(vec(extend(s.eye(8)[:,i],4)) for i in range(8)))
    G=gamma(F*V*F.H,4)
    p=sylv(G)
    assert s.prod(p)==200867355344
    v=vec(s.eye(4))
    g=(v.H*G.inv()*v)[0]
    assert g<5
    # A factor-width-two certificate on the old cell with spare diagonal.
    D=s.diag(*v)
    g0=G-D/8
    w=s.Matrix([6,2,39,171,2,4,102,150,39,102,180,185,171,150,185,49])
    slack= (2*s.diag(*g0.diagonal())-g0.applyfunc(abs))*w
    assert min(slack)==Q(7,2)
    print("SDD row slack",list(slack))
    M=(F*V[:,0]).reshape(4,4)
    assert s.trace(M*M.H)==Q(553,4)<256
    print("seed PT determinant",G.det(),"omega cost",g,"cross norm squared",s.trace(M*M.H))
    print("seed PT positive pivots",p)
    a,b,c,d,h=s.symbols("a b c d h")
    assert (a*h-c*c)-((a*h-b*d)+(b*d-c*c))==0
    assert V[2,2]-V[0,4]==-Q(1,2)
    print("seed quadratic expectation",V[2,2]-V[0,4])
    return p
def check(d,record=False):
    assert d>=4 and d%2==0
    A=list(columns(d))
    V=s.diag(*[w for w,_ in A])
    F=s.Matrix.hstack(*(vec(X) for w,X in A))
    ranks=[X.rank() for w,X in A]
    assert all(w>0 for w,X in A)
    assert max(ranks)==d//2+1
    R=F*V*F.H
    assert s.trace(R)==1576+Q(d-4,1024)+2*(d-4)+5*(d-4)*(d-3)
    assert s.trace(R/R.trace())==1
    op_rank=F.rank()
    assert op_rank==8+4*(d-4)+(d-4)*(d-3)//2
    pivots=sylv(gamma(R,d))
    print("d",d,"rank",op_rank,"PT rank",len(pivots),"trace",s.trace(R),
          "max pure rank",max(ranks),"terms",len(A))
    if d in (4,6,8):
        data=dict(dimension=[d,d],order='row-major',trace=str(s.trace(R)),
                  terms=[dict(weight=str(w),nonzero_ij=[(i,j,str(X[i,j])) for i in range(d)
                                     for j in range(d) if X[i,j]]) for w,X in A],
                  partial_transpose_pivots=list(map(str,pivots)))
        path=Path(__file__).resolve().parent/'certificates'/f'even-{d}.json'
        path.parent.mkdir(exist_ok=True)
        raw=json.dumps(data,separators=(',',':'))+'\n'
        if record:path.write_text(raw)
        assert path.read_text()==raw

if __name__=='__main__':
    small()
    for d in ([int(arg) for arg in sys.argv[1:] if arg.isdigit()] or [4,6,8]):
        check(d,'--write' in sys.argv)
    print("PASS")
