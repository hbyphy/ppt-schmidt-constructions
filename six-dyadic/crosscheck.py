"""Independent SymPy check, starting with the two physical matrices."""
from pathlib import Path
from csv import reader
import sympy as s

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
ROOT = Path(__file__).resolve().parent


def matrix(filename):
    with (ROOT/filename).open() as f:
        M = s.Matrix([[int(x) for x in row] for row in reader(f)])
    assert M.shape==(36,36) and M==M.T
    return M


def read_row(M,i,j):
    return M[6*i+j,:]


def main():
    W,G=matrix("numerator.csv"),matrix("pt.csv")
    for i in range(6):
        for k in range(6):
            assert G[6*i:6*i+6,6*k:6*k+6]==W[6*i:6*i+6,6*k:6*k+6].T
    # A maximal nonsingular principal block suffices at its full rank.
    pivots=list(W.rref()[1])
    assert len(pivots)==14
    for M in [W.extract(pivots,pivots),G]:
        L,H=M.LDLdecomposition(hermitian=False)
        assert L*H*L.T==M and min(H.diagonal())>0
    assert W.trace()==G.trace()==2**17
    print("Both physical ranks and PSD tests pass. Trace",W.trace())
    print("Exact PT determinant",s.prod(H.diagonal()))
    # Solve a second scaling problem over Q, with margins exactly 1.
    C=2*s.diag(*G.diagonal())-G.applyfunc(abs)
    d=C.inv()*s.ones(36,1)
    assert min(d)>0 and C*d==s.ones(36,1)
    print("Second positive scaling by exact elimination, minimum",min(d))
    # Rebuild the coordinate subspace by projecting onto the columns of W.
    I=s.eye(36)
    U=W[:,pivots]
    P=U*(U.T*U).inv()*U.T
    assert P.T==P==P**2 and P*W==W and P.trace()==14
    idx=[(0,0),(1,0),(2,0),(3,0),(1,1),(2,2),(3,1),
         (3,2),(3,3),(4,3),(5,3),(4,4),(5,4),(5,5)]
    J=s.Matrix.vstack(*(read_row(I,i,j) for i,j in idx))
    D=J*P
    t,u,f,g,v,a,i,b,c,d,e,j,l,r=[D[k,:] for k in range(14)]
    R=[[t,u+a/5,f,g,a,b],[u,v,g-a/5,i,b,c],[f,g-a/5,a,b,c,d],
       [g,i,b,c,d,e],[a,b,c,d,j,l],[b,c,d,e,l,r]]
    assert s.Matrix.vstack(*(x for row in R for x in row))==P
    assert D*D.T==(J*P*J.T) and (D*D.T).det(method="domain-ge")>0
    V=D*W*D.T
    assert list(V.diagonal())==[49152,2480,500,20,16000,25,80,5,4,20,200,5000,2480,49152]
    assert V[5,10]==V[10,5]==5
    assert V-s.diag(*V.diagonal())==5*(s.eye(14)[:,5]*s.eye(14)[10,:]+
                                       s.eye(14)[:,10]*s.eye(14)[5,:])
    Q=c.T*c-(a.T*e+e.T*a)/2
    B=Q+I/2**18+2**300*(I-P)
    assert B==B.T and (Q*W).trace()==-1 and (B*W).trace()==-s.Rational(1,2)
    assert 16*90**3*s.Rational(1,2**150)<s.Rational(1,2**18)**7
    print("Independently reconstructed witness expectation",(B*W).trace()/W.trace())
    coordinate_lift=D.T*(D*D.T).inv()
    assert D*coordinate_lift==s.eye(14)
    ranks=[coordinate_lift[:,h].reshape(6,6).rank() for h in range(14) if h not in [7,8]]
    assert ranks==[1,2,2,4,1,4,2,4,2,1,2,1]
    print("Residual coordinate ranks",ranks)
    print("PASS")


if __name__=="__main__":
    main()
