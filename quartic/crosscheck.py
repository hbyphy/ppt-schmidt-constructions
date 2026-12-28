"""Independent SymPy checks from the physical input, plus polynomial ranks."""
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from itertools import combinations, combinations_with_replacement
import csv

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
root=Path(__file__).resolve().parent


def load(path):
    with path.open() as f:
        return s.Matrix([[s.Rational(x) for x in row] for row in csv.reader(f)])


def coef_rank(forms):
    keys={}
    out={}
    for i,expr in enumerate(forms):
        for m in s.Add.make_args(s.expand(expr)):
            c,term=m.as_coeff_Mul()
            if c:
                out[keys.setdefault(term,len(keys)),i]=c
    mat=s.MutableSparseMatrix(len(keys),len(forms),out)
    return DomainMatrix.from_Matrix(mat).rank()


def matrices():
    M=s.zeros(6)
    for i,j in combinations_with_replacement(range(6),2):
        M[i,j]=M[j,i]=s.Symbol('m%d%d'%(i,j))
    M[0,1]+=s.Symbol('x')
    yield "ambient", M
    for code in ("rank14","dyadic","rank11"):
        W=load(root.parent/("six-"+code)/"numerator.csv")
        H=load(root/("witness-six-"+code+".csv"))
        # Pivot columns of the supplied integer matrix. No input F.
        C=s.Matrix.hstack(*W.columnspace())
        J=(C.T*C).inv()*C.T
        P=C*J
        assert W==P*W and H==H.T and H.shape==(36,36)
        a,b,c,d,e=[P[i,:] for i in (14,15,21,17,23)]
        if code=="rank14":
            assert C.cols==14
            z=b+3*d
            G=a+6*c+9*e
            H0=z.T*z-G.T*G/162-c.T*c*81/2
            m,n,mu=37,148,0
        else:
            H0=(a.T*e+e.T*a)/2-c.T*c
            if code=="dyadic":
                m,n,mu=19,76,s.Rational(1,800)
                assert C.cols==14
            else:
                m,n,mu=114,402,s.Rational(1,2**29)
                assert C.cols==11
        assert H+H0-s.eye(36)/2**m-mu*e.T*e==2**n*(s.eye(36)-P)
        assert (W*H).trace()<0
        noise={37:185,19:94,114:515}[m]
        assert (H*(W*(2**noise-1)+s.eye(36)*s.Rational(W.trace(),36))).trace()<0
        print(code,"physical reconstruction verified. Expectation", (W*H).trace()/W.trace(),flush=True)
        # Recover sparse coordinates by reducing the row space of W.
        X=(s.Matrix([s.Symbol("v%d"%i) for i in range(C.cols)]).T*C.T.rref()[0]).reshape(6,6)
        yield code,X


def minor_check():
    for label,M in matrices():
        S=list(combinations(range(6),4))
        R={(i,j):M.extract(i,j).det(method='berkowitz').expand() for i in S for j in S}
        def diff(a,b):
            i,j=tuple(map(int,a)),tuple(map(int,b))
            return R[i,j]-R[j,i]
        target=-diff('0123','0235')-diff('0123','1234')+diff('0124','0135')-diff('0125','0134')
        if label=='ambient':
            sym=[M[j,i] for i,j in combinations_with_replacement(range(6),2)]
            assert coef_rank([s.diff(target,x) for x in sym])==15
            assert all(s.diff(target,M[j,i])==0 for a,b in [(0,1),(4,5)]
                       for i,j in [(a,a),(a,b),(b,b)])
            assert target.subs(s.Symbol('x'),0)==0 and s.diff(target,s.Symbol('x'),2)==0
            w,u,v,l=s.symbols("w u v l")
            T=s.zeros(6)
            T[2,2]=T[3,3]=1
            T[:2,4:6]=s.Matrix([w,u])*s.Matrix([v,l]).T
            T[4:6,:2]=T[:2,4:6].T
            actual=target.xreplace({M[j,i]:T[j,i] for i,j in combinations_with_replacement(range(6),2)})
            assert (actual+s.Symbol('x')*(w*l+u*v)).expand()==0
        else:
            a,b,c,d,e=[M[i,j] for i,j in ((2,2),(2,3),(3,3),(2,5),(3,5))]
            x=M[0,1]-M[1,0]
            y=M[3,0]-M[2,1]
            assert s.expand(target-x*y*(a*e-c*c))==0
            q=-diff("0123","0125")+diff("0123","0134")-9*(diff("0123","0345")-diff("0123","1245"))
            q+=3*(-diff("0123","0145")-2*diff("0123","1234")+diff("0124","0135")-diff("0125","0134"))
            assert s.expand(q-x*y*((b+3*d)**2-c*(a+6*c+9*e)))==0
        rk=coef_rank(R.values())
        print(label,"rational dimension of the space of fourth minors",rk,flush=True)
        assert rk==170


if __name__=='__main__':
    minor_check()
    print("Full-space rational and symbolic checks passed.")
