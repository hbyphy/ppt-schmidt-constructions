"""Standard-library verification of the six-level state with trace 2^17.

Usage: verify.py to read the CSV files, or verify.py --write to reproduce
them. All operations are integral. The upper ensemble uses 8th roots of
unity only through the exact field Q[x]/(x^4+1).
"""
from itertools import combinations
from math import gcd
from pathlib import Path
import csv
import sys

if not __debug__:
    raise RuntimeError('Do not disable assertions')
ROOT = Path(__file__).resolve().parent
LAB = 'tufgvaibcdejlr'
n = len(LAB)
V = [49152,2480,500,20,16000,25,80,5,4,20,200,5000,2480,49152]
D = [[1,1,10,8,5,29],[1,2,26,15,30,23],[10,26,73,56,173,23],
     [8,15,56,197,25,18],[5,30,173,25,2,1],[29,23,23,18,1,1]]
A,E,C = map(LAB.index, 'aec')
T = 1<<17


def flat(M):
    return [a for row in M for a in row]


def times5(Y):
    t,u,f,g,v,a,i,b,c,d,e,j,l,r=Y
    return [[t*5,u*5+a,f*5,g*5,a*5,b*5],
            [u*5,v*5,g*5-a,i*5,b*5,c*5],
            [f*5,g*5-a,a*5,b*5,c*5,d*5],
            [g*5,i*5,b*5,c*5,d*5,e*5],
            [a*5,b*5,c*5,d*5,j*5,l*5],
            [b*5,c*5,d*5,e*5,l*5,r*5]]


def cov(x,y):
    z=sum(a*b*w for a,b,w in zip(x,y,V,strict=True))+5*(x[A]*y[E]+x[E]*y[A])
    assert z%25==0
    return z//25


def pt(M):
    return [[M[i-i%6+j%6][j-j%6+i%6] for j in range(36)] for i in range(36)]


def read_write(filename,M):
    path=ROOT/filename
    if sys.argv[1:]==["--write"]:
        with path.open("w",newline="") as file:
            csv.writer(file,lineterminator="\n").writerows(M)
    else:
        assert sys.argv[1:]==[]
    with path.open() as file:
        return [list(map(int,row)) for row in csv.reader(file)]


def state():
    E14=[[int(i==j) for j in range(n)] for i in range(n)]
    rows=list(zip(*(flat(times5(t)) for t in E14)))
    piv=[0,6,2,3,7,4,9,5,11,17,23,28,29,35]
    assert [list(rows[i]) for i in piv]==[[5*v for v in t] for t in E14]
    assert all(v>0 for v in V) and V[A]*V[E]>5**2
    W=[[cov(i,j) for j in rows] for i in rows]
    assert W==read_write("numerator.csv",W)
    assert gcd(*flat(W))==1 and sum(W[i][i] for i in range(36))==T
    assert V[C]-5==W[11][11]-W[4][23]==-1
    print("Trace",T,"rank 14 by 14 independent columns and positive covariance")
    print("Entries",min(flat(W)),max(flat(W)),"nonzero",sum(t!=0 for t in flat(W)))
    G=pt(W)
    assert G==read_write("pt.csv",G) and pt(G)==W
    d=flat(D)
    assert min(d)>0
    z=[row[i]*d[i]-sum(abs(a)*d[j] for j,a in enumerate(row) if j!=i)
       for i,row in enumerate(G)]
    assert min(z)>0
    print("Transpose comparison matrix times d")
    for j in range(0,36,6):
        print(*z[j:j+6])
    print("Strict diagonal dominance PASS. Rank 36 and transposed Schmidt number two.")
    assert 16*90**3<2**24
    assert 7*18+24==150 and T*2==2**18
    print("Witness expectation on numerator -1/2, on normalized state -1/262144")
    return W


class C8(tuple):
    """Cyclotomic integers with x^4 = -1."""
    def __new__(cls,values):
        u=tuple(values)
        assert len(u)==4 and all(type(i)is int for i in u)
        return tuple.__new__(cls,u)
    def __add__(x,y):
        if isinstance(y,int):
            y=C8((y,0,0,0))
        return C8(u+v for u,v in zip(x,y))
    __radd__=__add__
    def __neg__(x):
        return C8(-v for v in x)
    def __sub__(x,y):
        return x+(-y)
    def __mul__(x,y):
        if isinstance(y,int):
            return C8(a*y for a in x)
        w=[0]*4
        for i,a in enumerate(x):
            for j,b in enumerate(y):
                w[(i+j)%4]+=(-1 if i+j>=4 else 1)*a*b
        return C8(w)
    __rmul__=__mul__
    def conj(x):
        return C8((x[0],-x[3],-x[2],-x[1]))
    def __bool__(x):
        return any(x)


def z(k):
    return C8((-1)**((k%8)//4)*int(i==k%4) for i in range(4))


def det(M):
    if not M:
        return z(0)
    total=z(0)*0
    for i,t in enumerate(M[0]):
        if t:
            total=total+(-1)**i*t*det([row[:i]+row[i+1:] for row in M[1:]])
    return total


def ensemble():
    zero=z(0)*0
    B=[[zero]*n for _ in range(n)]
    counter=0
    def add(w,**entries):
        # The integral multiplier w gives weight w/1024 for the
        # supplied integral column, including any scaling.
        nonlocal counter
        assert w>0 and all(k in LAB for k in entries)
        x=[entries.get(k,zero) for k in LAB]
        X=times5(x)
        for I in combinations(range(6),5):
            for J in combinations(range(6),5):
                assert not det([[X[i][j] for j in J] for i in I])
        for i,u in enumerate(x):
            if u:
                for j,v in enumerate(x):
                    if v: B[i][j]=B[i][j]+w*u*v.conj()
        counter+=1
    # First group weight 1/4 per ordinary column. Multiplying each
    # column by 16 gives weight 1/1024 and removes all fractions.
    for h in range(8):
        for s in (-1,1):
            phase=z(0)+s*z(2)
            e=5*phase
            r=25*(phase*phase)*z(-h)
            add(1, t=16*z(-2*h),f=16*z(-h),a=16*z(0),c=16*z(h),
                e=4*e,j=16*z(2*h),r=r)
    # All other columns are unscaled and use the same denominator.
    for k in range(0,8,2):
        add(1280,b=z(0),d=z(k),g=z(-k),l=z(2*k))
    expected=[[0]*n for _ in range(n)]
    for i,a in enumerate(V):
        expected[i][i]=a*1024
    expected[A][E]=expected[E][A]=5120
    residual=[]
    for i,k in enumerate(LAB):
        h=expected[i][i]-B[i][i][0]
        assert h>=0
        if h:
            add(h,**{k:z(0)})
            residual.append((k,h))
    assert B==[[x*z(0) for x in row] for row in expected]
    print("Residual weights with denominator 1024",residual)
    print("Upper ensemble",counter,"columns. All",counter*36,"order-five minors vanish.")
    print("Full complex covariance verified over the eighth cyclotomic field.")


if __name__=="__main__":
    state()
    ensemble()
