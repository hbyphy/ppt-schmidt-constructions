"""Exact verifier and optional generator for the minimum-rank example.

All algebra is over Q, Q(i) and Q(i)[s]/(s^2-u), using Python's standard
library only. Unknown weights are never fitted. No randomness, numerical
rank or floating-point calculation. Run without -O. See PROOF.md.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import gcd, lcm
from itertools import combinations
import sys

if not __debug__: raise ValueError("run without -O")
BASE=Path(__file__).resolve().parent
N=8
A=N**2
kappa=Q(9,8)
scale=Q(17,24)
# variable order (weighted anti-diagonals of lengths 1,...,6,5,...,1)
names="tufgabcdelr"
powers=(18,12,8,4,2,0,0,1,4,7,18)
a_pos=4
h_pos=8

def X(v):
    t,u,f,g,a,b,c,d,e,l,r=v
    h=Q(1,N)
    return [[t,u+h*a,f,g,a,b],
            [u,h*f,g-h*a,h*a,b,c],
            [f,g-h*a,a,b,c,d],
            [g,h*a,b,c,d,e],
            [a,b,c,d,h*e,l],
            [b,c,d,e,l,r]]

def unit(i,n):return [Q(j==i) for j in range(n)]
def vec(z):return [w for r in z for w in r]
def gram():
    cols=[vec(X(unit(i,11))) for i in range(11)]
    cov=[[Q(0)]*11 for _ in range(11)]
    for i,p in enumerate(powers):cov[i][i]=N**(2*p)
    cov[a_pos][h_pos]=cov[h_pos][a_pos]=kappa
    assert cov[a_pos][a_pos]*cov[h_pos][h_pos]>kappa**2
    # The eleven columns are distinguished on entries unaffected by
    # either the skew or the weights.
    ix=(0,6,2,3,4,5,16,17,23,29,35)
    assert [[z[k] for k in ix] for z in cols]==[unit(i,11) for i in range(11)]
    r=[[sum(cov[i][j]*x[k]*y[l] for i,x in enumerate(cols) if x[k]
            for j,y in enumerate(cols) if y[l]) for l in range(36)] for k in range(36)]
    assert r==list(map(list,zip(*r)))
    return cov,r

def tr(M):return sum(r[i] for i,r in enumerate(M))
def pt(M):return [[M[6*(i//6)+j%6][6*(j//6)+i%6] for j in range(36)]
                   for i in range(36)]
def sdd(G):
    p=[list(row) for row in [[18,12,8,4,2,0],[12,7,4,1,0,0],
                            [8,4,2,0,0,1],[4,1,0,0,1,4],
                            [2,0,0,1,3,7],[0,0,1,4,7,18]]]
    w=[Q(1,N**i) for i in vec(p)]
    B=[[z*w[i]*w[j] for j,z in enumerate(row)] for i,row in enumerate(G)]
    rad=[sum(abs(x) for j,x in enumerate(row) if i!=j) for i,row in enumerate(B)]
    assert all(B[i][i]>=1 for i in range(36))
    assert max(rad)==Q(8709,16384)<Q(2,3)
    print("Scaled PT minimum diagonal",min(r[i] for i,r in enumerate(B)))
    print("Maximum off-diagonal row sum",max(rad),"< 2/3")
    print("Row sums in units of 1/"+str(lcm(*(x.denominator for x in rad))))
    m=lcm(*(x.denominator for x in rad))
    for i in range(6):print(*[int(x*m) for x in rad[6*i:6*i+6]])
    return rad

# Gaussian rationals and a tagged quadratic extension. Elements are
# x0+x1*i+(x2+x3*i)*s with s^2 equal to a specified Gaussian rational.
class C:
    __slots__=("a","b")
    def __init__(self,a=0,b=0):self.a,self.b=Q(a),Q(b)
    def __neg__(self):return C(-self.a,-self.b)
    def __add__(self,w):
        if type(w)!=C:w=C(w)
        return C(self.a+w.a,self.b+w.b)
    __radd__=__add__
    def __sub__(self,w):return self+(-w)
    def __rsub__(self,w):return -self+w
    def __mul__(self,w):
        if type(w)!=C:w=C(w)
        return C(self.a*w.a-self.b*w.b,self.a*w.b+self.b*w.a)
    __rmul__=__mul__
    def conj(self):return C(self.a,-self.b)
    def __truediv__(self,w):
        if type(w)!=C:w=C(w)
        v=self*w.conj()
        z=w.a**2+w.b**2
        return C(v.a/z,v.b/z)
    def __rtruediv__(self,w):return C(w)/self
    def __bool__(self):return bool(self.a or self.b)
    def __eq__(self,w):return not (self-w)
    def __repr__(self):return f"({self.a},{self.b})"

zero=C()
one=C(1)
I=C(0,1)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def mul(x,y,u):return x[0]*y[0]+u*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def det(M,u):
    if not M:return one,zero
    t=zero,zero
    for j,x in enumerate(M[0]):
        if x==(zero,zero):continue
        m=[r[:j]+r[j+1:] for r in M[1:]]
        z=mul(x,det(m,u),u)
        t=add(t,neg(z) if j%2 else z)
    return t
def minor_test(even,odd,sq):
    R,S=X(even),X(odd)
    Y=[list(zip(r,s)) for r,s in zip(R,S)]
    sets=list(combinations(range(6),5))
    for row in sets:
        for col in sets:
            minor=[[Y[i][j] for j in col] for i in row]
            assert det(minor,sq)==(zero,zero)

def upper(V):
    rem=[[C(x) for x in r] for r in V]
    def use(prob,sq=zero,mag=0,odd=None,**even):
        assert prob>0
        if odd is None:odd={}
        assert mag>=0 and sq*sq.conj()==mag**2
        e=[even.get(v,zero)+zero for v in names]
        o=[odd.get(v,zero)+zero for v in names]
        # The equal probabilities of the two signs of s cancel all
        # mixed even-odd terms. Both signs have |s|^2=mag.
        minor_test(e,o,sq)
        for i in range(11):
            for j in range(11):
                rem[i][j]-=prob*(e[i]*e[j].conj()+mag*o[i]*o[j].conj())
    for rho,z in zip((1,4,16,64),(16,-81,69,-4)):
        for phase,weight in ((C(1 if z>0 else -1),Q(1,2)),(I,Q(1,4)),(-I,Q(1,4))):
            b=scale*rho*phase
            e=b/A
            sq=b/N
            use(Q(abs(z),170)*weight,sq,scale*rho/N,
                dict(c=one,f=A**2/sq,r=e*e/sq),a=A,e=e,t=A**3/sq)
    assert rem[a_pos][a_pos]==0 and rem[6][6]==Q(11,96)
    assert all(rem[i][j]==0 for i in range(11) for j in range(i))
    for h in [one,-one,I,-I]:
        d=h*N
        use(Q(1,4),b=1,d=d,g=1/d,l=d*d)
        use(Q(11,384),c=1,f=N*h.conj(),r=h)
    assert all(rem[i][j]==0 for i in range(11) for j in range(11) if i!=j)
    res={name:rem[i][i].a for i,name in enumerate(names)}
    assert all(rem[i][i].b==0 and rem[i][i].a>=0 for i in range(11))
    nz=[name for name in names if res[name]]
    print("Remaining strictly positive coordinate weights",nz)
    assert ''.join(nz)=="tufgelr"
    for name in nz:use(res[name],**{name:1})
    assert all(not x for row in rem for x in row)
    print("Upper bound: 24 + 4 + 4 +",len(nz),"rank-at-most-four terms")
    print("All order-five minors and all complex covariance entries checked")
    return res

def file(name,value):
    path=BASE/name
    if '--write' in sys.argv:path.write_text(value)
    assert path.read_text()==value, name
def main():
    V,R=gram()
    mul0=lcm(*(z.denominator for row in R for z in row))
    nums=[[int(z*mul0) for z in row]for row in R]
    scale0=Q(mul0,gcd(*vec(nums)))
    W=[[int(z*scale0) for z in row] for row in R]
    assert gcd(*vec(W))==1 and all(W[i][j]==R[i][j]*scale0 for i in range(36) for j in range(36))
    assert pt(pt(W))==W and tr(W)==tr(pt(W))>0
    print("Primitive integer multiplier",scale0,"trace",tr(W))
    print("Nonzero entries",sum(x!=0 for x in vec(W)))
    file("numerator.csv",''.join(','.join(map(str,r))+'\n' for r in W))
    file("partial-transpose-numerator.csv",''.join(','.join(map(str,r))+'\n' for r in pt(W)))
    file("trace.txt",str(tr(W))+'\n')
    S=pt(R)
    sdd(S)
    assert R[16][16]-R[4][23]==-Q(1,8)
    print("Two-minor obstruction expectation",R[16][16]-R[4][23])
    res=upper(V)
    file("residual.tsv","variable\tweight\n"+''.join(f"{name}\t{w}\n" for name,w in res.items()))
    print("PASS. PPT, birank (11,36), Schmidt numbers exactly (4,2).")

if __name__=="__main__":main()
